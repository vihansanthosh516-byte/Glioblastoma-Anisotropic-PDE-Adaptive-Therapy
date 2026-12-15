"""Validation gates of the loop-4 integration on simulated data (plan sections 3, 6.3, 6.5).

Repetitions here are small so the file runs in about a minute; tolerances are therefore set at
3 Monte Carlo standard errors. Full-repetition gates (1000 per mechanism, plan tolerance) are
run by `integration_qba_pipeline.py --synthetic --reps 1000`.
"""
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import integration_qba_pipeline as P  # noqa: E402
from integration_qba_correct import BiasParams, BiasPrior, Prior, fit_corrected, pba_interval  # noqa: E402
from integration_qba_sim import (  # noqa: E402
    BASE, core_mechanisms, correctly_specified, pairwise_mechanisms, q3_corner_mechanisms, simulate,
)


def _bias_and_coverage(s, reps, seed):
    r = P.run_mechanism(s, reps, seed)
    return r, r["corrected"]


def test_ademp_design_matches_plan():
    core = core_mechanisms()
    assert len(core) == 25 and len(pairwise_mechanisms()) == 16 and len(q3_corner_mechanisms(100, 900)) == 8
    b = core[0]
    assert (b.n, b.events, b.prevalence, b.se, b.sp, b.p_fp, b.hr) == (150, 110, 0.57, 0.95, 0.95, 0.11, 1.5)
    assert b.death_share > 0 and b.adjusted
    ev250 = next(m for m in core if m.name == "events250")
    assert ev250.n >= 250 and "deviation:events250_uses_n370" in ev250.tags
    assert len({m.name for m in core}) == 25


def test_gate_no_error_gives_no_bias():
    s = replace(BASE, name="no_error", n=600, events=450, se=1.0, sp=1.0, p_fp=0.0)
    r, c = _bias_and_coverage(s, 120, 11)
    assert abs(c["bias"]) <= 3 * c["mcse_bias"] + 0.005
    assert abs(r["naive"]["bias_vs_conditional"]) <= 3 * r["naive"]["mcse_mean"] + 0.005
    assert r["corrected_failures"] == 0


def test_gate_exposure_only_matches_exact_attenuation():
    g = P.exposure_attenuation_gate(reps=80, seed=21)
    assert g["gate_within_3mcse"], g
    assert g["simulated_mean_log_hr"] < g["true_log_hr"]


def test_gate_correction_recovers_true_hr_with_nominal_coverage_base_case():
    r, c = _bias_and_coverage(BASE, 300, 31)
    assert abs(c["bias"]) <= 3 * c["mcse_bias"], c
    assert abs(c["coverage"] - 0.95) <= 3 * c["mcse_coverage"] + 0.005, c
    assert r["naive"]["bias_vs_conditional"] < 0  # the uncorrected fit is attenuated


def test_gate_likelihood_recovers_under_heavy_error_and_mgmt_route_psp():
    """The corrected MLE (likelihood, before 0b-D6 bias reduction) recovers the truth under heavy
    error with MGMT-route PsP at n = 370. The bias-reduced estimate is not asserted here: at
    Se/Sp 0.81/0.68 it over-corrects (about -0.05, coverage about 0.99 at 150 reps); that is
    reported by the ADEMP run as a finding, not hidden by this test."""
    s = replace(BASE, name="heavy", n=370, events=270, se=0.81, sp=0.68, p_fp=0.30, fp_rr_mgmt=2.0)
    assert correctly_specified(s)
    r = P.run_mechanism(s, 150, 41)
    c = r["corrected_mle"]
    assert abs(c["bias"]) <= 3 * c["mcse_bias"], c
    assert abs(c["coverage"] - 0.95) <= 3 * c["mcse_coverage"] + 0.005, c


def test_gate_unadjusted_signs():
    g = P.run_sign_gates(reps=60, seed=51)
    assert all(g["gates"].values()), g


def test_misspecified_mechanisms_are_not_gated():
    s = next(m for m in core_mechanisms() if m.name == "fpdiff+50")
    assert not correctly_specified(s)
    r = P.run_mechanism(s, 5, 1)
    assert "gates" not in r


def test_pba_degenerate_prior_matches_wald_and_misspecified_arm_overcorrects():
    rng = np.random.default_rng(61)
    d = simulate(BASE, rng)
    bp = BiasParams(se=0.95, sp=0.95, p_fp=0.11)
    fit = fit_corrected(d.time, d.event, d.x_obs, d.z, d.mgmt, bp)
    fixed = BiasPrior(se=Prior.fixed(0.95), sp=Prior.fixed(0.95), p_fp=Prior.fixed(0.11))
    pr = pba_interval(d.time, d.event, d.x_obs, d.z, d.mgmt, fixed, 400, np.random.default_rng(1))
    assert pr.lo == pytest.approx(fit.beta - 1.96 * fit.se, abs=0.25 * fit.se)
    assert pr.hi == pytest.approx(fit.beta + 1.96 * fit.se, abs=0.25 * fit.se)
    main = BiasPrior(se=Prior.beta_mean_ess(0.95, 200), sp=Prior.beta_mean_ess(0.95, 200),
                     p_fp=Prior.beta_mean_ess(0.11, 79))
    a = pba_interval(d.time, d.event, d.x_obs, d.z, d.mgmt, main, 60, np.random.default_rng(2))
    b = pba_interval(d.time, d.event, d.x_obs, d.z, d.mgmt, main.misspecified(-0.05), 60, np.random.default_rng(2))
    assert a.n_failed == 0 and b.n_failed == 0
    assert b.median > a.median  # assuming worse labels than the truth over-corrects away from 0
    assert (a.hi - a.lo) > 2 * 1.96 * fit.se * 0.9  # prior uncertainty does not shrink the interval


def test_q3_simulation_agrees_with_closed_form_when_assumptions_hold():
    cell = P.q3_simulation_cell(1.0, 1.5, 0.57, 0.99, "nondiff", reps=150, seed=71)
    assert math.isfinite(cell["departure"])
    assert abs(cell["departure"]) <= 0.25, cell  # loose: 150 reps per power point


def test_k_cdkn2a_mgmt_route():
    assert P.k_cdkn2a_from_mgmt(0.9, 0.4, 0.45, 0.45) == pytest.approx(1.0)
    assert P.k_cdkn2a_from_mgmt(0.9, 0.4, 0.6, 0.45) > 1.0


def test_bias_gate_d7_rule():
    def mech(name, bias, mcse):
        return {"name": name, "correctly_specified": True, "corrected": {"bias": bias, "mcse_bias": mcse}}
    all_ok = [mech(f"m{i}", 0.01, 0.01) for i in range(23)]
    assert P.bias_gate_d7(all_ok)["pass"] and P.bias_gate_d7(all_ok)["condition_i_all_within_2mcse"]
    # one at 2.5 MCSE: not within 2 MCSE, but Holm over 23 does not reject (p = 0.012 > 0.05/23)
    one_out = all_ok[:-1] + [mech("x", 0.025, 0.01)]
    g = P.bias_gate_d7(one_out)
    assert not g["condition_i_all_within_2mcse"] and g["condition_ii_holm_and_abs"] and g["pass"]
    # a 4.5 MCSE bias is rejected by Holm (p = 7e-6 < 0.05/23)
    assert not P.bias_gate_d7(all_ok[:-1] + [mech("y", 0.045, 0.01)])["pass"]
    # |bias| > 0.05 fails even when not significant
    g = P.bias_gate_d7(all_ok[:-1] + [mech("z", 0.06, 0.025)])  # 2.4 MCSE: Holm does not reject
    assert g["abs_bias_over_0.05"] == ["z"] and not g["condition_ii_holm_and_abs"] and not g["pass"]
    # As written, condition (i) passes a |bias| > 0.05 when it is within 2 MCSE (imprecise mechanism)
    assert P.bias_gate_d7(all_ok[:-1] + [mech("v", 0.06, 0.03)])["pass"]
    # misspecified mechanisms are ignored
    mis = dict(mech("w", 0.5, 0.01), correctly_specified=False)
    assert P.bias_gate_d7(all_ok + [mis])["mechanisms"] == 23


def test_bias_reduced_and_mle_both_reported():
    r = P.run_mechanism(BASE, 5, 3)
    assert {"corrected", "corrected_mle", "gates_corrected", "gates_corrected_mle"} <= set(r)
