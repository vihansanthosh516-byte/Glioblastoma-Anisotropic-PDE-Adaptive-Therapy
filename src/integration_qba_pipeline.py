"""Loop-5 integration pipeline: closed-form Q3, enrolment table, transport tau, ADEMP validation,
Q1 forward grid, Q3 simulation check, PBA, Q2 guard, compute projection.

Plan: paper/integration_plan_loop5_2026-12-14.md (loop 4 + section 0b).

Usage (from the project root, project venv):
    .venv\\Scripts\\python.exe -W ignore src\\integration_qba_pipeline.py --synthetic
    .venv\\Scripts\\python.exe -W ignore src\\integration_qba_pipeline.py --real      # refuses until locked
    .venv\\Scripts\\python.exe -W ignore src\\integration_qba_pipeline.py --manifest  # SHA-256 of plan + code

--synthetic runs every stage on simulated inputs and placeholder covariate structure. Its
output is labelled SYNTHETIC throughout and contains no track result.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy import stats

_SRC = Path(__file__).resolve().parent
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from integration_qba_core import (  # noqa: E402
    attenuated_hr_mixture, cox_fit, cox_limit_misclassified, dersimonian_laird, misclassified_per_100,
    q3_closed_form,
    schoenfeld_events,
)
from integration_qba_correct import BiasParams, BiasPrior, Prior, fit_corrected, pba_interval  # noqa: E402
from integration_qba_io import (  # noqa: E402
    LITERATURE, PBA_DRAWS, PROJECT_ROOT, b2_joins_transport, jeffreys_priors, load_track_a, require_real_inputs,
    scenario_overrides_from_track_c, sha256_file, sha256_lf,
)
from integration_qba_sim import (  # noqa: E402
    BASE, PLAN_ONSET_SCENARIOS, Scenario, core_mechanisms, correctly_specified, pairwise_mechanisms,
    q3_corner_mechanisms, simulate,
)

OUTPUT_DIR = PROJECT_ROOT / "output"
PLAN_FILE = PROJECT_ROOT / "paper" / "integration_plan_loop5_2026-12-14.md"
MANIFEST_FILES = (
    "paper/integration_plan_loop4_2026-12-13.md",
    "paper/integration_plan_loop5_2026-12-14.md",
    "src/integration_qba_core.py",
    "src/integration_qba_sim.py",
    "src/integration_qba_correct.py",
    "src/integration_qba_io.py",
    "src/integration_qba_pipeline.py",
    "src/integration_qba_export_tracks.py",
    "tests/test_integration_qba_core.py",
    "tests/test_integration_qba_gates.py",
    "tests/test_integration_qba_io.py",
    "tests/test_integration_qba_real.py",
)
Q3_CONDITIONS = ("nondiff", "diff+50", "diff-50", "pfp0.10", "pfp0.20", "pfp0.30", "adjusted")
REAL_SEED = 20261213
COVERAGE_TARGET = 0.95
PLAN_COVERAGE_TOL = 0.02
PLAN_FULL_REPS = 1000
CPU_HOUR_LIMIT = 48.0
BIAS_GATE_ABS_MAX = 0.05     # plan loop 5 0b-D7
BIAS_GATE_FWER = 0.05        # plan loop 5 0b-D7
# Plan loop 5 0b-D11: Jeffreys Beta concentrations from Track A (29.5 + 1.5, 24.5 + 8.5);
# validation re-centres them on each mechanism's true Se/Sp.
JEFFREYS_ESS_SE = 31.0
JEFFREYS_ESS_SP = 33.0


# --------------------------------------------------------------------------- closed forms

def q3_closed_form_table(prevalences=None) -> list[dict]:
    prevalences = prevalences or [LITERATURE["prevalence"]["base"], *LITERATURE["prevalence"]["sensitivity"]]
    grid = LITERATURE["q3_accuracy_grid"]
    rows = []
    for prev in prevalences:
        for lo, hi in LITERATURE["q3_hr_pairs"]:
            perfect = schoenfeld_events(lo, hi, prev)
            for se in grid:
                for sp in grid:
                    r = q3_closed_form(lo, hi, prev, se, sp)
                    rows.append({**asdict(r), "events_rounded": int(math.ceil(r.events)),
                                 "events_perfect_labels": perfect,
                                 "inflation_vs_perfect": r.events / perfect})
    return rows


def enrolment_table() -> list[dict]:
    rows = []
    prevs = [LITERATURE["prevalence"]["base"], *LITERATURE["prevalence"]["sensitivity"]]
    for a in LITERATURE["enrolment_assays"]:
        for prev in prevs:
            rows.append({**a, "prevalence": prev,
                         "misclassified_per_100": misclassified_per_100(prev, a["se"], a["sp"])})
    for acc in LITERATURE["dna_accuracy_grid"]:
        rows.append({"assay": "NGS / methylation-array CNV (grid; no 2 x 2 found)", "se": acc, "sp": acc,
                     "prevalence": LITERATURE["prevalence"]["base"],
                     "misclassified_per_100": misclassified_per_100(LITERATURE["prevalence"]["base"], acc, acc)})
    return rows


def transport(extra_row: dict | None = None) -> dict:
    rows = list(LITERATURE["transport_psp"]) + ([extra_row] if extra_row else [])
    dl = dersimonian_laird([r["events"] for r in rows], [r["total"] for r in rows])
    return {"rows": rows, "dersimonian_laird": asdict(dl),
            "pooled_share": float(1 / (1 + math.exp(-dl.pooled_logit))),
            "tau_reported_at": LITERATURE["transport_tau_fixed"],
            "note": "k <= 4: tau not identified; outputs reported at fixed tau values and a half-normal(0, 1) prior"}


def k_cdkn2a_from_mgmt(psp_meth: float, psp_unmeth: float, meth_given_x1: float, meth_given_x0: float) -> float:
    """Plan 5.5 scenario: implied p_FP(X=1) / p_FP(X=0) if PsP is independent of CDKN2A given MGMT."""
    p1 = meth_given_x1 * psp_meth + (1 - meth_given_x1) * psp_unmeth
    p0 = meth_given_x0 * psp_meth + (1 - meth_given_x0) * psp_unmeth
    return p1 / p0


# --------------------------------------------------------------------------- simulation runners

def _analysis_bias(s: Scenario) -> BiasParams:
    return BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, fp_diff_x=1.0, fp_rr_mgmt=s.fp_rr_mgmt,
                      onset_shares=s.analysis_onset_shares or s.onset_shares)


def _naive(d, adjusted: bool):
    cov = np.column_stack([d.x_obs, d.z]) if adjusted else d.x_obs[:, None]
    return cox_fit(d.time, d.event, cov)


def marginal_reference(s: Scenario, n: int = 100_000, seed: int = 7) -> float:
    """Unadjusted Cox log HR on the true label with no error and the same censoring fraction."""
    big = replace(s, n=n, events=int(round(n * s.events / s.n)), se=1.0, sp=1.0, p_fp=0.0)
    d = simulate(big, np.random.default_rng(seed))
    return float(cox_fit(d.time, d.event, d.x_true[:, None]).beta[0])


def run_mechanism(s: Scenario, reps: int, seed: int, pba_draws: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    beta = s.beta
    naive_b, corr_b, corr_se, cover, pba_cover = [], [], [], [], []
    mle_b, mle_cover = [], []
    fail_naive = fail_corr = 0
    zc = stats.norm.ppf(0.975)
    bias_params = _analysis_bias(s)
    prior = BiasPrior(se=Prior.fixed(s.se), sp=Prior.fixed(s.sp), p_fp=Prior.fixed(s.p_fp),
                      fp_rr_mgmt=s.fp_rr_mgmt, onset_shares=bias_params.onset_shares)
    for _ in range(reps):
        d = simulate(s, rng)
        nv = _naive(d, s.adjusted)
        if nv.converged:
            naive_b.append(nv.beta[0])
        else:
            fail_naive += 1
        z = d.z if s.adjusted else np.zeros((s.n, 0))
        cf = fit_corrected(d.time, d.event, d.x_obs, z, d.mgmt, bias_params)
        if cf.converged:
            corr_b.append(cf.beta)
            corr_se.append(cf.se)
            cover.append(abs(cf.beta - beta) <= zc * cf.se)
            mle_b.append(cf.beta_mle)
            mle_cover.append(abs(cf.beta_mle - beta) <= zc * cf.se)
        else:
            fail_corr += 1
        if pba_draws:
            pr = pba_interval(d.time, d.event, d.x_obs, z, d.mgmt, prior, pba_draws, rng)
            if np.isfinite(pr.lo):
                pba_cover.append(pr.lo <= beta <= pr.hi)
    out = {"name": s.name, "scenario": s.as_dict(), "reps": reps, "seed": seed, "true_log_hr": beta,
           "correctly_specified": correctly_specified(s),
           "naive_failures": fail_naive, "corrected_failures": fail_corr}
    nb = np.asarray(naive_b)
    if nb.size:
        out["naive"] = {"mean_log_hr": float(nb.mean()), "bias_vs_conditional": float(nb.mean() - beta),
                        "mcse_mean": float(nb.std(ddof=1) / math.sqrt(nb.size)) if nb.size > 1 else float("nan")}
    for key, vals, covs in (("corrected", corr_b, cover), ("corrected_mle", mle_b, mle_cover)):
        perf = _performance(np.asarray(vals), covs, beta, corr_se)
        if perf is None:
            continue
        out[key] = perf
        if correctly_specified(s):
            out[f"gates_{key}"] = {
                "bias_within_2mcse": bool(abs(perf["bias"]) <= 2 * perf["mcse_bias"]),
                "coverage_within_plan_tol": bool(abs(perf["coverage"] - COVERAGE_TARGET) <= PLAN_COVERAGE_TOL),
                "coverage_within_2mcse": bool(abs(perf["coverage"] - COVERAGE_TARGET)
                                              <= max(2 * perf["mcse_coverage"], 1e-9)),
                "plan_gate_applicable": reps >= PLAN_FULL_REPS,
            }
    if "gates_corrected" in out:
        out["gates"] = out["gates_corrected"]
    if pba_cover:
        out["pba_known_params_coverage"] = float(np.mean(pba_cover))
    if not s.adjusted:
        ref = marginal_reference(s)
        out["marginal_reference_log_hr"] = ref
        out["noncollapsibility_gap"] = ref - beta
        if "naive" in out:
            out["naive"]["bias_vs_marginal"] = out["naive"]["mean_log_hr"] - ref
    return out


def _performance(vals: np.ndarray, covs: list, beta: float, ses: list) -> dict | None:
    if vals.size < 2:
        return None
    emp_se = float(vals.std(ddof=1))
    cov_rate = float(np.mean(covs))
    return {"mean_log_hr": float(vals.mean()), "bias": float(vals.mean() - beta),
            "mcse_bias": emp_se / math.sqrt(vals.size), "empirical_se": emp_se,
            "mean_model_se": float(np.mean(ses)), "coverage": cov_rate,
            "mcse_coverage": math.sqrt(max(cov_rate * (1 - cov_rate), 1e-12) / vals.size)}


def bias_gate_d7(results: list[dict], key: str = "corrected") -> dict:
    """Plan loop 5 0b-D7 bias gate over the correctly specified mechanisms.

    Pass if every |bias| <= 2 MCSE, or if Holm over all two-sided z-tests (familywise 0.05)
    rejects none and no |bias| exceeds 0.05 on the log-HR scale.
    """
    spec = [r for r in results if r.get("correctly_specified") and key in r]
    if not spec:
        return {"mechanisms": 0, "pass": False, "reason": "no correctly specified mechanism"}
    z = np.array([r[key]["bias"] / r[key]["mcse_bias"] for r in spec])
    p = 2 * stats.norm.sf(np.abs(z))
    order = np.argsort(p)
    m = len(p)
    holm_reject = np.zeros(m, dtype=bool)
    for rank, idx in enumerate(order):
        if p[idx] <= BIAS_GATE_FWER / (m - rank):
            holm_reject[idx] = True
        else:
            break
    within = np.abs(z) <= 2
    big = np.array([abs(r[key]["bias"]) > BIAS_GATE_ABS_MAX for r in spec])
    cond_i = bool(within.all())
    cond_ii = bool(not holm_reject.any() and not big.any())
    return {"mechanisms": m, "within_2mcse": int(within.sum()),
            "holm_rejections": [spec[i]["name"] for i in np.nonzero(holm_reject)[0]],
            "abs_bias_over_0.05": [spec[i]["name"] for i in np.nonzero(big)[0]],
            "condition_i_all_within_2mcse": cond_i, "condition_ii_holm_and_abs": cond_ii,
            "pass": cond_i or cond_ii}


def coverage_gate(results: list[dict], key: str = "corrected") -> dict:
    spec = [r for r in results if r.get("correctly_specified") and key in r]
    ok = [abs(r[key]["coverage"] - COVERAGE_TARGET) <= PLAN_COVERAGE_TOL for r in spec]
    return {"mechanisms": len(spec), "within_plan_tol": int(sum(ok)),
            "failures": [r["name"] for r, o in zip(spec, ok) if not o], "pass": bool(spec) and all(ok),
            "pooled_coverage": float(np.mean([r[key]["coverage"] for r in spec])) if spec else None}


def _mechanism_job(args: tuple) -> dict:
    return run_mechanism(*args)


def _q3_job(args: tuple) -> dict:
    return q3_simulation_cell(*args)


def _parallel_map(func, jobs: list, workers: int) -> list:
    if workers <= 1:
        return [func(j) for j in jobs]
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(var, "1")  # inherited by the workers; avoids BLAS oversubscription
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(func, jobs))


def sign_mechanisms() -> dict[str, Scenario]:
    """Isolating scenarios for the unadjusted sign gates (plan section 3). No covariate effects,
    so the marginal and conditional HR coincide and the sign is attributable to one error."""
    pure = replace(BASE, n=600, events=450, adjusted=False, beta_age=0.0, beta_mgmt=0.0, beta_kps=0.0,
                   correlation_scale=0.0, se=1.0, sp=1.0, p_fp=0.0)
    return {
        "no_error": replace(pure, name="sign_no_error"),
        "exposure_nondiff": replace(pure, name="sign_exposure_nondiff", se=0.85, sp=0.85),
        "false_nondiff": replace(pure, name="sign_false_nondiff", p_fp=0.30),
        "false_more_in_deleted": replace(pure, name="sign_false_more_in_deleted", p_fp=0.30, fp_diff_x=1.5),
        "false_only_in_deleted": replace(pure, name="sign_false_only_in_deleted", p_fp=0.01, fp_diff_x=30.0),
        "false_more_in_nondeleted": replace(pure, name="sign_false_more_in_nondeleted", p_fp=0.30, fp_diff_x=0.5),
    }


def run_sign_gates(reps: int, seed: int) -> dict:
    res = {}
    for key, s in sign_mechanisms().items():
        rng = np.random.default_rng(seed)  # common random numbers across settings
        vals = []
        for _ in range(reps):
            nv = _naive(simulate(s, rng), adjusted=False)
            if nv.converged:
                vals.append(nv.beta[0])
        v = np.asarray(vals)
        res[key] = {"mean_log_hr": float(v.mean()), "mcse": float(v.std(ddof=1) / math.sqrt(v.size)),
                    "true_log_hr": s.beta, "reps": int(v.size)}
    b = BASE.beta
    gates = {
        "no_error_unbiased": abs(res["no_error"]["mean_log_hr"] - b) <= 3 * res["no_error"]["mcse"] + 0.01,
        "exposure_nondiff_toward_null": res["exposure_nondiff"]["mean_log_hr"] < b,
        "false_nondiff_toward_null": res["false_nondiff"]["mean_log_hr"] < b,
        "false_more_in_deleted_moves_away_vs_nondiff":
            res["false_more_in_deleted"]["mean_log_hr"] > res["false_nondiff"]["mean_log_hr"],
        "false_only_in_deleted_away_from_null": res["false_only_in_deleted"]["mean_log_hr"] > b,
        "false_more_in_nondeleted_toward_null": res["false_more_in_nondeleted"]["mean_log_hr"] < b,
    }
    return {"settings": res, "gates": {k: bool(v) for k, v in gates.items()}}


def exposure_attenuation_gate(reps: int, seed: int, n: int = 2000, event_fraction: float = 0.75,
                              se: float = 0.85, sp: float = 0.85, hr: float = 1.5, prev: float = 0.57) -> dict:
    """Naive unadjusted Cox under exposure-only error vs the exact large-sample limit."""
    s = replace(BASE, name="attenuation_gate", n=n, events=int(round(n * event_fraction)), hr=hr,
                prevalence=prev, se=se, sp=sp, p_fp=0.0, adjusted=False, beta_age=0.0, beta_mgmt=0.0,
                beta_kps=0.0, correlation_scale=0.0)
    rng = np.random.default_rng(seed)
    vals = np.asarray([_naive(simulate(s, rng), False).beta[0] for _ in range(reps)])
    limit = cox_limit_misclassified(hr, prev, se, sp, event_fraction)
    mixture = math.log(attenuated_hr_mixture(hr, prev, se, sp))
    mcse = float(vals.std(ddof=1) / math.sqrt(reps))
    return {"reps": reps, "n": n, "event_fraction": event_fraction, "se": se, "sp": sp, "hr": hr,
            "simulated_mean_log_hr": float(vals.mean()), "mcse": mcse, "exact_limit_log_hr": limit,
            "mixture_t0_log_hr": mixture, "true_log_hr": math.log(hr),
            "z_vs_exact_limit": float((vals.mean() - limit) / mcse),
            "gate_within_3mcse": bool(abs(vals.mean() - limit) <= 3 * mcse)}


def q3_simulation_cell(hr_low: float, hr_high: float, prev: float, acc: float, condition: str, reps: int,
                       seed: int, multipliers=(0.8, 1.0, 1.25), pba_draws: int = 0,
                       base_scenario: Scenario = BASE) -> dict:
    """Simulated events needed for the plan 6.3 criterion vs the closed form (plan 6.2 rule)."""
    cf = q3_closed_form(hr_low, hr_high, prev, acc, acc)
    base = replace(base_scenario, hr=hr_low, prevalence=prev, se=acc, sp=acc, p_fp=0.0, adjusted=False,
                   beta_age=0.0, beta_mgmt=0.0, beta_kps=0.0, correlation_scale=0.0)
    if condition == "nondiff":
        s0 = base
    elif condition in ("diff+50", "diff-50"):
        s0 = replace(base, exp_err_diff=1.5 if condition == "diff+50" else 0.5)
    elif condition.startswith("pfp"):
        s0 = replace(base, p_fp=float(condition[3:]))
    elif condition == "adjusted":
        s0 = replace(base, adjusted=True, beta_age=base_scenario.beta_age, beta_mgmt=base_scenario.beta_mgmt,
                     beta_kps=base_scenario.beta_kps, correlation_scale=1.0)
    else:
        raise ValueError(f"unknown Q3 condition {condition!r}")
    rng = np.random.default_rng(seed)
    zc = stats.norm.ppf(0.975)
    log_high = math.log(hr_high)
    powers = []
    for mult in multipliers:
        ev = max(20, int(round(cf.events * mult)))
        s = replace(s0, name=f"q3_{condition}", events=ev, n=int(math.ceil(ev / 0.75)))
        hits = done = 0
        bp = _analysis_bias(s)
        for _ in range(reps):
            d = simulate(s, rng)
            z = d.z if s.adjusted else np.zeros((s.n, 0))
            if pba_draws:
                prior = BiasPrior(se=Prior.fixed(acc), sp=Prior.fixed(acc), p_fp=Prior.fixed(s.p_fp))
                pr = pba_interval(d.time, d.event, d.x_obs, z, d.mgmt, prior, pba_draws, rng)
                if not np.isfinite(pr.hi):
                    continue
                excl = pr.hi < log_high if hr_high > hr_low else pr.lo > log_high
            else:
                f = fit_corrected(d.time, d.event, d.x_obs, z, d.mgmt, bp)
                if not f.converged:
                    continue
                upper, lower = f.beta + zc * f.se, f.beta - zc * f.se
                excl = upper < log_high if hr_high > hr_low else lower > log_high
            done += 1
            hits += bool(excl)
        powers.append((ev, hits / done if done else float("nan"), done))
    ev = np.array([p[0] for p in powers], float)
    pw = np.clip(np.array([p[1] for p in powers], float), 0.005, 0.995)
    e_sim = float("nan")
    if np.all(np.isfinite(pw)):
        slope, icept = np.polyfit(np.sqrt(ev), stats.norm.ppf(pw), 1)
        if slope > 0:
            e_sim = float(((stats.norm.ppf(0.80) - icept) / slope) ** 2)
    dep = e_sim / cf.events - 1 if np.isfinite(e_sim) else float("nan")
    return {"hr_low": hr_low, "hr_high": hr_high, "prevalence": prev, "se": acc, "sp": acc,
            "condition": condition, "closed_form_events": cf.events,
            "power_points": [{"events": int(e), "power": p, "reps_used": n} for e, p, n in powers],
            "simulated_events_for_80pct": e_sim, "departure": dep,
            "within_10pct": bool(np.isfinite(dep) and abs(dep) <= 0.10),
            "analysis": "PBA" if pba_draws else "bias-reduced corrected estimate (0b-D6), known bias parameters"}


def q1_cell(s: Scenario, label: str, reps: int, seed: int) -> dict:
    """Mean naive Cox log HR for one scenario (plan Q1, forward direction)."""
    rng = np.random.default_rng(seed)
    v = np.asarray([nv.beta[0] for nv in (_naive(simulate(s, rng), s.adjusted) for _ in range(reps)) if nv.converged])
    return {"true_hr": s.hr, "label": label, "se": s.se, "sp": s.sp, "p_fp": s.p_fp, "fp_rr_mgmt": s.fp_rr_mgmt,
            "correlation_scale": s.correlation_scale, "onset_shares": list(s.onset_shares),
            "adjusted": s.adjusted, "reps": int(v.size), "naive_mean_log_hr": float(v.mean()),
            "shift_vs_conditional_log_hr": float(v.mean() - s.beta),
            "mcse": float(v.std(ddof=1) / math.sqrt(v.size))}


def _q1_job(args: tuple) -> dict:
    return q1_cell(*args)


def q1_forward_grid(reps: int, seed: int, base: Scenario = BASE, workers: int = 1) -> list[dict]:
    """Naive Cox log HR under each error, unadjusted and adjusted (plan Q1)."""
    a = LITERATURE["track_a_locked"]
    accuracy = [(f"acc{v:.2f}", v, v) for v in LITERATURE["q3_accuracy_grid"]]
    accuracy.append(("trackA_rna_appendix_scenario", a["tp"] / (a["tp"] + a["fn"]), a["tn"] / (a["tn"] + a["fp"])))
    mtap = LITERATURE["enrolment_assays"][0]
    accuracy.append(("mtap_ihc_pichardo_rojas", mtap["se"], mtap["sp"]))
    jobs = [(replace(base, name=f"q1_{label}_pfp{pfp}", hr=hr, se=se, sp=sp, p_fp=pfp, adjusted=adj), label, reps, seed)
            for hr in (1.0, 1.5, 2.0) for label, se, sp in accuracy
            for pfp in LITERATURE["tcga_pfi_false_event_share"] for adj in (False, True)]
    return _parallel_map(_q1_job, jobs, workers)


def transport_pfp_quantiles(pooled_logit: float, seed: int) -> list[dict]:
    """10/50/90% quantiles of the transported PsP share at each fixed tau and under half-normal(0, 1) tau."""
    z = stats.norm.ppf([0.10, 0.50, 0.90])
    rows = [{"tau": str(tau), "p_fp_q10_q50_q90": [float(x) for x in 1 / (1 + np.exp(-(pooled_logit + tau * z)))]}
            for tau in LITERATURE["transport_tau_fixed"]]
    rng = np.random.default_rng(seed)
    n = 400_000
    tau = np.abs(rng.standard_normal(n)) * LITERATURE["transport_tau_halfnormal_scale"]
    draws = 1 / (1 + np.exp(-(pooled_logit + tau * rng.standard_normal(n))))
    rows.append({"tau": "half-normal(0, 1)",
                 "p_fp_q10_q50_q90": [float(x) for x in np.quantile(draws, [0.10, 0.50, 0.90])]})
    return rows


def mgmt_route_scenario(b2_by_mgmt: dict, mgmt_by_cdkn2a: dict, seed: int, draws: int = 100_000) -> dict:
    """Plan 5.5 scenario: k = p_FP(deleted) / p_FP(not deleted) via MGMT, both steps' uncertainty propagated.

    Assumes PsP independent of CDKN2A given MGMT (untestable here). The association is ranged from
    0 to its observed value on the log-odds scale. Jeffreys Beta draws for all four proportions.
    """
    rng = np.random.default_rng(seed)

    def prop(k: int, n: int) -> tuple[float, np.ndarray]:
        return k / n, rng.beta(k + 0.5, n - k + 0.5, draws)

    cells = [(b2_by_mgmt["methylated"]["numerator"], b2_by_mgmt["methylated"]["denominator"]),
             (b2_by_mgmt["unmethylated"]["numerator"], b2_by_mgmt["unmethylated"]["denominator"]),
             (mgmt_by_cdkn2a["hd"]["methylated"], mgmt_by_cdkn2a["hd"]["known"]),
             (mgmt_by_cdkn2a["no_hd"]["methylated"], mgmt_by_cdkn2a["no_hd"]["known"])]
    (pm, pmd), (pu, pud), (m1, m1d), (m0, m0d) = [prop(k, n) for k, n in cells]

    def shifted(x1, x0, scale: float):
        logit0 = np.log(x0 / (1 - x0))
        return 1 / (1 + np.exp(-(logit0 + scale * (np.log(x1 / (1 - x1)) - logit0))))

    rows = []
    for scale in (0.0, 0.5, 1.0):
        k_draws = k_cdkn2a_from_mgmt(pmd, pud, shifted(m1d, m0d, scale), m0d)
        rows.append({"association_scale": scale,
                     "k": float(k_cdkn2a_from_mgmt(pm, pu, float(shifted(m1, m0, scale)), m0)),
                     "k_interval95": [float(x) for x in np.quantile(k_draws, [0.025, 0.975])]})
    return {"label": "SCENARIO, never measured: assumes PsP independent of CDKN2A given MGMT",
            "psp_share_methylated": pm, "psp_share_unmethylated": pu, "k_by_association": rows}


def _validation_prior(s: Scenario) -> BiasPrior:
    """0b-D11 main arm for validation: Jeffreys concentrations re-centred on the true Se/Sp."""
    return BiasPrior(se=Prior.beta_mean_ess(min(s.se, 0.999), JEFFREYS_ESS_SE),
                     sp=Prior.beta_mean_ess(min(s.sp, 0.999), JEFFREYS_ESS_SP),
                     p_fp=Prior.beta_mean_ess(s.p_fp, 79))


def pba_demo(seed: int, draws: int) -> dict:
    s = BASE
    rng = np.random.default_rng(seed)
    d = simulate(s, rng)
    main = _validation_prior(s)
    out = {"true_log_hr": s.beta,
           "prior_note": ("Se/Sp: Jeffreys concentrations from Track A (ESS 31, 33; 0b-D11) re-centred on the "
                          "synthetic truth; p_FP Beta(mean 0.11, ESS 79), synthetic")}
    nv = _naive(d, True)
    out["naive"] = {"log_hr": float(nv.beta[0]), "se": float(nv.se[0])}
    for arm, prior in (("main", main), ("misspecified_minus_0.05", main.misspecified(-0.05))):
        r = pba_interval(d.time, d.event, d.x_obs, d.z, d.mgmt, prior, draws, rng)
        out[arm] = asdict(r)
    return out


def q2_restricted(rows: list[dict]) -> dict:
    qualifying = [r for r in rows if r.get("events") is not None and r.get("adjustment_set") is not None]
    if not qualifying:
        return {"run": False, "reason": "no published row has extracted events and adjustment set (plan 6.6)",
                "rows_checked": [r["study"] + " " + r["endpoint"] for r in rows]}
    return {"run": True, "rows": [r["study"] for r in qualifying],
            "note": "tipping surfaces run at real time with matched adjustment sets"}


# --------------------------------------------------------------------------- timing

def time_pilot(reps: int, pba_draws: int, seed: int) -> dict:
    """Plan 5.4: time a pilot of the base case (naive + corrected + PBA per repetition)."""
    rng = np.random.default_rng(seed)
    s = BASE
    prior = _validation_prior(s)
    t0 = time.perf_counter()
    for _ in range(reps):
        d = simulate(s, rng)
        _naive(d, True)
        fit_corrected(d.time, d.event, d.x_obs, d.z, d.mgmt, _analysis_bias(s))
        if pba_draws:
            pba_interval(d.time, d.event, d.x_obs, d.z, d.mgmt, prior, pba_draws, rng)
    per_rep = (time.perf_counter() - t0) / reps
    # cost of one corrected fit at a large n (for Q3 cells), to scale by n
    big = replace(BASE, n=1800, events=1350)
    d = simulate(big, rng)
    t1 = time.perf_counter()
    for _ in range(5):
        fit_corrected(d.time, d.event, d.x_obs, d.z, d.mgmt, _analysis_bias(big))
    fit_big = (time.perf_counter() - t1) / 5
    t2 = time.perf_counter()
    for _ in range(20):
        fit_corrected(d.time[:150], d.event[:150], d.x_obs[:150], d.z[:150], d.mgmt[:150], _analysis_bias(BASE))
    fit_small = (time.perf_counter() - t2) / 20
    return {"pilot_reps": reps, "pba_draws": pba_draws, "seconds_per_rep_base": per_rep,
            "corrected_fit_seconds_n150": fit_small, "corrected_fit_seconds_n1800": fit_big}


def project_compute(timing: dict, full_reps: int = PLAN_FULL_REPS, pba_draws: int = 200) -> dict:
    f150, f1800 = timing["corrected_fit_seconds_n150"], timing["corrected_fit_seconds_n1800"]
    slope = (f1800 - f150) / (1800 - 150)

    def fit_cost(n: int) -> float:
        return max(f150 + slope * (n - 150), f150)

    q3_rows = [r for r in q3_closed_form_table([LITERATURE["prevalence"]["base"]]) if r["se"] == r["sp"]]
    events = [r["events"] for r in q3_rows]
    mechs = core_mechanisms() + pairwise_mechanisms() + q3_corner_mechanisms(int(min(events)), int(max(events)))
    core = core_mechanisms()

    def ademp_hours(ms, draws):
        return sum(full_reps * fit_cost(m.n) * (1 + draws) for m in ms) / 3600.0

    conditions = ["nondiff", "diff+50", "diff-50", "pfp0.10", "pfp0.20", "pfp0.30", "adjusted"]
    q3_fits = 0.0
    for r in q3_rows:
        for mult in (0.8, 1.0, 1.25):
            n = int(math.ceil(r["events"] * mult / 0.75))
            q3_fits += full_reps * len(conditions) * fit_cost(n)
    out = {
        "assumption": "fit cost linear in n between the timed n=150 and n=1800 fits; naive Cox cost ignored (<5%)",
        "ademp_49_mechanisms_cpu_hours_known_params": ademp_hours(mechs, 0),
        f"ademp_49_mechanisms_cpu_hours_pba{pba_draws}": ademp_hours(mechs, pba_draws),
        f"ademp_25_core_cpu_hours_pba{pba_draws}": ademp_hours(core, pba_draws),
        "q3_simulation_cpu_hours_known_params": q3_fits / 3600.0,
        f"q3_simulation_cpu_hours_pba{pba_draws}": q3_fits * (pba_draws) / 3600.0,
        "plan_rule": f"if projected total > {CPU_HOUR_LIMIT} CPU-hours, run the 25 core mechanisms only (plan 5.4)",
    }
    total_pba = out[f"ademp_49_mechanisms_cpu_hours_pba{pba_draws}"]
    out["plan_rule_triggered_for_ademp_with_pba"] = total_pba > CPU_HOUR_LIMIT
    return out


# --------------------------------------------------------------------------- entry points

def run_synthetic(reps: int, q1_reps: int, sign_reps: int, q3_reps: int, pba_draws: int, seed: int,
                  out_path: Path, include_pairwise: bool = True, workers: int = 1) -> dict:
    t_start = time.perf_counter()
    result: dict = {"label": "SYNTHETIC - simulated inputs and placeholder covariate structure; no track result",
                    "plan": str(PLAN_FILE.relative_to(PROJECT_ROOT)), "plan_sha256": sha256_file(PLAN_FILE),
                    "date": _dt.date.today().isoformat(), "seed": seed}
    result["q3_closed_form"] = q3_closed_form_table()
    result["q3_exact_cox_limit_check"] = [
        {"hr": hr, "se": a, "sp": a, "prevalence": 0.57, "event_fraction": 0.73,
         "mixture_t0_log_hr": math.log(attenuated_hr_mixture(hr, 0.57, a, a)),
         "exact_limit_log_hr": cox_limit_misclassified(hr, 0.57, a, a, 0.73)}
        for hr in (1.5, 2.0) for a in LITERATURE["q3_accuracy_grid"]]
    result["enrolment"] = enrolment_table()
    result["transport_literature_only"] = transport()
    result["transport_with_synthetic_b2"] = transport(
        {"study": "SYNTHETIC B2 placeholder", "events": 12, "total": 60, "tag": "synthetic"})
    result["mgmt_route_k_cdkn2a_synthetic"] = {
        "brandes_rates": [21 / 23, 11 / 27],
        "k_at_placeholder_association": k_cdkn2a_from_mgmt(21 / 23, 11 / 27, 0.38, 0.45),
        "k_at_zero_association": k_cdkn2a_from_mgmt(21 / 23, 11 / 27, 0.45, 0.45),
        "note": "placeholder MGMT|CDKN2A shares; real values from Track C covariates; scenario, not measured"}

    t = time.perf_counter()
    result["gate_exposure_attenuation"] = exposure_attenuation_gate(reps=max(sign_reps, 50), seed=seed + 1)
    result["gate_signs_unadjusted"] = run_sign_gates(sign_reps, seed + 2)
    result["timing_gates_seconds"] = time.perf_counter() - t

    events = [r["events"] for r in result["q3_closed_form"] if r["prevalence"] == 0.57 and r["se"] == r["sp"]]
    mechs = core_mechanisms()
    if include_pairwise:
        mechs += pairwise_mechanisms() + q3_corner_mechanisms(int(min(events)), int(max(events)))
    t = time.perf_counter()
    result["ademp"] = _parallel_map(_mechanism_job, [(m, reps, seed + 100 + i) for i, m in enumerate(mechs)],
                                    workers)
    result["timing_ademp_seconds"] = time.perf_counter() - t
    result["ademp_summary"] = {
        "mechanisms": len(result["ademp"]), "reps_each": reps, "plan_gate_applicable": reps >= PLAN_FULL_REPS,
        "registered_estimator": "bias-reduced (0b-D6)",
        "bias_gate_d7": {"bias_reduced": bias_gate_d7(result["ademp"], "corrected"),
                         "mle_before_remedy": bias_gate_d7(result["ademp"], "corrected_mle")},
        "coverage_gate": {"bias_reduced": coverage_gate(result["ademp"], "corrected"),
                          "mle_before_remedy": coverage_gate(result["ademp"], "corrected_mle")},
    }
    gate_ok = (result["ademp_summary"]["bias_gate_d7"]["bias_reduced"]["pass"]
               and result["ademp_summary"]["coverage_gate"]["bias_reduced"]["pass"])
    result["ademp_summary"]["all_gates_pass"] = gate_ok
    result["ademp_summary"]["plan_6_5_consequence"] = (
        "gates pass: Q2 may run when rows qualify" if gate_ok
        else "a gate fails: report Q3 and Q1 from the simulation, state the failure; no Q2 (plan 6.5)")

    t = time.perf_counter()
    result["q1_forward"] = q1_forward_grid(q1_reps, seed + 3)
    result["timing_q1_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    jobs = [(lo, hi, 0.57, acc, cond, q3_reps, seed + 4)
            for lo, hi in LITERATURE["q3_hr_pairs"] for acc in (0.90, 0.99)
            for cond in ("nondiff", "diff+50", "pfp0.20", "adjusted")]
    result["q3_simulation_subset"] = _parallel_map(_q3_job, jobs, workers)
    result["timing_q3_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    result["pba_demo"] = pba_demo(seed + 5, pba_draws)
    result["timing_pba_seconds"] = time.perf_counter() - t
    result["q2"] = q2_restricted(LITERATURE["published_rows"])

    timing = time_pilot(reps=10, pba_draws=pba_draws, seed=seed + 6)
    result["pilot_timing"] = timing
    result["compute_projection"] = project_compute(timing, pba_draws=pba_draws)
    result["wall_seconds_total"] = time.perf_counter() - t_start
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=1, default=_json_default)
    return result


def _json_default(o):
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def run_real(root: Path = PROJECT_ROOT, reps: int = PLAN_FULL_REPS, workers: int = 1, seed: int = REAL_SEED,
             track_a: dict | None = None) -> dict:
    """Real analysis, known-parameter version. Refuses (IntegrationLockError) until the lock passes.

    Uses Track C's covariate structure in every grid. Not run here (recorded under "skipped"):
    PBA versions of the ADEMP and Q3 grids, and Q2 (plan 6.5).
    """
    t0 = time.perf_counter()
    inputs = require_real_inputs(root)
    b, c = inputs.track_b, inputs.track_c
    track_a = track_a or load_track_a()
    joins = b2_joins_transport(b.b2_ci[0], inputs.lock.b2_transport_rule)
    pooled = transport({"study": "Burdenko B2", "events": b.b2_numerator, "total": b.b2_denominator,
                        "tag": "Track B"} if joins else None)
    overrides = scenario_overrides_from_track_c(c)
    base = replace(BASE, **{k: v for k, v in overrides.items() if k != "prevalence_tcga"}).validate()
    out: dict = {
        "label": "REAL inputs; exploratory. Not blind to Track B/C results (see the lock file)",
        "registration_url": inputs.lock.registration_url, "git_tag": inputs.lock.git_tag,
        "track_a_sha256": track_a["sha256"], "track_b_sha256": b.sha256, "track_c_sha256": c.sha256,
        "seed": seed, "reps": reps, "track_b_exposure": b.exposure_status,
        "transport": pooled, "b2_joins_transport": joins,
        "c0_lower_bounds_on_label_error": c.c0_lower_bounds,
        "scenario_overrides_from_track_c": overrides,
        "assumed_not_from_tracks": {k: getattr(base, k) for k in (
            "beta_age", "beta_mgmt", "beta_kps", "baseline_median_weeks", "death_share", "diff_horizon_weeks")},
        "q3_closed_form": q3_closed_form_table(), "enrolment": enrolment_table(),
        "rna_label_jeffreys_priors": jeffreys_priors(track_a),
    }

    pfp_rows = transport_pfp_quantiles(pooled["dersimonian_laird"]["pooled_logit"], seed)
    out["transport_pfp_quantiles"] = pfp_rows
    jobs = [(replace(base, name="q1_transport", hr=hr, p_fp=pfp, adjusted=adj), f"transport tau={r['tau']} {q}", reps, seed)
            for r in pfp_rows for q, pfp in zip(("q10", "q50", "q90"), r["p_fp_q10_q50_q90"])
            for hr in (1.0, 1.5, 2.0) for adj in (False, True)]
    jobs += [(replace(base, name="q1_onset", hr=hr, onset_shares=shares, adjusted=adj), f"onset {nm}", reps, seed)
             for nm, shares in PLAN_ONSET_SCENARIOS.items() for hr in (1.0, 1.5, 2.0) for adj in (False, True)]
    if b.b2_by_mgmt is not None:
        route = mgmt_route_scenario(b.b2_by_mgmt, c.covariates["mgmt_methylated_by_cdkn2a"], seed)
        out["mgmt_route_scenario"] = route
        pu = route["psp_share_unmethylated"]
        if pu > 0:
            jobs += [(replace(base, name="q1_mgmt_route", hr=hr, p_fp=pu, fp_rr_mgmt=route["psp_share_methylated"] / pu,
                              correlation_scale=scale, adjusted=adj), f"mgmt route scale={scale}", reps, seed)
                     for scale in (0.0, 0.5, 1.0) for hr in (1.0, 1.5, 2.0) for adj in (False, True)]
    out["q1_forward"] = q1_forward_grid(reps, seed + 3, base, workers)
    out["q1_scenarios"] = _parallel_map(_q1_job, jobs, workers)

    events = [r["events"] for r in out["q3_closed_form"] if r["prevalence"] == 0.57 and r["se"] == r["sp"]]
    mechs = (core_mechanisms(base) + pairwise_mechanisms(base)
             + q3_corner_mechanisms(int(min(events)), int(max(events)), base))
    out["ademp"] = _parallel_map(_mechanism_job, [(m, reps, seed + 100 + i) for i, m in enumerate(mechs)], workers)
    out["ademp_gates"] = {"bias_gate_d7": bias_gate_d7(out["ademp"]), "coverage_gate": coverage_gate(out["ademp"])}

    q3_jobs = [(lo, hi, 0.57, acc, cond, reps, seed + 4, (0.8, 1.0, 1.25), 0, base)
               for lo, hi in LITERATURE["q3_hr_pairs"] for acc in LITERATURE["q3_accuracy_grid"]
               for cond in Q3_CONDITIONS]
    out["q3_simulation"] = _parallel_map(_q3_job, q3_jobs, workers)
    out["q2"] = {"run": False, "reason": "plan 6.5: the registered bias and coverage gates failed on synthetic data; "
                                         "also no published row has extracted events and adjustment set"}
    out["skipped"] = [
        "ADEMP with PBA draws (about 104 CPU-hours projected; 42 for the 25 core)",
        "Q3 with PBA draws (about 583 CPU-hours projected): Q3 uses known bias parameters, so it is not marginal "
        "over the priors as plan 6.3 defines, and has no 10th/90th prior-quantile version",
        "Q2 (plan 6.5)",
        "B2 as a direct p_FP scenario: no published PFS row has the criteria fields extracted, so the frozen "
        "row-matching rule sends every row to the transport prior",
        "Track C hazard ratios (C2): the plan gives them no role here, so they are not read or corrected",
    ]
    out["caveat_p_fp"] = ("Radbruch, Kong, Linhares and B2 are shares among flagged patients or first suspicious "
                          "visits; the simulator's p_FP is a per-patient probability. Using one for the other is an "
                          "assumption of the plan, not a measurement.")
    out["wall_seconds"] = time.perf_counter() - t0
    return out


def manifest(root: Path = PROJECT_ROOT) -> dict:
    return {rel: sha256_lf(root / rel) for rel in MANIFEST_FILES if (root / rel).exists()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--synthetic", action="store_true")
    mode.add_argument("--real", action="store_true")
    mode.add_argument("--manifest", action="store_true")
    ap.add_argument("--reps", type=int, default=100, help="repetitions per ADEMP mechanism (plan: 1000)")
    ap.add_argument("--q1-reps", type=int, default=100)
    ap.add_argument("--sign-reps", type=int, default=100)
    ap.add_argument("--q3-reps", type=int, default=100)
    ap.add_argument("--pba-draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--no-pairwise", action="store_true")
    ap.add_argument("--workers", type=int, default=1, help="processes for ADEMP and Q3 cells")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    if args.manifest:
        print(json.dumps(manifest(), indent=1))
        return 0
    if args.real:
        path = args.out or OUTPUT_DIR / f"integration_qba_real_{_dt.date.today():%Y-%m-%d}.json"
        if path.exists():
            raise SystemExit(f"{path} exists; the locked real run is run once and never overwritten")
        out = run_real(workers=args.workers)  # repetitions and seed are fixed by the lock
        path.write_text(json.dumps(out, indent=1, default=_json_default), encoding="utf-8")
        print(f"wrote {path}")
        return 0
    path = args.out or OUTPUT_DIR / f"integration_qba_synthetic_{_dt.date.today():%Y-%m-%d}.json"
    res = run_synthetic(args.reps, args.q1_reps, args.sign_reps, args.q3_reps, args.pba_draws, args.seed,
                        path, include_pairwise=not args.no_pairwise, workers=args.workers)
    print(f"wrote {path} ({path.stat().st_size} bytes) in {res['wall_seconds_total']:.1f} s")
    print(json.dumps(res["ademp_summary"], indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
