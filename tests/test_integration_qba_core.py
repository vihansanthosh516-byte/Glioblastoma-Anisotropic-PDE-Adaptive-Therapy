"""Closed-form checks for the loop-4 integration (paper/integration_plan_loop4_2026-12-13.md)."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from integration_qba_core import (  # noqa: E402
    IntegrationValueError, attenuated_hr_mixture, cox_fit, cox_limit_misclassified, dersimonian_laird,
    misclassified_per_100, observed_prevalence, q3_closed_form, schoenfeld_events,
)


def test_schoenfeld_matches_plan_section_6_2():
    assert math.ceil(schoenfeld_events(1.0, 1.5, 0.57)) == 195
    assert math.ceil(schoenfeld_events(1.5, 2.0, 0.57)) == 387
    # symmetric in the order of the two HRs
    assert schoenfeld_events(1.5, 1.0, 0.57) == pytest.approx(schoenfeld_events(1.0, 1.5, 0.57))


def test_enrolment_matches_plan_section_2():
    assert round(misclassified_per_100(0.57, 0.941, 0.983), 1) == 4.1
    assert round(misclassified_per_100(0.57, 0.923, 0.975), 1) == 5.5
    assert misclassified_per_100(0.57, 1.0, 1.0) == 0.0


def test_dersimonian_laird_matches_plan_section_5_1():
    dl = dersimonian_laird([9, 23, 10], [79, 73, 42])
    assert dl.logits == pytest.approx((-2.05, -0.78, -1.16), abs=0.01)
    assert dl.variances == pytest.approx((0.125, 0.063, 0.131), abs=0.001)
    # plan prints 15.9 for Kong from the rounded variance 0.063; unrounded 1/0.06348 = 15.75
    assert dl.weights == pytest.approx((8.0, 15.9, 7.6), abs=0.2)
    assert dl.pooled_logit == pytest.approx(-1.20, abs=0.01)
    assert dl.q == pytest.approx(8.6, abs=0.05)
    assert dl.c == pytest.approx(19.6, abs=0.1)
    assert dl.tau2 == pytest.approx(0.34, abs=0.005)
    assert dl.tau == pytest.approx(0.58, abs=0.005)


def test_dersimonian_laird_homogeneous_gives_zero_tau_and_rejects_zero_cells():
    assert dersimonian_laird([10, 20, 30], [100, 200, 300]).tau2 == 0.0
    with pytest.raises(IntegrationValueError):
        dersimonian_laird([0, 5], [10, 10])


def test_attenuation_identities():
    assert attenuated_hr_mixture(1.7, 0.57, 1.0, 1.0) == pytest.approx(1.7)
    assert attenuated_hr_mixture(1.0, 0.57, 0.8, 0.8) == pytest.approx(1.0)
    vals = [attenuated_hr_mixture(2.0, 0.57, a, a) for a in (0.8, 0.9, 0.95, 0.99, 1.0)]
    assert all(1.0 < v for v in vals) and vals == sorted(vals)
    assert observed_prevalence(0.57, 0.9, 0.8) == pytest.approx(0.57 * 0.9 + 0.43 * 0.2)
    with pytest.raises(IntegrationValueError):
        attenuated_hr_mixture(1.5, 0.57, 0.5, 0.5)


def test_q3_closed_form_perfect_labels_equals_schoenfeld_and_error_inflates():
    perfect = q3_closed_form(1.0, 1.5, 0.57, 1.0, 1.0)
    assert perfect.events == pytest.approx(schoenfeld_events(1.0, 1.5, 0.57))
    noisy = q3_closed_form(1.0, 1.5, 0.57, 0.9, 0.9)
    assert noisy.events > perfect.events
    assert noisy.hr_low_attenuated == pytest.approx(1.0)


def test_cox_fit_matches_lifelines_untied_and_brute_force_breslow_with_ties():
    lifelines = pytest.importorskip("lifelines")
    import pandas as pd
    rng = np.random.default_rng(3)
    n = 300
    x = rng.standard_normal((n, 3))
    t = np.round(rng.exponential(1, n) / np.exp(x @ np.array([0.5, -0.3, 0.2])), 1) + 0.1  # heavy ties
    e = rng.random(n) < 0.8
    # untied data: lifelines (Efron == Breslow without ties) must agree to numerical precision
    t2 = t + rng.random(n) * 1e-3
    ours2 = cox_fit(t2, e, x)
    df = pd.DataFrame(x, columns=["a", "b", "c"]).assign(T=t2, E=e.astype(int))
    ref2 = lifelines.CoxPHFitter().fit(df, "T", "E")
    assert ours2.converged
    assert ours2.beta == pytest.approx(ref2.params_.values, abs=1e-5)
    assert ours2.se == pytest.approx(ref2.standard_errors_.values, abs=1e-5)
    # tied data: lifelines only offers Efron, so check our Breslow score is zero by brute force
    ours = cox_fit(t, e, x)
    assert ours.converged
    r = np.exp(x @ ours.beta)
    score = np.zeros(3)
    for i in np.nonzero(e)[0]:
        at_risk = t >= t[i]
        score += x[i] - (r[at_risk, None] * x[at_risk]).sum(0) / r[at_risk].sum()
    assert np.max(np.abs(score)) < 1e-6


def test_cox_limit_reduces_to_truth_and_to_mixture_at_small_follow_up():
    assert cox_limit_misclassified(1.5, 0.57, 1.0, 1.0, 0.7) == pytest.approx(math.log(1.5), abs=1e-6)
    early = cox_limit_misclassified(1.5, 0.57, 0.85, 0.85, 0.001)
    assert early == pytest.approx(math.log(attenuated_hr_mixture(1.5, 0.57, 0.85, 0.85)), abs=1e-3)


def test_invalid_inputs_raise():
    with pytest.raises(IntegrationValueError):
        schoenfeld_events(1.5, 1.5, 0.57)
    with pytest.raises(IntegrationValueError):
        schoenfeld_events(1.0, 1.5, 1.0)
    with pytest.raises(IntegrationValueError):
        misclassified_per_100(0.57, 1.2, 0.9)


def test_bias_reduction_step_on_exponential_toy():
    """MLE of a log rate from n exponential times has bias log n - digamma(n) ~ 1/(2n); the
    one-step Kosmidis-Firth adjustment (empirical P, Q) must have the right sign and reduce it."""
    from scipy.special import digamma
    from integration_qba_correct import bias_reduction_step
    rng = np.random.default_rng(0)
    n, reps = 20, 20000
    mle, br = np.empty(reps), np.empty(reps)
    for k in range(reps):
        t = rng.exponential(1.0, n)
        th = math.log(n / t.sum())
        s = math.exp(th) * t
        mle[k] = th
        br[k] = th + bias_reduction_step((1 - s)[:, None], (-s)[:, None, None])[0]
    exact = math.log(n) - digamma(n)
    mcse = br.std() / math.sqrt(reps)
    assert mle.mean() == pytest.approx(exact, abs=4 * mle.std() / math.sqrt(reps))
    assert abs(br.mean()) < 0.5 * abs(mle.mean())       # at least halves the bias
    assert br.mean() > -3 * mcse                           # does not over-correct past zero
