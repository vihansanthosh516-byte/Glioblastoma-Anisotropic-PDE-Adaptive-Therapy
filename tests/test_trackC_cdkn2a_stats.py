"""Track C loop 4 statistics: known-answer tests for Cox/Firth/average-HR/landmark/PH/MICE/inference."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))
import trackC_cdkn2a_stats as S  # noqa: E402

LOG15 = math.log(1.5)


def ph_data(n, seed, log_hr=LOG15, cens_rate=0.5, z_coef=0.3):
    rng = np.random.default_rng(seed)
    x = (rng.random(n) < 0.5).astype(float)
    z = rng.normal(size=n)
    T = rng.exponential(1 / np.exp(log_hr * x + z_coef * z))
    C = rng.exponential(1 / cens_rate, n) if cens_rate > 0 else np.full(n, np.inf)
    return np.minimum(T, C), T <= C, np.column_stack([x, z])


def test_cox_matches_lifelines_without_ties():
    from lifelines import CoxPHFitter
    t, e, X = ph_data(800, 11)
    f = S.cox_fit(t, e, X, firth=False)
    cph = CoxPHFitter().fit(pd.DataFrame({"t": t, "e": e, "x": X[:, 0], "z": X[:, 1]}), "t", "e")
    assert f.converged
    np.testing.assert_allclose(f.beta, cph.params_.values, atol=1e-6)
    np.testing.assert_allclose(f.se, cph.standard_errors_.values, rtol=1e-4)


def test_firth_recovers_known_hr():
    t, e, X = ph_data(4000, 5)
    f = S.cox_fit(t, e, X, firth=True)
    assert f.converged
    assert abs(f.beta[0] - LOG15) < 0.12          # ~3 SE at n = 4000
    assert abs(f.beta[1] - 0.3) < 0.06


def test_firth_score_is_zero_at_penalised_optimum():
    """Analytic Firth score (with the third-derivative term) vanishes where the numerical gradient of
    l + 0.5 log|I| vanishes: checks the dI/dbeta algebra."""
    t, e, X = ph_data(120, 8)
    f = S.cox_fit(t, e, X, firth=True)
    tt, ee, Xs, _, blk, d, sx, wv = S._prep(t, e, X)

    def pen(b):
        ll, _, I, _ = S._cox_terms(Xs, ee, b, blk, d, sx, wv)
        return ll + 0.5 * np.linalg.slogdet(I)[1]
    h = 1e-5
    grad = np.array([(pen(f.beta + h * np.eye(2)[k]) - pen(f.beta - h * np.eye(2)[k])) / (2 * h) for k in range(2)])
    assert np.max(np.abs(grad)) < 1e-4


def test_firth_finite_under_monotone_likelihood():
    rng = np.random.default_rng(2)
    n = 60
    x = np.r_[np.zeros(30), np.ones(30)]
    t = rng.exponential(1, n)
    e = np.where(x == 1, False, rng.random(n) < 0.8)      # no events at all in the x = 1 group
    f = S.cox_fit(t, e, x[:, None], firth=True)
    assert np.isfinite(f.beta[0]) and f.beta[0] < -1
    g = S.cox_fit(t, e, x[:, None], firth=False)
    assert (not g.converged) or g.beta[0] < -10          # ordinary Cox diverges


def test_landmark_recovers_known_hr():
    """Constant hazards: conditioning on survival to a landmark and resetting the clock keeps HR 1.5."""
    rng = np.random.default_rng(21)
    n = 6000
    x = (rng.random(n) < 0.55).astype(float)
    T = rng.exponential(200 / math.log(2) / np.exp(LOG15 * x))
    C = rng.uniform(300, 1800, n)
    t, e = np.minimum(T, C), T <= C
    keep = t > 91
    f = S.cox_fit(t[keep] - 91, e[keep], x[keep][:, None], firth=True)
    assert abs(f.beta[0] - LOG15) < 0.08
    assert keep.mean() < 0.9                              # the landmark really removed early events


def test_average_hr_equals_cox_without_censoring_and_recovers_hr_with_it():
    t, e, X = ph_data(1500, 4, cens_rate=0)
    np.testing.assert_allclose(S.xu_oquigley_weights(t, e), 1.0, atol=1e-12)
    np.testing.assert_allclose(S.average_hr_fit(t, e, X).beta, S.cox_fit(t, e, X, firth=False).beta, atol=1e-8)
    t, e, X = ph_data(8000, 6, cens_rate=0.7)
    assert abs(S.average_hr_fit(t, e, X).beta[0] - LOG15) < 0.1


def test_average_hr_under_crossing_hazards_lies_between_period_hrs():
    """Piecewise HR 3 before t = 0.5, 0.5 after: the average HR lies between the two."""
    rng = np.random.default_rng(9)
    n = 6000
    x = (rng.random(n) < 0.5).astype(float)
    h1 = np.where(x == 1, 3.0, 1.0)
    h2 = np.where(x == 1, 0.5, 1.0)
    T1 = rng.exponential(1 / h1)
    T = np.where(T1 < 0.5, T1, 0.5 + rng.exponential(1 / h2))
    C = rng.uniform(0, 4, n)
    t, e = np.minimum(T, C), T <= C
    b = S.average_hr_fit(t, e, x[:, None]).beta[0]
    assert math.log(0.5) < b < math.log(3.0)


def test_schoenfeld_global_test_flags_non_ph_not_ph():
    t, e, X = ph_data(1000, 13)
    f = S.cox_fit(t, e, X, firth=False)
    assert S.schoenfeld_global_test(t, e, X, f.beta, f.cov)["p"] > 0.01
    rng = np.random.default_rng(14)
    n = 1000
    x = (rng.random(n) < 0.5).astype(float)
    T1 = rng.exponential(1 / np.where(x == 1, 4.0, 1.0))
    T = np.where(T1 < 0.3, T1, 0.3 + rng.exponential(1 / np.where(x == 1, 0.3, 1.0)))
    C = rng.uniform(0, 5, n)
    t2, e2 = np.minimum(T, C), T <= C
    g = S.cox_fit(t2, e2, x[:, None], firth=False)
    assert S.schoenfeld_global_test(t2, e2, x[:, None], g.beta, g.cov)["p"] < 1e-4


def test_nelson_aalen_known_values():
    t = np.array([1.0, 2.0, 2.0, 3.0, 4.0])
    e = np.array([True, True, False, True, False])
    H = S.nelson_aalen_at(t, e)
    np.testing.assert_allclose(H, [1 / 5, 1 / 5 + 1 / 4, 1 / 5 + 1 / 4, 1 / 5 + 1 / 4 + 1 / 2, 1 / 5 + 1 / 4 + 1 / 2])


def test_mice_preserves_prevalence_and_pipeline_recovers_hr():
    rng = np.random.default_rng(31)
    n = 2500
    x = (rng.random(n) < 0.5).astype(float)
    mg = (rng.random(n) < 0.4).astype(float)
    T = rng.exponential(1 / np.exp(LOG15 * x - 0.5 * mg))
    C = rng.exponential(2, n)
    t, e = np.minimum(T, C), T <= C
    mg_obs = mg.copy()
    mg_obs[rng.random(n) < 0.3] = np.nan
    aux = np.column_stack([x, e.astype(float), S.nelson_aalen_at(t, e)])
    imps = S.mice_impute({"mgmt": mg_obs}, {"mgmt": "binary"}, aux, 5, np.random.default_rng(1), cycles=5)
    assert len(imps) == 5
    for imp in imps:
        assert not np.isnan(imp["mgmt"]).any()
        np.testing.assert_array_equal(imp["mgmt"][~np.isnan(mg_obs)], mg_obs[~np.isnan(mg_obs)])
        assert abs(imp["mgmt"].mean() - 0.4) < 0.04
    b = [S.cox_fit(t, e, np.column_stack([x, imp["mgmt"]]), firth=True).beta for imp in imps]
    mb = np.mean(b, 0)
    assert abs(mb[0] - LOG15) < 0.1 and abs(mb[1] + 0.5) < 0.15
    # delta shift moves imputed prevalence in the stated direction
    hi = S.mice_impute({"mgmt": mg_obs}, {"mgmt": "binary"}, aux, 2, np.random.default_rng(1), cycles=3, mgmt_delta=3.0)
    assert hi[0]["mgmt"][np.isnan(mg_obs)].mean() > 0.8


def test_rubin_pool_known_values():
    r = S.rubin_pool([1.0, 2.0, 3.0], [0.5, 0.5, 0.5])
    assert r["est"] == 2.0
    assert r["se"] == pytest.approx(math.sqrt(0.5 + (4 / 3) * 1.0))


def test_cluster_bootstrap_keeps_whole_clusters():
    cl = np.array(["a"] * 3 + ["b"] * 5 + ["c"] * 2)
    idx = S.cluster_bootstrap_indices(cl, np.random.default_rng(0), "cluster")
    picked = cl[idx]
    for c in set(picked):
        assert (picked == c).sum() % (cl == c).sum() == 0
    assert len(S.cluster_bootstrap_indices(cl, np.random.default_rng(0), "patient")) == len(cl)
    with pytest.raises(ValueError):
        S.cluster_bootstrap_indices(cl, np.random.default_rng(0), "site")


def test_bootstrap_pvalues():
    pos = np.linspace(0.1, 1.0, 999)
    assert S.bootstrap_p_two_sided(pos) == pytest.approx(2 / 1000)
    sym = np.linspace(-1, 1, 1001)
    assert S.bootstrap_p_two_sided(sym) == pytest.approx(1.0)
    inside = np.linspace(-0.1, 0.1, 999)
    assert S.bootstrap_tost_p(inside, 0.223) == pytest.approx(1 / 1000)
    wide = np.linspace(-1, 1, 999)
    assert S.bootstrap_tost_p(wide, 0.223) > 0.3
    assert math.isnan(S.bootstrap_p_two_sided([np.nan]))


def test_holm_known_example():
    h = S.holm([0.01, 0.04, 0.03, 0.005])
    np.testing.assert_allclose(h["adjusted"], [0.03, 0.06, 0.06, 0.02])
    np.testing.assert_array_equal(h["rank"], [2, 4, 3, 1])
    np.testing.assert_allclose(h["ci_alpha"], [0.05 / 3, 0.05, 0.05 / 2, 0.05 / 4])


@pytest.mark.parametrize("estimable,holm_p,point,tost,expected", [
    (False, 0.001, 0.5, 0.001, "not_estimable"),
    (True, 0.01, 0.30, 0.9, "material"),
    (True, 0.01, -0.30, 0.9, "material"),
    (True, 0.01, 0.10, 0.01, "detectable_but_small"),
    (True, 0.20, 0.05, 0.01, "equivalent"),
    (True, 0.20, 0.05, 0.20, "imprecise"),
])
def test_c1_decision_rules(estimable, holm_p, point, tost, expected):
    assert S.c1_decision(estimable, holm_p, point, tost, 0.223) == expected


@pytest.mark.parametrize("ci,label", [
    ((1.1, 2.0), "harmful_consistent"),
    ((1.1, 1.4), "harmful_smaller"),
    ((0.7, 1.4), "excludes_published"),
    ((0.5, 0.9), "excludes_published_protective"),
    ((0.8, 2.0), "inconclusive"),
    ((float("nan"), 2.0), "not_estimable"),
])
def test_c2_labels(ci, label):
    assert S.c2_label(ci, 1.57) == label


def test_tipping_point():
    d = [-1.0, -0.5, 0.0, 0.5, 1.0]
    tp = S.tipping_point(d, ["x", "inc", "inc", "inc", "y"])
    assert tp == {"label_at_0": "inc", "tipping_delta_negative": -1.0, "tipping_delta_positive": 1.0}
    assert S.tipping_point(d, ["a"] * 5)["tipping_delta_positive"] is None
    with pytest.raises(ValueError):
        S.tipping_point([1.0], ["a"])
