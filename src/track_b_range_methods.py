"""Track B: compare range-forecast methods on the six spent cohorts (development only).

Plan, pushed first: paper/trackB_range_methods_plan_2026-12-28.md
Run once: python src/track_b_range_methods.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm, t as student
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import QuantileRegressor

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "track_b_range_methods_20261228"
PAIRS = [ROOT / "output/track_b_code_audit_20261114/pooled4_pairs.csv",
         ROOT / "output/track_b_vig_cfb_waw_20261115/test_pairs.csv"]
Q = np.round(np.arange(0.05, 0.951, 0.05), 2)
FLOOR = 2.0        # log value treated as the detection limit by the event mixture
PRIOR_SD = 0.5
SEED, N_BOOT = 20261229, 10000
COMPARATORS = ["CONST", "GAUSS", "MOND", "LQR", "GBQ", "QRF", "CQR", "HCP", "LOCAL", "TLS"]


def load():
    cols = ["cohort", "patient_id", "dt_days", "y_in", "y_out"]
    d = pd.concat([pd.read_csv(p)[cols] for p in PAIRS], ignore_index=True)
    d["pkey"] = d.cohort + "|" + d.patient_id.astype(str)
    d["w"] = 1.0 / d.groupby("pkey").pkey.transform("size")
    d["r"], d["ldt"] = d.y_out - d.y_in, np.log(d.dt_days / 90.0)
    assert not d.isna().any().any()
    return d


def wq(x, w, q):
    """Weighted quantiles (inverse of the weighted empirical CDF)."""
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return x[o][np.minimum(np.searchsorted(c / c[-1], q), len(x) - 1)]


def feats(d):
    return np.c_[(d.y_in - 9.0) / 2.0, d.ldt]


def const(tr, te):
    return te.y_in.values[:, None] + wq(tr.r.values, tr.w.values, Q)[None]


def hcp(tr, te):
    w = tr.w / tr.groupby("cohort").w.transform("sum")
    return te.y_in.values[:, None] + wq(tr.r.values, w.values, Q)[None]


def gauss(tr, te):
    r, dt, w = tr.r.values, tr.dt_days.values, tr.w.values
    sd = lambda x, dt_: np.exp(x[0]) + np.exp(x[1]) * np.sqrt(dt_)
    nll = lambda x: -np.sum(w * norm.logpdf(r, 0, sd(x, dt)))
    x = min((minimize(nll, s, method="Nelder-Mead", options={"maxiter": 4000}) for s in ([0, -3], [-1, -2])), key=lambda o: o.fun).x
    return te.y_in.values[:, None] + sd(x, te.dt_days.values)[:, None] * norm.ppf(Q)[None]


def mond(tr, te):
    edges = np.quantile(tr.y_in, [0.2, 0.4, 0.6, 0.8])
    a, b = np.digitize(tr.y_in, edges), np.digitize(te.y_in, edges)
    tab = np.array([wq(tr.r.values[a == k], tr.w.values[a == k], Q) for k in range(5)])
    return te.y_in.values[:, None] + tab[b]


def lqr(tr, te):
    X, Z = feats(tr), feats(te)
    return te.y_in.values[:, None] + np.column_stack(
        [QuantileRegressor(quantile=q, alpha=0, solver="highs").fit(X, tr.r, sample_weight=tr.w).predict(Z) for q in Q])


def gbq(tr, te):
    X, Z = feats(tr), feats(te)
    return te.y_in.values[:, None] + np.column_stack(
        [GradientBoostingRegressor(loss="quantile", alpha=q, n_estimators=100, max_depth=2, learning_rate=0.05,
                                   min_samples_leaf=20, subsample=0.7, random_state=0).fit(X, tr.r, sample_weight=tr.w).predict(Z) for q in Q])


def qrf(tr, te):
    X, Z = feats(tr), feats(te)
    f = RandomForestRegressor(500, min_samples_leaf=20, random_state=0, n_jobs=-1).fit(X, tr.r, sample_weight=tr.w)
    A, B = f.apply(X), f.apply(Z)
    out = []
    for b in B:
        same = (A == b) * tr.w.values[:, None]
        out.append(wq(tr.r.values, (same / same.sum(0)).sum(1), Q))
    return te.y_in.values[:, None] + np.array(out)


def cqr(tr, te):
    """Shift each LQR quantile by the matching quantile of its cohort-held-out errors."""
    err, w = [], []
    for c in tr.cohort.unique():
        a, b = tr[tr.cohort != c], tr[tr.cohort == c]
        err.append(b.y_out.values[:, None] - lqr(a, b))
        w.append(b.w.values)
    err, w = np.vstack(err), np.concatenate(w)
    return lqr(tr, te) + np.array([wq(err[:, j], w, q) for j, q in enumerate(Q)])[None]


def local(tr, te):
    X, Z = feats(tr), feats(te)
    s = X.std(0)
    return te.y_in.values[:, None] + np.array(
        [wq(tr.r.values, tr.w.values * np.exp(-0.5 * (((X - z) / (0.5 * s)) ** 2).sum(1)), Q) for z in Z])


def tls(tr, te):
    X, Z, r, w = np.c_[np.ones(len(tr)), feats(tr)], np.c_[np.ones(len(te)), feats(te)], tr.r.values, tr.w.values
    nll = lambda x: -np.sum(w * student.logpdf(r, 1.5 + np.exp(x[6]), X @ x[:3], np.exp(np.clip(X @ x[3:6], -5, 5))))
    x = minimize(nll, np.zeros(7), method="L-BFGS-B", bounds=[(-5, 5)] * 7).x
    return te.y_in.values[:, None] + (Z @ x[:3])[:, None] + np.exp(Z @ x[3:6])[:, None] * student.ppf(Q, 1.5 + np.exp(x[6]))[None]


# ---- candidate: event mixture -------------------------------------------------------------
X0 = np.array([0.1, -0.1, 0.0, -0.5, 0.5, 1.0, -2.0, 0.5, 0.0, 1.0, 0.3])
BOUNDS = [(-2, 2), (-1.5, 0.5), (-1, 1), (-3, 1.5), (0, 1.5), (-3, 4), (-6, 1), (-1, 3), (-2, 2), (-1, 2), (-1, 1.5)]


def em_parts(x, y, ldt):
    mu = y + x[0] + x[1] * (y - 9) + x[2] * ldt
    sd = np.sqrt(np.exp(2 * x[3] + 2 * x[4] * ldt) + np.exp(2 * x[5] - 2 * y / 3))
    p = 1 / (1 + np.exp(-(x[6] + x[7] * ldt + x[8] * (y - 9) / 2)))
    return mu, sd, p, mu - np.exp(x[9]), np.sqrt(np.exp(2 * x[10]) + sd ** 2)


def em_nll(x, d, w, centre=None):
    y, yo = d.y_in.values, d.y_out.values
    mu, sd, p, m2, s2 = em_parts(x, y, d.ldt.values)
    dens = (1 - p) * norm.pdf(yo, mu, sd) + p * norm.pdf(yo, m2, s2)
    mass = (1 - p) * norm.cdf(FLOOR, mu, sd) + p * norm.cdf(FLOOR, m2, s2)
    v = -np.sum(w * np.log(np.where(yo <= FLOOR, mass, dens) + 1e-12))
    return v if centre is None else v + 0.5 * np.sum(((x - centre) / PRIOR_SD) ** 2)


def em_fit(d, centre=None):
    starts = [X0, X0 + 0.2, np.r_[X0[:6], -1.0, X0[7:]]] if centre is None else [centre]
    return min((minimize(em_nll, s, args=(d, d.w.values, centre), method="L-BFGS-B", bounds=BOUNDS) for s in starts), key=lambda o: o.fun).x


def em_quant(xs, te):
    g = np.linspace(FLOOR, 18, 1601)
    y, ldt = te.y_in.values, te.ldt.values
    F = np.zeros((len(te), len(g)))
    for x in xs:
        mu, sd, p, m2, s2 = (v[:, None] for v in em_parts(x, y, ldt))
        F += ((1 - p) * norm.cdf(g[None], mu, sd) + p * norm.cdf(g[None], m2, s2)) / len(xs)
    return np.array([np.where(Q <= f[0], 0.0, np.interp(Q, f, g)) for f in F])


def emg(tr, te):
    return em_quant([em_fit(tr)], te)


def emp(tr, te):
    c = em_fit(tr)
    return em_quant([em_fit(tr[tr.cohort == k], c) for k in sorted(tr.cohort.unique())], te)


METHODS = dict(CONST=const, GAUSS=gauss, MOND=mond, LQR=lqr, GBQ=gbq, QRF=qrf, CQR=cqr, HCP=hcp, LOCAL=local, TLS=tls, EMG=emg, EMP=emp)


def score(yq, y):
    yq = np.maximum(np.sort(yq, axis=1), 0.0)
    e = y[:, None] - yq
    lo, hi = yq[:, 0], yq[:, -1]
    return pd.DataFrame({"qs": 2 * np.maximum(Q * e, (Q - 1) * e).mean(1), "cov": ((y >= lo) & (y <= hi)).astype(float),
                         "width": hi - lo, "iscore": hi - lo + 20 * np.maximum(lo - y, 0) + 20 * np.maximum(y - hi, 0)})


def main():
    done = [f for f in ("result.json", "result_copy.txt") if (OUT / f).exists()]
    assert not done, f"{done} exists; this comparison runs once"
    d = load()
    rows = []
    for c in sorted(d.cohort.unique()):
        tr, te = d[d.cohort != c].reset_index(drop=True), d[d.cohort == c].reset_index(drop=True)
        for m, f in METHODS.items():
            s = score(f(tr, te), te.y_out.values)
            assert np.isfinite(s.values).all(), (c, m)
            rows.append(s.assign(method=m, cohort=c, pkey=te.pkey.values))
        print("held out", c, len(te), flush=True)
    pt = pd.concat(rows).groupby(["method", "cohort", "pkey"], as_index=False).mean()
    wide = pt.pivot(index=["cohort", "pkey"], columns="method", values="qs")
    coh = wide.index.get_level_values(0).values
    rng = np.random.default_rng(SEED)
    idx = np.hstack([np.where(coh == c)[0][rng.integers(0, (coh == c).sum(), (N_BOOT, (coh == c).sum()))] for c in np.unique(coh)])
    con = {}
    for m in COMPARATORS + ["EMG"]:
        x = (wide["EMP"] - wide[m]).values
        lo, hi = np.percentile(x[idx].mean(1), [2.5, 97.5])
        con[m] = {"diff": float(x.mean()), "ci95": [float(lo), float(hi)]}
    cov = pt.pivot_table(index="method", columns="cohort", values="cov")
    gate_a = all(con[m]["ci95"][1] < 0 for m in COMPARATORS)
    e = cov.loc["EMP"]
    gate_b = all(0.85 <= e[c] <= 0.97 for c in ["CFB", "LUMIERE", "MU", "UCSF"]) and all(e[c] >= 0.80 for c in ["UCSD", "WAW"])
    res = {"label": "DEVELOPMENT ONLY, SPENT COHORTS. Not a confirmation.", "n_pairs": len(d), "n_patients": int(d.pkey.nunique()),
           "pooled": pt.groupby("method")[["qs", "iscore", "cov", "width"]].mean().to_dict("index"),
           "qs_by_cohort": pt.pivot_table(index="method", columns="cohort", values="qs").to_dict("index"),
           "coverage_by_cohort": cov.to_dict("index"), "EMP_minus": con, "gate_A": bool(gate_a), "gate_B": bool(gate_b)}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "result.json").write_text(json.dumps(res, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
