"""Blended correction for a log HR with exposure-label error and false progression calls.

SYNTHETIC data only. `dev` is an exploratory design round; `confirm` uses new seeds and may only
be read against rules written down beforehand.

Methods compared on identical datasets:
  naive       Cox on the observed label and observed events (no correction)
  logF22      latent-label likelihood with a log-F(2,2) penalty on beta
  rc          regression calibration: X replaced by P(X=1 | X*, Z), false events in the likelihood.
              This is an ADAPTATION for external error rates, not Oh et al. 2021 itself, which
              needs a validation subset.
  map_T       latent-label likelihood with a N(0, T^2) prior on beta
  eb_diff     naive + K d, K = d^2 / (d^2 + Var d) (Mukherjee-Chatterjee 2008 style shrinkage)
  blend_att   naive + K d, K minimising the estimated MSE, with the bias of the naive estimate
              taken from the known-error attenuation a = Cov(naive, corrected) / Var(corrected)
"""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
from math import ceil
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy import optimize
from scipy.special import expit

from integration_qba_core import cox_fit
from integration_qba_correct import BiasParams, _Problem
from integration_qba_sim import BASE, simulate

OUTPUT = Path(__file__).resolve().parent.parent / "output"
Z975 = 1.959963984540054
MAP_SDS = (0.35, 0.5, 0.7)
OPTS = {"maxiter": 1000, "gtol": 1e-7, "ftol": 1e-12}


def _num_hess(grad, th):
    k = len(th)
    h = np.empty((k, k))
    for j in range(k):
        e = np.zeros(k)
        e[j] = 1e-5 * max(1.0, abs(th[j]))
        h[:, j] = (grad(th + e) - grad(th - e)) / (2 * e[j])
    return 0.5 * (h + h.T)


def _var0(h):
    try:
        v = np.linalg.inv(h)[0, 0]
    except np.linalg.LinAlgError:
        return np.nan
    return v if v > 0 else np.nan


def fit_penalised(prob, start, kind, value):
    """Penalised mode; kind 'logF' (value m) or 'normal' (value prior SD)."""
    def f(th):
        v, g = prob.nll_grad(th)
        b, g = th[0], g.copy()
        if kind == "logF":
            g[0] -= value / 2 - value * expit(b)
            return v - (value / 2 * b - value * np.logaddexp(0, b)), g
        g[0] += b / value ** 2
        return v + 0.5 * (b / value) ** 2, g
    r = optimize.minimize(f, start, jac=True, method="L-BFGS-B", options=OPTS)
    return r.x, _num_hess(lambda t: f(t)[1], r.x)


def fit_rc(prob, start):
    """Regression calibration with false events kept in the likelihood."""
    q, k = prob.q, prob.k

    def f_alpha(al):
        pi = expit(prob.zi @ al)
        m1, m0 = np.exp(prob.log_m[1]), np.exp(prob.log_m[0])
        den = pi * m1 + (1 - pi) * m0
        return -np.log(den).sum(), -prob.zi.T @ ((m1 - m0) * pi * (1 - pi) / den)
    al = optimize.minimize(f_alpha, start[1 + q + k:], jac=True, method="L-BFGS-B", options=OPTS).x
    pi = expit(prob.zi @ al)
    m1, m0 = np.exp(prob.log_m[1]), np.exp(prob.log_m[0])
    xhat = pi * m1 / (pi * m1 + (1 - pi) * m0)
    w = np.column_stack([xhat, prob.z])
    su, pg = prob.s_u[0], prob.pg[0]

    def f(th):
        e = np.exp(w @ th[:1 + q])
        lam = np.exp(th[1 + q:])
        hc, h = e * (prob.expo @ lam), e * lam[prob.piece]
        term = np.maximum(h * su + pg, 1e-300)
        r = np.where(prob.d, h * su / term, 0.0)
        ll = -hc + np.where(prob.d, np.log(term), np.log(su))
        g = np.r_[w.T @ (r - hc), -lam * (prob.expo.T @ e) + prob.onehot.T @ r]
        return -ll.sum(), -g
    r = optimize.minimize(f, start[:1 + q + k], jac=True, method="L-BFGS-B", options=OPTS)
    return r.x[0], _var0(_num_hess(lambda t: f(t)[1], r.x))


def blend_weight(bn, bc, vn, vc, cnc):
    """MSE-minimising weight on the corrected estimate with model-implied attenuation bias."""
    cnd, vd = cnc - vn, vc + vn - 2 * cnc
    a = float(np.clip(cnc / vc, 0.0, 1.0))
    b2 = (1 - a) ** 2 * max(bc ** 2 - vc, 0.0)
    return float(np.clip((b2 - cnd) / max(b2 + vd, 1e-12), 0.0, 1.0))


def estimate_all(d, bias, pieces=6):
    out = {}
    cov = np.column_stack([d.x_obs, d.z])
    nv = cox_fit(d.time, d.event, cov)
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, bias, pieces)
    start = prob.start()
    thc, hc = fit_penalised(prob, start, "logF", 2.0)
    vc = _var0(hc)
    out["logF22"] = (thc[0], vc)
    # Naive as a piecewise-exponential fit, to get influence values on the same footing.
    p0 = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, BiasParams(se=1.0, sp=1.0, p_fp=0.0), pieces)
    nb = 1 + prob.q + prob.k
    f0 = lambda t: p0.nll_grad(np.r_[t, start[nb:]])
    r0 = optimize.minimize(lambda t: (lambda v, g: (v, g[:nb]))(*f0(t)), start[:nb], jac=True,
                           method="L-BFGS-B", options=OPTS)
    h0 = _num_hess(lambda t: f0(t)[1][:nb], r0.x)
    vn = _var0(h0)
    out["naive"] = (nv.beta[0], vn)
    try:
        inf_n = p0.subject_scores(np.r_[r0.x, start[nb:]])[1][:, :nb] @ np.linalg.inv(h0)[:, 0]
        inf_c = prob.subject_scores(thc)[1] @ np.linalg.inv(hc)[:, 0]
        rho = np.corrcoef(inf_n, inf_c)[0, 1]
    except np.linalg.LinAlgError:
        rho = np.nan
    cnc = rho * np.sqrt(vn * vc)
    bn, bc = nv.beta[0], thc[0]
    if np.isfinite(cnc):
        diff, vd = bc - bn, max(vc + vn - 2 * cnc, 1e-12)
        for lab, k in (("eb_diff", diff ** 2 / (diff ** 2 + vd)), ("blend_att", blend_weight(bn, bc, vn, vc, cnc))):
            out[lab] = (bn + k * diff, (1 - k) ** 2 * vn + k ** 2 * vc + 2 * k * (1 - k) * cnc)
    else:
        out["eb_diff"] = out["blend_att"] = (np.nan, np.nan)
    for t in MAP_SDS:
        th, h = fit_penalised(prob, start, "normal", t)
        out[f"map_{t}"] = (th[0], _var0(h))
    out["rc"] = fit_rc(prob, start)
    return out


def cells(hrs, accs, events, pfps):
    return [replace(BASE, name=f"acc{se}_{sp}|hr{hr}|e{ev}|pfp{p}", hr=hr, se=se, sp=sp, events=ev,
                    n=ceil(ev / 0.75), p_fp=p) for (se, sp), hr, ev, p in product(accs, hrs, events, pfps)]


GRIDS = {
    "dev": cells((1.0, 1.5, 2.0), ((0.81, 0.68), (0.967, 0.75), (0.95, 0.95)), (110, 250, 500), (0.11, 0.30)),
    "confirm": cells((1.0, 1.25, 1.75, 2.5), ((0.81, 0.68), (0.967, 0.75), (0.90, 0.90)), (90, 180, 400), (0.15, 0.25)),
}
SEED0 = {"dev": 31_000_000, "confirm": 92_000_000}


def job(a):
    s, seed, reps = a
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, onset_shares=s.onset_shares)
    rows = []
    for _ in range(reps):
        rows.append({k: [float(x[0]), float(x[1])] for k, x in estimate_all(simulate(s, rng), bias).items()})
    return s.name, s.beta, rows


def run(stage, reps, workers):
    grid = GRIDS[stage]
    jobs = [(s, SEED0[stage] + i, reps) for i, s in enumerate(grid)]
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for name, b, rows in ex.map(job, jobs):
            res[name] = {"beta": b, "methods": {}}
            for m in rows[0]:
                v = np.array([r[m] for r in rows])
                ok = np.isfinite(v[:, 0])
                e, se = v[ok, 0] - b, np.sqrt(v[ok, 1])
                res[name]["methods"][m] = {
                    "n": int(ok.sum()), "bias": float(e.mean()), "rmse": float(np.sqrt(np.mean(e ** 2))),
                    "coverage": float(np.mean(np.abs(e) <= Z975 * se)), "wild": int((np.abs(v[ok, 0]) > 3).sum())}
    return res


def report(res):
    ms = list(next(iter(res.values()))["methods"])
    rm = {m: np.array([c["methods"][m]["rmse"] for c in res.values()]) for m in ms}
    best2 = np.minimum(rm["naive"], rm["logF22"])
    ora = np.min(np.array(list(rm.values())), axis=0)
    out = {}
    for m in ms:
        g = [c["methods"][m] for c in res.values()]
        cv = np.array([x["coverage"] for x in g])
        out[m] = {"mean_rmse": rm[m].mean(), "cells_below_naive": int((rm[m] < rm["naive"]).sum()),
                  "cells_below_logF22": int((rm[m] < rm["logF22"]).sum()),
                  "cells_below_both": int((rm[m] < best2).sum()), "worst_ratio_to_best": (rm[m] / ora).max(),
                  "mean_abs_bias": np.mean([abs(x["bias"]) for x in g]), "mean_cov": cv.mean(), "min_cov": cv.min(),
                  "wild": int(sum(x["wild"] for x in g))}
        out[m] = {k: round(float(x), 4) for k, x in out[m].items()}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=list(GRIDS))
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    r = run(a.stage, a.reps, a.workers)
    summ = report(r)
    path = OUTPUT / f"integration_qba_blend_{a.stage}_2026-12-16.json"
    if a.stage == "confirm" and path.exists():
        raise SystemExit("confirm stage already run once; refusing to overwrite")
    path.write_text(json.dumps({"stage": a.stage, "synthetic": True, "reps": a.reps, "cells": len(r),
                                "summary": summ, "results": r}, indent=1))
    print("cells", len(r))
    for m, x in summ.items():
        print(f"{m:10s}", x)
    for hr in sorted({k.split("|")[1] for k in r}):
        sub = [c for k, c in r.items() if f"|{hr}|" in k]
        print(hr, {m: round(float(np.mean([c["methods"][m]["rmse"] for c in sub])), 3) for m in summ})
