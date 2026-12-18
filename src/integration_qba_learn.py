"""Learn a stabilised correction from failed runs. SYNTHETIC data only.

Stage `curves`: for random settings, store each fake study's profile log-likelihood curve for the
log HR (nuisance parameters maximised out), plus the naive, rc and logF22 results.
Stage `search`: every design is a function of the stored curve, so thousands can be scored without
refitting. Settings are split into folds; a design is chosen on some folds and scored on the rest.
Stage `test`: new random settings and seeds, one fixed design (see integration_learn_design.json).

Design: point = posterior mean under w N(0, s1^2) + (1-w) N(0, s2^2) (two-part prior: most effects
small, some large). Interval = {b : 2 (max l - l(b)) <= c * 3.84} with an optional weak N(0, si^2)
prior, so the strong prior that broke coverage no longer touches the interval.
"""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy import optimize
from scipy.interpolate import PchipInterpolator

from integration_qba_blend import _var0, fit_penalised, fit_rc
from integration_qba_core import cox_fit
from integration_qba_correct import BiasParams, _Problem
from integration_qba_sim import BASE, simulate

OUTPUT = Path(__file__).resolve().parent.parent / "output"
COARSE = np.array([-4, -3, -2.2, -1.6, -1.1, -0.7, -0.35, 0, 0.35, 0.7, 1.1, 1.6, 2.2, 3, 4.0])
FINE = np.linspace(-4, 4, 401)
SEED0 = {"train": 410_000_000, "test": 870_000_000, "test3": 1_530_000_000}
NUIS_SD = 3.0  # weak prior on covariate effects and label-model slopes; stops nuisance drift


def settings(stage, n_cells):
    rng = np.random.default_rng(SEED0[stage])
    out = []
    for i in range(n_cells):
        lhr = 0.0 if i % 5 == 0 else rng.uniform(np.log(0.4), np.log(3.0))
        while True:
            se, sp = rng.uniform(0.78, 0.99), rng.uniform(0.66, 0.99)
            if se + sp > 1.45:
                break
        ev = int(np.exp(rng.uniform(np.log(80), np.log(500))))
        out.append(replace(BASE, name=f"{stage}{i:03d}", hr=float(np.exp(lhr)), se=float(se), sp=float(sp),
                           events=ev, n=int(np.ceil(ev / rng.uniform(0.6, 0.85))), p_fp=float(rng.uniform(0.05, 0.3)),
                           prevalence=float(rng.uniform(0.4, 0.65))))
    return out


def profile_curve(prob, th_start):
    """Profile log-likelihood on COARSE, warm-started outward from the starting value."""
    slopes = np.r_[np.arange(1, 1 + prob.q), np.arange(prob.n_par - prob.q, prob.n_par)]

    def f(nu, b):
        th = np.r_[b, nu]
        v, g = prob.nll_grad(th)
        g = g.copy()
        g[slopes] += th[slopes] / NUIS_SD ** 2
        return v + 0.5 * np.sum((th[slopes] / NUIS_SD) ** 2), g[1:]
    n = len(COARSE)
    ll, nus = np.full(n, -np.inf), [None] * n
    mid = int(np.argmin(abs(COARSE - th_start[0])))

    def fit(j, nu0):
        r = optimize.minimize(f, nu0, args=(COARSE[j],), jac=True, method="L-BFGS-B",
                              options={"maxiter": 300, "gtol": 1e-4, "ftol": 1e-10})
        if np.isfinite(r.fun) and -r.fun > ll[j]:
            ll[j], nus[j] = -r.fun, r.x
    for order in (range(mid, n), range(mid - 1, -1, -1)):
        for j in order:
            prev = None if j == mid else nus[j - 1 if order.step == 1 else j + 1]
            fit(j, th_start[1:] if prev is None else prev)
            if nus[j] is None:  # fit failed: keep the curve going from the fresh start
                fit(j, th_start[1:])
    # v3 repair: a profile maximum can only go up, so refit any point from a better neighbour's
    # nuisance values (and from the fresh start) until nothing improves. Removes stuck staircases.
    for _ in range(3):
        before = ll.copy()
        for j in list(range(n)) + list(range(n - 1, -1, -1)):
            for k in (j - 1, j + 1):
                if 0 <= k < n and nus[k] is not None and ll[k] > ll[j] + 0.5:
                    fit(j, nus[k])
            if 0 < j < n - 1 and ll[j] < 0.5 * (ll[j - 1] + ll[j + 1]) - 1:  # dent: profile should be smooth
                fit(j, th_start[1:])
        if np.allclose(before, ll, equal_nan=True):
            break
    return ll - ll.max()


def one(d, bias):
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, bias, 6)
    st = prob.start()
    nv = cox_fit(d.time, d.event, np.column_stack([d.x_obs, d.z]))
    thc, hc = fit_penalised(prob, st, "logF", 2.0)
    rc, vrc = fit_rc(prob, st)
    start = thc if abs(thc[0]) < 3 else st
    return np.r_[nv.beta[0], thc[0], _var0(hc), rc, vrc, profile_curve(prob, start)]


def job(a):
    s, seed, reps = a
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, onset_shares=s.onset_shares)
    return np.array([one(simulate(s, rng), bias) for _ in range(reps)])


def make_curves(stage, n_cells, reps, workers):
    ss = settings(stage, n_cells)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        arr = np.array(list(ex.map(job, [(s, SEED0[stage] + 1 + i, reps) for i, s in enumerate(ss)])))
    meta = np.array([[s.beta, s.se, s.sp, s.events, s.n, s.p_fp, s.prevalence] for s in ss])
    np.savez_compressed(OUTPUT / f"integration_learn_{stage}_curves.npz", arr=arr, meta=meta)
    return arr, meta


def fine_curves(arr):
    """Fine curves. Non-finite grid points (failed inner fits) are skipped; a curve with fewer
    than 5 finite points is unusable and returned as NaN (scored as a miss by the caller)."""
    c = arr[:, :, 5:].reshape(-1, len(COARSE))
    f = np.full((len(c), len(FINE)), np.nan)
    for i, row in enumerate(c):
        ok = np.isfinite(row)
        if ok.sum() >= 5:
            f[i] = PchipInterpolator(COARSE[ok], row[ok])(FINE)
    return f - np.nanmax(f, axis=1, keepdims=True) if np.isfinite(f).any() else f


def log_prior(s1, s2, w):
    a = np.log(w) - np.log(s1) - 0.5 * (FINE / s1) ** 2
    b = np.log1p(-w) - np.log(s2) - 0.5 * (FINE / s2) ** 2 if w < 1 else np.full(len(FINE), -np.inf)
    return np.logaddexp(a, b)


def point(fl, s1, s2, w, w0=0.0):
    """Posterior mean; w0 is a point mass at log HR 0 (a 'no effect' spike, v3)."""
    lp = fl + log_prior(s1, s2, w)
    m = lp.max(axis=1, keepdims=True)
    p = np.exp(lp - m)
    slab = p.sum(axis=1) * (FINE[1] - FINE[0])
    mean_slab = p @ FINE / p.sum(axis=1)
    if w0 <= 0:
        return mean_slab
    spike = w0 * np.exp(fl[:, int(np.argmin(abs(FINE)))] - m[:, 0])
    return (1 - w0) * slab * mean_slab / ((1 - w0) * slab + spike)


def interval(fl, c, si):
    g = fl - 0.5 * (FINE / si) ** 2 if np.isfinite(si) else fl
    inside = 2 * (g.max(axis=1, keepdims=True) - g) <= c * 3.8415
    lo = FINE[inside.argmax(axis=1)]
    hi = FINE[len(FINE) - 1 - inside[:, ::-1].argmax(axis=1)]
    return lo, hi


def cell_stats(est, beta, shape):
    return np.sqrt(np.mean((est.reshape(shape) - beta[:, None]) ** 2, axis=1))


def baselines(arr, beta):
    out = {}
    for lab, j, v in (("naive", 0, None), ("logF22", 1, 2), ("rc", 3, 4)):
        e = arr[:, :, j]
        out[lab] = {"rmse": np.sqrt(np.nanmean((e - beta[:, None]) ** 2, axis=1))}
        if v is not None:
            se = np.sqrt(arr[:, :, v])
            out[lab]["cover"] = np.mean(np.abs(e - beta[:, None]) <= 1.96 * se, axis=1)
            out[lab]["width"] = np.nanmedian(2 * 1.96 * se, axis=1)
    return out


def search(arr, meta, folds=6):
    beta, shape = meta[:, 0], arr.shape[:2]
    fl, base = fine_curves(arr), baselines(arr, meta[:, 0])
    pts = {}
    for s1, s2, w, w0 in product((0.1, 0.15, 0.25, 0.35, 0.5), (0.6, 0.8, 1.0, 1.5), (0.2, 0.35, 0.5, 0.7, 1.0),
                                 (0.0, 0.1, 0.2, 0.3)):
        if s2 > s1 and not (w == 1.0 and s2 != 0.6):
            pts[(s1, s2, w, w0)] = cell_stats(point(fl, s1, s2, w, w0), beta, shape)
    ivs = {}
    for c, si in product((1.0, 1.05, 1.1, 1.15, 1.2), (1.0, 1.5, 2.0, np.inf)):
        lo, hi = interval(fl, c, si)
        b = np.repeat(beta, shape[1])
        ivs[(c, si)] = (((lo <= b + 0.01) & (b - 0.01 <= hi)).reshape(shape).mean(axis=1),
                        np.median((hi - lo).reshape(shape), axis=1))
    fold = np.arange(shape[0]) % folds
    # Point score: mean RMSE plus the worst relative loss to the best rival (learns from worst cells).
    rival = np.min([base[k]["rmse"] for k in base], axis=0)
    # v3 lesson: the pass rule is mean RMSE against each rival, so score exactly that, with a guard on worst cells.
    p_score = lambda r, m: (max(r[m].mean() / base[k]["rmse"][m].mean() for k in base)
                            + 0.5 * max(0.0, np.quantile(r[m] / rival[m], 0.95) - 1.35))
    # Interval score: distance of coverage from 0.95 (low side counts triple) plus relative width.
    i_score = lambda cw, m: (np.mean(np.where(cw[0][m] < .95, 3, 1) * abs(cw[0][m] - .95))
                             + 2 * max(0, 0.925 - np.quantile(cw[0][m], 0.02)) + 0.05 * np.mean(cw[1][m] / base["logF22"]["width"][m]))
    ho_p, ho_c, ho_w, picks = np.empty(shape[0]), np.empty(shape[0]), np.empty(shape[0]), []
    for k in range(folds):
        tr, te = fold != k, fold == k
        bp, bi = min(pts, key=lambda q: p_score(pts[q], tr)), min(ivs, key=lambda q: i_score(ivs[q], tr))
        ho_p[te], ho_c[te], ho_w[te] = pts[bp][te], ivs[bi][0][te], ivs[bi][1][te]
        picks.append([bp, bi])
    al = np.ones(shape[0], bool)
    best = (min(pts, key=lambda q: p_score(pts[q], al)), min(ivs, key=lambda q: i_score(ivs[q], al)))
    return best, picks, summary(ho_p, ho_c, ho_w, base, beta), len(pts) * len(ivs)


def summary(r, c, w, base, beta):
    out = {"rmse": r.mean(), **{f"rmse_{k}": base[k]["rmse"].mean() for k in base},
           "cover_mean": c.mean(), "cover_min": c.min(), "cells_cover_below_0.90": int((c < .9).sum()),
           "width_vs_logF22": np.mean(w / base["logF22"]["width"]), "width_vs_rc": np.mean(w / base["rc"]["width"]),
           "rc_cover_min": base["rc"]["cover"].min(), "logF22_cover_min": base["logF22"]["cover"].min()}
    for k in base:
        out[f"cells_better_than_{k}"] = int((r < base[k]["rmse"]).sum())
    for lab, m in (("null", beta == 0), ("small", (beta != 0) & (abs(beta) < .4)), ("large", abs(beta) >= .4)):
        out[f"rmse_{lab}"] = {"design": r[m].mean(), **{k: base[k]["rmse"][m].mean() for k in base}, "cells": int(m.sum())}
    return json.loads(json.dumps(out, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["curves", "search", "test"])
    ap.add_argument("--cells", type=int, default=120)
    ap.add_argument("--reps", type=int, default=150)
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    dpath = OUTPUT / "integration_learn_design.json"
    if a.stage == "curves":
        from integration_qba_blend import GRIDS
        if not (OUTPUT / "integration_learn_train3_curves.npz").exists():
            arr, meta = make_curves("train", a.cells, a.reps, a.workers)
            np.savez_compressed(OUTPUT / "integration_learn_train3_curves.npz", arr=arr, meta=meta)
        arr = np.load(OUTPUT / "integration_learn_train3_curves.npz")["arr"]
        # v2 test settings are spent: they become training data, refitted with the v3 curve code.
        ss = settings("test", 54) + [g for g in GRIDS["confirm"] if g.hr == 2.5]
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            arr2 = np.array(list(ex.map(job, [(g, 1_270_000_000 + i, a.reps) for i, g in enumerate(ss)])))
        np.savez_compressed(OUTPUT / "integration_learn_spent_curves.npz", arr=arr2,
                            meta=np.array([[g.beta, g.se, g.sp, g.events, g.n, g.p_fp, g.prevalence] for g in ss]))
        print(arr.shape, arr2.shape, "finite", np.isfinite(arr).mean(), np.isfinite(arr2).mean())
    elif a.stage == "search":
        zs = [np.load(OUTPUT / f) for f in ("integration_learn_train3_curves.npz", "integration_learn_spent_curves.npz")]
        best, picks, s, n = search(np.concatenate([z["arr"] for z in zs]), np.concatenate([z["meta"] for z in zs]))
        print("designs tried", n, "\nbest", best, "\nfold picks", picks)
        print(json.dumps(s, indent=1))
        dpath.write_text(json.dumps({"point": best[0], "interval": best[1], "held_out": s, "designs_tried": n}, default=float, indent=1))
    else:
        tpath = OUTPUT / "integration_learn_test_result.json"
        if tpath.exists():
            raise SystemExit("test settings already used; change the seed block for a new version")
        des = json.loads(dpath.read_text())
        arr, meta = make_curves("test", a.cells, a.reps, a.workers)
        fl, shape = fine_curves(arr), arr.shape[:2]
        lo, hi = interval(fl, *des["interval"])
        b = np.repeat(meta[:, 0], shape[1])
        s = summary(cell_stats(point(fl, *des["point"]), meta[:, 0], shape),
                    ((lo <= b + 0.01) & (b - 0.01 <= hi)).reshape(shape).mean(axis=1), np.median((hi - lo).reshape(shape), axis=1),
                    baselines(arr, meta[:, 0]), meta[:, 0])
        tpath.write_text(json.dumps({"design": des, "cells": a.cells, "reps": a.reps, "result": s}, indent=1))
        print(json.dumps(s, indent=1))
