"""v9 fresh test: interval validity. Rules: paper/integration_v9_interval_lock_2026-12-19.md."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L
from integration_qba_core import cox_fit
from integration_qba_multi import MultiProblem
from integration_qba_multi_test import outcome
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE
from integration_qba_v8_search import est as v8est

REPS, SEED, Z = 200, 3_150_000_001, 1.959963984540054
OUT = L.OUTPUT / "integration_v9_test_2026-12-19.json"
SESP = ((0.95, 0.95), (0.92, 0.83), (0.94, 0.90))
CELLS = [(b, p, 150, 110) for p in (0.0, 0.10, 0.20) for b in (0.0, 0.4, 0.7)] + \
        [(b, 0.10, 300, 220) for b in (0.0, 0.4, 0.7)]


def job(a):
    (beta, pfp, n, nev), seed = a
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(REPS):
        x = (rng.random(n) < 0.5).astype(float)
        z = np.column_stack([rng.standard_normal(n), (rng.random(n) < 0.4).astype(float), rng.standard_normal(n)])
        t, e = outcome(rng, x, z, np.array([0.2, -0.4, -0.2]), 0.02, beta, pfp, nev)
        W = np.column_stack([np.where(rng.random(n) < np.where(x == 1, 1 - se, 1 - sp), 1 - x, x) for se, sp in SESP])
        maj = (W.mean(axis=1) > 0.5).astype(float)
        f = cox_fit(t, e, np.column_stack([maj, z]))
        bm, vm = mcsimex(SimpleNamespace(time=t, event=e, x_obs=maj, z=z, mgmt=z[:, 1]), 0.95, 0.90, rng)
        Pl = MultiProblem(t, e, W, z, z[:, 1], 0.0, BASE.onset_shares, shared=False)
        P = MultiProblem(t, e, W, z, z[:, 1], pfp, BASE.onset_shares, shared=False)
        rows.append(np.r_[f.beta[0], f.se[0], bm, vm, L.profile_curve(Pl, Pl.start()), L.profile_curve(P, P.start())])
    return np.array(rows)


def curves(arr, j):
    C, R = arr.shape[:2]
    fl = L.fine_curves(np.concatenate([np.zeros((C, R, 5)), arr[:, :, j:j + 15]], axis=2))
    ok = np.isfinite(fl).all(axis=1)
    return np.nan_to_num(fl, nan=-1e9), ok


def main():
    if OUT.exists():
        raise SystemExit("already used")
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(c, SEED + i) for i, c in enumerate(CELLS)])))
    np.savez_compressed(L.OUTPUT / "integration_v9_test.npz", arr=arr)
    C, R = arr.shape[:2]
    beta = np.array([c[0] for c in CELLS])
    bb = np.repeat(beta, R)
    nv, nse, mc, mv = (arr[:, :, k].ravel() for k in range(4))
    fzl, okl = curves(arr, 4)
    fz, ok = curves(arr, 19)
    mle_l = np.where(okl, np.clip(L.FINE[np.argmax(fzl, axis=1)], -3, 3), np.nan)
    corr = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
    lo0, hi0 = L.interval(fz, 1.0, np.inf)
    s = np.clip((hi0 - lo0) / 3.92, 0.02, 2)
    ours = v8est((nv, corr, s, mc, None), (0.25, 0.2))
    lo, hi = L.interval(fz, 1.05, 1.0)
    lol, hil = L.interval(fzl, 1.0, np.inf)
    ms = np.sqrt(np.where(mv > 0, mv, np.nan))
    M = {"ours": (ours, np.where(ok, lo, np.nan), np.where(ok, hi, np.nan)),
         "naive_majority": (nv, nv - Z * nse, nv + Z * nse),
         "mcsimex_majority": (mc, mc - Z * ms, mc + Z * ms),
         "larsen_style": (mle_l, np.where(okl, lol, np.nan), np.where(okl, hil, np.nan))}
    res = {}
    for k, (e, l, h) in M.items():
        cr = np.sqrt(np.nanmean(((e - bb).reshape(C, R)) ** 2, axis=1))
        cov = ((l <= bb + 0.01) & (bb - 0.01 <= h)).reshape(C, R).mean(axis=1)
        res[k] = {"rmse_cells_mean": float(cr.mean()), "cover_mean": float(cov.mean()), "cover_min": float(cov.min()),
                  "cover_by_cell": [round(float(v), 3) for v in cov], "width_median": float(np.nanmedian(h - l)),
                  "rmse_by_cell": [round(float(v), 4) for v in cr], "wild_gt3": int(np.sum(abs(e) > 3)),
                  "failed": int(np.sum(~np.isfinite(e)))}
    o = res["ours"]
    rules = {"1_ours_cover_mean_0.93_0.97": 0.93 <= o["cover_mean"] <= 0.97, "1_ours_cover_min_0.90": o["cover_min"] >= 0.90}
    for k in ("naive_majority", "mcsimex_majority", "larsen_style"):
        rules[f"2_{k}_cover_min_below_0.90"] = res[k]["cover_min"] < 0.90
    rules["3_width_le_2x_naive"] = o["width_median"] <= 2.0 * res["naive_majority"]["width_median"]
    rules["4_rmse_le_1.05x_best_rival"] = o["rmse_cells_mean"] <= 1.05 * min(res[k]["rmse_cells_mean"] for k in res if k != "ours")
    rules["5_no_wild"] = o["wild_gt3"] == 0
    out = {"label": "v9 interval-validity fresh synthetic test (callers from real label check)", "cells": CELLS,
           "PASS": all(rules.values()), "rules": rules, "methods": res}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({"PASS": out["PASS"], "rules": rules,
                      "summary": {k: [round(v["rmse_cells_mean"], 4), round(v["cover_mean"], 3), round(v["cover_min"], 3),
                                      round(v["width_median"], 3)] for k, v in res.items()}}, indent=1))


if __name__ == "__main__":
    main()
