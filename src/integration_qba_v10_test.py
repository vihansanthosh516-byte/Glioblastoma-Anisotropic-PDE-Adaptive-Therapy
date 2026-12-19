"""v10 fresh test. Rules: paper/integration_v10_single_caller_lock_2026-12-19.md."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L
from integration_qba_correct import BiasParams
from integration_qba_multi_test import outcome
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE
from integration_qba_v7b_search import prep
from integration_qba_v7d_search import est as v7d_est

REPS, SEED, Z = 200, 3_300_000_001, 1.959963984540054
SE, SP, N, NEV = 0.92, 0.83, 300, 220
OUT = L.OUTPUT / "integration_v10_test_2026-12-19.json"
CELLS = [(b, p) for p in (0.0, 0.10) for b in (0.0, 0.2, 0.4, 0.7)]


def job(a):
    (beta, pfp), seed = a
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=SE, sp=SP, p_fp=pfp, onset_shares=BASE.onset_shares)
    rows = []
    for _ in range(REPS):
        x = (rng.random(N) < 0.5).astype(float)
        z = np.column_stack([rng.standard_normal(N), (rng.random(N) < 0.4).astype(float), rng.standard_normal(N)])
        t, e = outcome(rng, x, z, np.array([0.2, -0.4, -0.2]), 0.02, beta, pfp, NEV)
        w = np.where(rng.random(N) < np.where(x == 1, 1 - SE, 1 - SP), 1 - x, x)
        d = SimpleNamespace(time=t, event=e, x_obs=w, z=z, mgmt=z[:, 1])
        rows.append(np.r_[L.one(d, bias), mcsimex(d, SE, SP, rng)])
    return np.array(rows)


def main():
    if OUT.exists():
        raise SystemExit("already used")
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(c, SEED + i) for i, c in enumerate(CELLS)])))
    np.savez_compressed(L.OUTPUT / "integration_v10_test.npz", arr=arr)
    C, R = arr.shape[:2]
    beta = np.array([c[0] for c in CELLS])
    bb = np.repeat(beta, R)
    nv, corr, s = prep(arr[:, :, :20])
    mc = arr[:, :, 20].ravel()
    q = np.full(C, 2 - SE - SP)
    ours = v7d_est((nv, corr, s, mc, q, R), ("v4", 0.25, 0.5, 0.2, 1))
    fl = L.fine_curves(arr[:, :, :20])
    ok = np.isfinite(fl).all(axis=1)
    lo, hi = L.interval(np.nan_to_num(fl, nan=-1e9), 1.05, 1.0)
    lo, hi = np.where(ok, lo, np.nan), np.where(ok, hi, np.nan)
    est = {"ours": ours, "naive": nv, "mcsimex_true_rates": mc, "rc": arr[:, :, 3].ravel(), "logF22": arr[:, :, 1].ravel()}
    res = {}
    for k, e in est.items():
        cr = np.sqrt(np.nanmean(((e - bb).reshape(C, R)) ** 2, axis=1))
        res[k] = {"rmse_cells_mean": float(cr.mean()), "rmse_by_cell": [round(float(v), 4) for v in cr],
                  "rmse_small": float(cr[beta <= 0.2].mean()), "rmse_mid": float(cr[beta == 0.4].mean()),
                  "rmse_large": float(cr[beta == 0.7].mean()), "wild_gt3": int(np.sum(abs(e) > 3)),
                  "failed": int(np.sum(~np.isfinite(e)))}
    cov = ((lo <= bb + 0.01) & (bb - 0.01 <= hi)).reshape(C, R).mean(axis=1)
    o, n = res["ours"], res["naive"]
    o.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()), cover_by_cell=[round(float(v), 3) for v in cov])
    rules = {"1_small_le_1.02_naive": o["rmse_small"] <= 1.02 * n["rmse_small"],
             "2_mid_le_1.02_naive": o["rmse_mid"] <= 1.02 * n["rmse_mid"],
             "3_large_le_0.90_naive": o["rmse_large"] <= 0.90 * n["rmse_large"]}
    for k in ("mcsimex_true_rates", "rc", "logF22"):
        rules[f"4_mean_le_{k}"] = o["rmse_cells_mean"] <= res[k]["rmse_cells_mean"]
    rules["5_cover_mean_0.93_0.97"] = 0.93 <= o["cover_mean"] <= 0.97
    rules["5_cover_min_0.90"] = o["cover_min"] >= 0.90
    rules["6_no_wild"] = o["wild_gt3"] == 0
    out = {"label": "v10 single-caller (GISTIC-like) fresh synthetic test, per-effect-size rules", "cells": CELLS,
           "PASS": all(rules.values()), "rules": rules, "methods": res}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({"PASS": out["PASS"], "rules": rules, "summary": {k: [round(v["rmse_small"], 4), round(v["rmse_mid"], 4),
          round(v["rmse_large"], 4), round(v["rmse_cells_mean"], 4)] for k, v in res.items()},
          "cover": [o["cover_mean"], o["cover_min"]]}, indent=1))


if __name__ == "__main__":
    main()
