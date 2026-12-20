"""Phase 4 diagnostic on DESIGN seeds (not a test). paper/FIX_PLAN_2026-12-20.md.
Grid: beta {-0.7,-0.4,0,0.2,0.4,0.6,0.8,1.0} x spec {correct, misspec}. Se/Sp 0.92/0.83 truth; methods get a
validation-sample posterior (n_val 100). PBA: K=4 posterior draws per rep for the interval.
Writes output/integration_phase4_rows.npz and output/integration_phase4_design.json."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_gen3 as G
import integration_qba_harness as H
import integration_qba_learn as L

REPS, K, SEED = 60, 4, 7_200_000_000
BETAS = (-0.7, -0.4, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
SPECS = {"correct": dict(pfp_true=0.10, pfp_assumed=0.10),
         "misspec": dict(pfp_true=0.15, pfp_assumed=0.10, weibull_k=1.3, onset_true=(0.3, 0.4, 0.3),
                         confound=True, purity_diff=True)}
CELLS = [(b, s) for s in SPECS for b in BETAS]
NROW = 23 + K * len(L.COARSE) + 2


def cell(b, s):
    return G.Cell(beta=b, **SPECS[s])


def job(a):
    (b, s), seed = a
    rng, c, coefs = np.random.default_rng(seed), cell(b, s), G.load_coefs()
    out = np.full((REPS, NROW), np.nan)
    for r in range(REPS):
        d = G.gen(rng, c, coefs)
        v = G.validation(rng, c.se, c.sp, c.n_val)
        row = G.fit_cell_row(d, v, c.pfp_assumed, rng)
        pc = G.pba_curves(d, v, c.pfp_assumed, K, rng)
        pcs = np.full((K, len(L.COARSE)), np.nan)
        for i, p in enumerate(pc):
            pcs[i] = p
        out[r] = np.r_[row, pcs.ravel(), v.se_hat, v.sp_hat]
    return out


def score(arr):
    C, R = arr.shape[:2]
    beta = np.array([c[0] for c in CELLS])
    bb = np.repeat(beta, R)
    se_hat, sp_hat = arr[:, :, -2].ravel(), arr[:, :, -1].ravel()
    one = arr[:, :, :22]
    est = {k: f(one, se_hat, sp_hat) for k, f in H.REGISTRY.items()}
    est["psp_naive"] = arr[:, :, 22].ravel()
    res = {}
    for k, e in est.items():
        cr = H.rmse_by_cell(e, beta, R)
        bias = np.nanmean((e - bb).reshape(C, R), axis=1)
        res[k] = {"rmse_by_cell": np.round(cr, 4).tolist(), "bias_by_cell": np.round(bias, 4).tolist(),
                  "rmse_mean_correct": float(cr[:8].mean()), "rmse_mean_misspec": float(cr[8:].mean()),
                  "failed": int(np.sum(~np.isfinite(e)))}
    fz, ok = H._curves(one)
    lo, hi = H.exact_interval(np.where(ok[:, None], fz, np.nan), 1.0, np.inf)
    pb = arr[:, :, 23:23 + K * len(L.COARSE)].reshape(-1, K, len(L.COARSE))
    pf = np.array([G.pba_fine([c for c in p if np.isfinite(c).sum() >= 5]) for p in pb])
    plo, phi = H.exact_interval(pf, 1.0, np.inf)
    cov = {"mle_LR_plugin": H.coverage(lo, hi, bb), "mle_LR_pba": H.coverage(plo, phi, bb)}
    ivl = {k: {"cover_by_cell": np.round(v.reshape(C, R).mean(axis=1), 3).tolist(),
               "cover_mean": float(v.mean())} for k, v in cov.items()}
    ivl["mle_LR_plugin"]["width_median"] = float(np.nanmedian(hi - lo))
    ivl["mle_LR_pba"]["width_median"] = float(np.nanmedian(phi - plo))
    return {"cells": CELLS, "reps": R, "K": K, "seed": SEED, "design_only": True, "estimators": res, "intervals": ivl}


if __name__ == "__main__":
    p = L.OUTPUT / "integration_phase4_rows.npz"
    if not p.exists():
        with ProcessPoolExecutor(max_workers=7) as ex:
            arr = np.array(list(ex.map(job, [(c, SEED + i) for i, c in enumerate(CELLS)])))
        np.savez_compressed(p, arr=arr)
    arr = np.load(p)["arr"]
    out = score(arr)
    (L.OUTPUT / "integration_phase4_design.json").write_text(json.dumps(out, indent=1))
    for k, v in out["estimators"].items():
        print(f"{k:12s} correct {v['rmse_mean_correct']:.4f} misspec {v['rmse_mean_misspec']:.4f} fail {v['failed']}")
    print(json.dumps({k: (round(v["cover_mean"], 3), round(v["width_median"], 3)) for k, v in out["intervals"].items()}))
