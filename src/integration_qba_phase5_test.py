"""Phase 5 fresh test. Rules: paper/integration_phase5_lock_2026-12-20.md. Run once."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_gen3 as G
import integration_qba_harness as H
import integration_qba_learn as L
import integration_qba_phase4 as P4

P4.REPS, P4.SEED = 150, 7_300_000_000
OUT = L.OUTPUT / "integration_phase5_test_2026-12-20.json"
NPZ = L.OUTPUT / "integration_phase5_rows.npz"


def job(a):
    P4.REPS = 150  # set inside each worker (Windows spawn re-imports P4 with REPS 60)
    return P4.job(a)


def wald(arr, b, v, bb, C, R):
    e, s = arr[:, :, b].ravel(), np.sqrt(np.abs(arr[:, :, v].ravel()))
    return H.coverage(e - H.Z * s, e + H.Z * s, bb).reshape(C, R).mean(axis=1)


def valid(cov):
    return bool(0.93 <= cov[:8].mean() <= 0.97 and 0.93 <= cov[8:].mean() <= 0.97 and cov.min() >= 0.88)


def main():
    if OUT.exists() or NPZ.exists():
        raise SystemExit("already used")
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(c, P4.SEED + i) for i, c in enumerate(P4.CELLS)])))
    np.savez_compressed(NPZ, arr=arr)
    C, R = arr.shape[:2]
    bb = np.repeat([c[0] for c in P4.CELLS], R)
    K, nc = P4.K, len(L.COARSE)
    pb = arr[:, :, 23:23 + K * nc].reshape(-1, K, nc)
    pf = np.array([G.pba_fine([c for c in p if np.isfinite(c).sum() >= 5]) for p in pb])
    lo, hi = H.exact_interval(pf, 1.0, np.inf)
    ours = H.coverage(lo, hi, bb).reshape(C, R).mean(axis=1)
    riv = {"mcsimex": wald(arr, 20, 21, bb, C, R), "rc": wald(arr, 3, 4, bb, C, R), "logF22": wald(arr, 1, 2, bb, C, R)}
    failed = float(np.mean(~np.isfinite(lo) | ~np.isfinite(hi)))
    rules = {"1_ours_mean_both_specs": bool(0.93 <= ours[:8].mean() <= 0.97 and 0.93 <= ours[8:].mean() <= 0.97),
             "2_ours_min_cell_0.88": bool(ours.min() >= 0.88),
             **{f"3_{k}_not_valid": not valid(v) for k, v in riv.items()},
             "4_ours_failed_le_1pct": failed <= 0.01}
    out = {"lock": "paper/integration_phase5_lock_2026-12-20.md", "PASS": all(rules.values()), "rules": rules,
           "cells": P4.CELLS, "reps": R, "seed": P4.SEED, "failed_frac": failed,
           "ours_pba": {"cover_by_cell": np.round(ours, 3).tolist(), "mean_correct": float(ours[:8].mean()),
                        "mean_misspec": float(ours[8:].mean()), "width_median": float(np.nanmedian(hi - lo))},
           "rivals": {k: {"cover_by_cell": np.round(v, 3).tolist(), "mean_correct": float(v[:8].mean()),
                          "mean_misspec": float(v[8:].mean())} for k, v in riv.items()}}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("PASS", "rules")}, indent=1))
    print(json.dumps({"ours": out["ours_pba"], **out["rivals"]}))


if __name__ == "__main__":
    main()
