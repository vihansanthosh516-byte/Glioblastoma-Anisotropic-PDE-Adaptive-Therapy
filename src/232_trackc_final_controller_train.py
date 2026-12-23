"""Script 232: last training rounds of our controller on practice worlds (SIMULATION, development only).

Round 1: simulate decisions with the current network, fit a better network. Round 2: simulate about twice as many decisions with
that network, fit boosted trees (one set per scan). The trees are the controller; no online search is used.
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "4")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import argparse
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC))
import trackc_gain_net as gn  # noqa: E402

OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED = 20262072


def simulate(ex, weights, chunks, key, penalty, tag):
    """Blocks of 50 chunks are saved, so an interrupted run continues."""
    parts = []
    for b in range(0, chunks, 50):
        path = OUT / "sim_cache" / f"{tag}_{key}_{b}.npz"
        if not path.exists():
            path.parent.mkdir(exist_ok=True)
            X, D = _block(ex, weights, range(b, min(b + 50, chunks)), key, penalty)
            tmp = path.with_name("tmp_" + path.name)
            np.savez(tmp, X=X, D=D)
            tmp.replace(path)
        z = np.load(path)
        parts.append((z["X"], z["D"]))
    return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])


def _block(ex, weights, chunks, key, penalty):
    jobs = [(OUT / "train_bank_49.npy", 25_000, weights, 0.3, [SEED, key, c], penalty) for c in chunks]
    parts = list(ex.map(gn.gen_job, jobs))
    return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="capN_5")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--chunks", type=int, nargs=2, default=(400, 900))
    ap.add_argument("--penalty", type=float, default=5.0)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    t0 = time.time()
    log = lambda s: print(f"{time.time() - t0:.0f} s {s}", flush=True)
    import torch
    torch.set_num_threads(4)
    base = OUT / f"model_{a.tag}_base.pkl"
    with ProcessPoolExecutor(a.workers) as ex:
        if not base.exists():
            w = pickle.loads((OUT / f"model_{a.base}.pkl").read_bytes()).weights
            X, D = simulate(ex, w, a.chunks[0], 31, a.penalty, a.tag)
            log(f"round 1: {len(X)} decisions")
            base.write_bytes(pickle.dumps(gn.GainNet([gn.fit(X, D, 192, 6, 3, log)], a.penalty)))
        X, D = simulate(ex, pickle.loads(base.read_bytes()).weights, a.chunks[1], 32, a.penalty, a.tag)
        log(f"round 2: {len(X)} decisions")
    trees = gn.GainTrees(gn.fit_trees(X, D, max_iter=700, max_leaf_nodes=47), a.penalty)
    (OUT / f"model_{a.tag}.pkl").write_bytes(pickle.dumps(trees))
    log("done")


if __name__ == "__main__":
    main()
