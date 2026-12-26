"""Script 235: one-step improvement over a rival policy (rollout policy improvement), PRACTICE worlds only (SIMULATION).

At every scan k, each action is tried on the same simulated training patients; at all LATER scans the rival policy
(default: the 'history' GRU-PPO of script 230) decides. Boosted trees learn the paired gain of each action from what a
clinician can see. Stages do not depend on each other, so all are trained at once. Classic result (Bertsekas): acting
greedily on these gains is, in expectation on the training distribution, at least as good as the rival itself.
  python src/235_trackc_improve_over_rival.py train --tag ih1 --chunks 40 --chunk-n 5000
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC))
import trackc_branch_policy as bp  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_226_for_235", SRC / "226_trackc_branch_policy_dev.py")
dev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dev)
OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED = 20261976


def job(args):
    k, c, chunk_n, rival, penalty = args
    import torch
    torch.set_num_threads(1)
    dev.dev_speed()
    tr = dev.split(dev.practice_worlds())[0]
    base = pickle.loads((OUT / f"model_{rival}.pkl").read_bytes())
    scen = dev.mixed_batch(tr, chunk_n, [SEED, 1, k, c])
    return k, *bp.branch_job((scen, [SEED, 2, k, c], k, base, base, "robust", penalty))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--rival", default="history_t")
    ap.add_argument("--chunks", type=int, default=40)
    ap.add_argument("--chunk-n", type=int, default=5000)
    ap.add_argument("--penalty", type=float, default=5.0)
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    t0 = time.time()
    jobs = [(k, c, a.chunk_n, a.rival, a.penalty) for c in range(a.chunks) for k in range(bp.N_EPOCHS)]
    data = {k: ([], []) for k in range(bp.N_EPOCHS)}
    with ProcessPoolExecutor(a.workers) as ex:
        for i, (k, X, G) in enumerate(ex.map(job, jobs)):
            data[k][0].append(X)
            data[k][1].append(G)
            if (i + 1) % 50 == 0:
                print(f"{time.time() - t0:.0f} s: {i + 1}/{len(jobs)} chunks", flush=True)
    models = []
    for k in range(bp.N_EPOCHS):
        X, G = np.concatenate(data[k][0]), np.concatenate(data[k][1])
        models.append(bp.fit_stage(X, G) if len(X) else None)
        print(f"stage {k}: n {len(X)}, mean gain 1/2/3 {np.round((G - G[:, :1]).mean(0)[1:], 2)}", flush=True)
    (OUT / f"model_{a.tag}.pkl").write_bytes(pickle.dumps(models))
    print(f"{time.time() - t0:.0f} s done", flush=True)


if __name__ == "__main__":
    main()
