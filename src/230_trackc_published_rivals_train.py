"""Script 230: train the rebuilt published learning methods on practice worlds (SIMULATION, development only)."""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import pickle
import sys
import time
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC))
import trackc_rl_rivals as rl  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_226_for_230", SRC / "226_trackc_branch_policy_dev.py")
dev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dev)
OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED = 20262073


def main():
    import torch
    torch.set_num_threads(1)
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", choices=("gallagher", "partial", "history", "robust"), required=True)
    ap.add_argument("--updates", type=int, default=2000)
    ap.add_argument("--n", type=int, default=2048)
    ap.add_argument("--rho", type=float, default=0.1)
    ap.add_argument("--penalty", type=float, default=5.0)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--decay", action="store_true")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--resume-at", type=int, default=0)
    ap.add_argument("--final", action="store_true")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    worlds = dev.practice_worlds()
    if not a.final:
        worlds = dev.split(worlds)[0]
    t0 = time.time()
    bank = np.load(OUT / f"train_bank_{len(worlds)}.npy", mmap_mode="r")            # made by script 229 from the same worlds
    rng = np.random.default_rng([SEED, a.seed, 9])

    def batch(u):
        return np.asarray(bank[np.sort(rng.integers(0, len(bank), a.n))]), rng.choice([0.05, 0.10, 0.20], a.n)
    log = lambda s: print(f"{time.time() - t0:6.0f} s {s}", flush=True)
    ckpt, mpath, resume = OUT / f"ckpt_{a.tag}.pkl", OUT / f"model_{a.tag}.pkl", None
    if ckpt.exists():
        resume = pickle.loads(ckpt.read_bytes())
    elif a.resume_at:                                       # weights only: older runs saved no optimizer state
        resume = dict(update=a.resume_at, net=pickle.loads(mpath.read_bytes()).state)
    if resume:
        rng = np.random.default_rng([SEED, a.seed, 9, resume["update"]])
        log(f"continue at update {resume['update']}")

    def save(model, state):
        for path, obj in ((mpath, model), (ckpt, state)):
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(pickle.dumps(obj))
            tmp.replace(path)
    model = rl.train(a.kind, batch, a.updates, a.penalty, a.rho if a.kind == "robust" else 0.0, a.seed, log, a.lr, a.decay, save, resume)
    mpath.write_bytes(pickle.dumps(model))
    log("done")


if __name__ == "__main__":
    main()
