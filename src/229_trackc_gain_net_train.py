"""Script 229: train our gain network on practice worlds (SIMULATION, development only).

--final uses all 61 practice worlds; without it the 12 held-out practice worlds stay unseen.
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
import trackc_gain_net as gn  # noqa: E402
import trackc_planner as pl  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_226_for_229", SRC / "226_trackc_branch_policy_dev.py")
dev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dev)
OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED = 20262072


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--iterations", type=int, default=6)
    ap.add_argument("--rows", type=int, default=1_500_000, help="simulated decisions per round")
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--epochs", type=int, default=6)
    ap.add_argument("--last-rows", type=int, default=0, help="rows of the last round")
    ap.add_argument("--last-hidden", type=int, default=0)
    ap.add_argument("--last-nets", type=int, default=1)
    ap.add_argument("--start", default="", help="pickle of an earlier GainNet")
    ap.add_argument("--penalty", type=float, default=None, help="fixed cost; default: cost is drawn from 0 to 10")
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--final", action="store_true")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    worlds = dev.practice_worlds()
    if not a.final:
        worlds = dev.split(worlds)[0]
    bank = OUT / f"train_bank_{len(worlds)}.npy"
    if not bank.exists():
        np.save(bank, pl.bank(dev.mixed_batch(worlds, 2_000_000, [SEED, 1])))
    log, t0 = (lambda s: print(f"{time.time() - t0:6.0f} s {s}", flush=True)), time.time()
    w = pickle.loads(Path(a.start).read_bytes()).weights if a.start else gn.random_weights()
    import torch
    torch.set_num_threads(7)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for it in range(a.iterations):
            last = it == a.iterations - 1
            rows = a.last_rows if last and a.last_rows else a.rows
            jobs = [(bank, 25_000, w, 1.0 if it == 0 and not a.start else 0.3, [SEED, 7, it, c, len(worlds)], a.penalty)
                    for c in range(int(np.ceil(rows / 25_000)))]
            parts = list(ex.map(gn.gen_job, jobs))
            X, D = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
            log(f"round {it}: {len(X)} decisions simulated")
            hid = a.last_hidden if last and a.last_hidden else a.hidden
            nets = [gn.fit(X, D, hid, a.epochs, 100 * it + s, log) for s in range(a.last_nets if last else 1)]
            w = nets[0]
            (OUT / f"model_{a.tag}{'' if last else f'_r{it}'}.pkl").write_bytes(pickle.dumps(gn.GainNet(nets)))
    log("done")


if __name__ == "__main__":
    main()
