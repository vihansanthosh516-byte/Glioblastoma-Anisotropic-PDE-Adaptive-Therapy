"""Script 233: development of two published temozolomide methods (Houy 2018, Zade 2020) on PRACTICE worlds (SIMULATION).

Training uses the 49 training practice worlds; scores use the 12 held-out practice worlds. No test world is loaded.
  python src/233_trackc_tmz_rivals_dev.py train --tag z1 --episodes 4000000 --nb 12 --width 0.25 --alpha 0.1
  python src/233_trackc_tmz_rivals_dev.py eval --houy '{"hu": ["utility", 27]}' --zade z1 --n 1000
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC))
import trackc_branch_policy as bp  # noqa: E402
import trackc_calibration as cal  # noqa: E402
import trackc_tmz_rivals as tr  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_227_for_233", SRC / "227_trackc_branch_policy_test.py")
t227 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t227)
_spec = importlib.util.spec_from_file_location("trackc_226_for_233", SRC / "226_trackc_branch_policy_dev.py")
dev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dev)
OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED_TRAIN, SEED_DEV = 20261986, 20261991          # registered by this script; the other dev seeds stay untouched
REF = OUT / "model_T5v3.pkl"


def world_job(args):
    w, n_sel, n_eval, houy, zade = args
    import trackc_sim as tc
    tc.N_CYCLES, tc.HORIZON = 27, 27 * tc.CYCLE_DAYS
    wid = w["world"]
    sel, ev = (cal.draw_patients(w, n, [SEED_DEV, wid, k]) for k, n in ((1, n_sel), (2, n_eval)))
    key = [SEED_DEV, wid, 12]
    ref = t227.utility(t227.run(ev, bp.BranchPolicy(pickle.loads(REF.read_bytes())), key))
    out, t = {}, {}
    for name, (obj, nmc) in houy.items():
        t0 = time.time()
        mask = tr.houy_schedule(sel, [SEED_DEV, wid, 21], 5.0, nmc, obj)
        t[name] = time.time() - t0
        out[name] = (ref - t227.utility(t227.run(ev, tr_schedule(mask), key))).mean(), int(mask.sum())
    for name in zade:
        q = pickle.loads((OUT / f"model_zade_{name}.pkl").read_bytes())
        out[name] = (ref - t227.utility(t227.run(ev, bp.BranchPolicy(q), key))).mean(), 0
    return wid, out, t


def tr_schedule(mask):
    import trackc_policies as pol
    return pol.Schedule(mask)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("train", "eval"))
    ap.add_argument("--tag")
    ap.add_argument("--episodes", type=int, default=4_000_000)
    ap.add_argument("--nb", type=int, default=12)
    ap.add_argument("--width", type=float, default=0.25)
    ap.add_argument("--lo", type=float, default=-2.0)
    ap.add_argument("--alpha", type=float, default=0.1)
    ap.add_argument("--houy", type=json.loads, default={})
    ap.add_argument("--zade", nargs="*", default=[])
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    t0 = time.time()
    if a.mode == "train":
        bank = np.load(OUT / "train_bank_49.npy", mmap_mode="r")
        q = tr.q_learn(bank, np.random.default_rng([SEED_TRAIN, a.nb, int(a.width * 1000), int(a.alpha * 1000)]), a.episodes,
                       alpha=a.alpha, lo=a.lo, width=a.width, nb=a.nb,
                       log=lambda s: print(f"{time.time() - t0:.0f} s {s}", flush=True))
        (OUT / f"model_zade_{a.tag}.pkl").write_bytes(pickle.dumps(q))
        return
    held = dev.split(dev.practice_worlds())[1]
    jobs = [(w, 600, a.n, a.houy, a.zade) for w in held]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows = list(ex.map(world_job, jobs))
    print(f"{time.time() - t0:.0f} s")
    for name in list(a.houy) + a.zade:
        d = np.array([r[1][name][0] for r in rows])
        print(f"ours minus {name}: {d.mean():+.2f} d (se {d.std(ddof=1) / np.sqrt(len(d)):.2f}), worlds above 0 {(d > 0).sum()}/12,"
              f" courses {[r[1][name][1] for r in rows]}", flush=True)
    (OUT / f"dev233_{int(time.time())}.json").write_text(json.dumps({"label": "SIMULATION; development; practice worlds", "args": vars(a),
                                                                       "rows": [[r[0], r[1]] for r in rows]}))


if __name__ == "__main__":
    main()
