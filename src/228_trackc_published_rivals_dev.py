"""Script 228: development comparison with published methods on the 12 held-out PRACTICE worlds (SIMULATION).

The 7 worlds of script 227 are never loaded. Policies are trained on the other 49 practice worlds.
  python src/228_trackc_published_rivals_dev.py --arms branch ppo rollout pomcp --n 200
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
import trackc_planner as pl  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_226_for_228", SRC / "226_trackc_branch_policy_dev.py")
dev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dev)
OUT = SRC.parent / "output" / "trackc_published_rivals_dev"
SEED_TRAIN, SEED_DEV = 20262070, 20262071
CHUNK = 25


def make(arm, spec, prior):
    kind = spec["kind"]
    if kind == "model":
        return bp.BranchPolicy(pickle.loads(Path(spec["path"]).read_bytes()))
    kw = {k: v for k, v in spec.items() if k not in ("kind", "base")}
    if kind == "rollout":
        kw["weights"] = pickle.loads(Path(spec["base"]).read_bytes()).weights
    return pl.Planner(prior, kind, **kw)


def job(args):
    """All arms on one chunk of one world; paired patients and scan noise."""
    w, c, arms, penalty = args
    dev.dev_speed()
    prior = np.load(OUT / "prior_bank.npy")
    scen = cal.draw_patients(w, CHUNK, [SEED_DEV, 2, w["world"], c])
    res, t = {}, {}
    for arm, spec in arms.items():
        t0 = time.time()
        res[arm] = dev.score(dev.run(scen, make(arm, spec, prior), [SEED_DEV, 4, w["world"], c]), "robust", penalty)
        t[arm] = time.time() - t0
    return w["world"], res, t


def summarise(rows, arms, ref):
    worlds = sorted({r[0] for r in rows})
    for a in arms:
        if a == ref:
            continue
        per = [np.concatenate([r[1][ref] - r[1][a] for r in rows if r[0] == w]) for w in worlds]
        d = np.concatenate(per)
        print(f"{ref} minus {a}: {d.mean():+.2f} d (se {d.std() / np.sqrt(len(d)):.2f}), worlds above 0 "
              f"{sum(x.mean() > 0 for x in per)}/{len(per)}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", type=json.loads, required=True, help="JSON {name: spec}")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--n", type=int, default=100, help="patients per world")
    ap.add_argument("--penalty", type=float, default=5.0)
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--tag", required=True)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    tr, held = dev.split(dev.practice_worlds())
    if not (OUT / "prior_bank.npy").exists():
        np.save(OUT / "prior_bank.npy", pl.bank(dev.mixed_batch(tr, 200_000, [SEED_TRAIN, 1])))
    t0 = time.time()
    jobs = [(w, c, a.arms, a.penalty) for c in range(int(np.ceil(a.n / CHUNK))) for w in held]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows = list(ex.map(job, jobs))
    print(f"{time.time() - t0:.0f} s;", {k: round(sum(r[2][k] for r in rows) / (len(rows) * CHUNK), 3) for k in a.arms}, "s per patient")
    print({k: round(float(np.concatenate([r[1][k] for r in rows]).mean()), 2) for k in a.arms})
    summarise(rows, a.arms, a.ref)
    (OUT / f"dev_{a.tag}.json").write_text(json.dumps({"label": "SIMULATION; development; practice worlds only", "args": vars(a),
        "worlds": [{"world": r[0], **{k: v.round(3).tolist() for k, v in r[1].items()}} for r in rows]}))


if __name__ == "__main__":
    main()
