"""Script 236: one-shot LARGER locked test (two fresh world sets, ~140 worlds) of the same frozen controller and 10 rivals as script 234 (SIMULATION).

Why: script 234 failed only against history (+0.37 d, bound -0.02) with 70 worlds; world-to-world spread limits power.
This is the third locked test of this controller (231 PASS, 234 FAIL); all three must be reported.

Adds Houy and Le Grand 2018 (Algorithm H) and Ebrahimi Zade et al. 2020 (tabular Q-learning) to the 8 rivals of script 231.

Rules: paper/trackc_large_rivals_test_plan_2026-12-26.md. Models and planner settings are frozen in lock.json (sha256).
  python src/236_trackc_large_rivals_test.py --smoke    2 PRACTICE worlds, small n, to check the code
  python src/236_trackc_large_rivals_test.py            the locked test (refuses to run twice)
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import hashlib
import importlib.util
import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import stats

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
sys.path.insert(0, str(SRC))
import trackc_branch_policy as bp  # noqa: E402
import trackc_calibration as cal  # noqa: E402
import trackc_planner as pl  # noqa: E402
import trackc_policies as pol  # noqa: E402
import trackc_regime as rg  # noqa: E402
import trackc_seed_registry as registry  # noqa: E402
import trackc_sim as tc  # noqa: E402
import trackc_tmz_rivals as tr  # noqa: E402

_spec = importlib.util.spec_from_file_location("trackc_227_for_236", SRC / "227_trackc_branch_policy_test.py")
t227 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t227)
OUT = ROOT / "output" / "trackc_large_rivals_test_2026-12-26"
WORLDS = [ROOT / "output" / f"trackc_stage2_D_negative_controls_mixture_drift_q_{s}" / "controlled_worlds.csv" for s in ("new3", "new4")]
SEED, SMOKE_SEED = 20261974, 20262071
REF = "ours"
PENALTIES = (0, 2, 5, 10)


def lock():
    return json.loads((OUT / "lock.json").read_text())


def test_world(args):
    """Each finished world is saved, so an interrupted run continues with the same patients and models. Scores are not printed."""
    path = OUT / ("parts_smoke" if args[1] == SMOKE_SEED else "parts") / f"world_{args[0]['world']}.json"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(_test_world(args)))
        tmp.replace(path)
    return json.loads(path.read_text())


def _test_world(args):
    w, base, n_sel, n_eval, n_plan = args
    tc.N_CYCLES, tc.HORIZON = 27, 27 * tc.CYCLE_DAYS       # nothing after day 730 is scored; full 0.25 d step
    L, wid = lock(), w["world"]
    sel, ev = (cal.draw_patients(w, n, [base, wid, k]) for k, n in ((1, n_sel), (2, n_eval)))
    ks, ke = [base, wid, 11], [base, wid, 12]
    sched, names = rg.candidate_schedules()
    rules, _ = t227.rule_arms()
    u = lambda o: t227.utility(o).mean()
    fx = [u(t227.run(sel, pol.Schedule(m), ks)) for m in sched]
    rl = {n: u(t227.run(sel, f(), ks, b)) for n, (f, b) in rules.items()}
    best, rule = int(np.argmax(fx)), max(rl, key=rl.get)
    outs = {m: t227.run(ev, bp.BranchPolicy(pickle.loads((OUT / f"model_{m}.pkl").read_bytes())), ke) for m in L["models"]}
    outs["zade"] = t227.run(ev, bp.BranchPolicy(pickle.loads((OUT / "model_zade.pkl").read_bytes())), ke)
    outs["houy"] = t227.run(ev, pol.Schedule(tr.houy_schedule(sel, [base, wid, 21], 5.0, L["houy"]["nmc"], L["houy"]["objective"])), ke)
    outs["best_fixed"] = t227.run(ev, pol.Schedule(sched[best]), ke)
    outs["best_rule"] = t227.run(ev, rules[rule][0](), ke, rules[rule][1])
    # the planner is slow: its own smaller set of patients, paired with our controller
    evp, kp = cal.draw_patients(w, n_plan, [base, wid, 3]), [base, wid, 13]
    prior = np.load(OUT / "prior_bank.npy")
    pair = {"pomcp": t227.run(evp, pl.Planner(prior, "pomcp", **L["pomcp"]), kp),
            REF: t227.run(evp, bp.BranchPolicy(pickle.loads((OUT / f"model_{REF}.pkl").read_bytes())), kp)}
    diff = {str(p): {a: float((t227.utility(outs[REF], p) - t227.utility(o, p)).mean()) for a, o in outs.items() if a != REF}
            | {"pomcp": float((t227.utility(pair[REF], p) - t227.utility(pair["pomcp"], p)).mean())} for p in PENALTIES}
    return {"world": wid, "selected": {"fixed": names[best], "rule": rule}, "diff": diff,
            "arms": {a: {"utility": float(u(o)), "rano": float(t227.rano(o).mean()), "courses": float(o[2].mean())}
                     for a, o in outs.items()} | {"pomcp": {"utility": float(u(pair["pomcp"])), "utility_ours_same_patients": float(u(pair[REF]))}}}


def verdicts(recs):
    rivals = list(recs[0]["diff"]["5"])
    out = {}
    for a in rivals:
        d = np.array([r["diff"]["5"][a] for r in recs])
        se, df = d.std(ddof=1) / np.sqrt(len(d)), len(d) - 1
        q = stats.t.ppf([0.975, 1 - 0.025 / len(rivals)], df)
        out[a] = {"mean": float(d.mean()), "ci95": [float(d.mean() - q[0] * se), float(d.mean() + q[0] * se)],
                  "bonferroni_lo": float(d.mean() - q[1] * se), "worlds_above_0": int((d > 0).sum()), "n_worlds": len(d),
                  "pass": bool(d.mean() - q[1] * se > 0),
                  "mean_other_costs": {p: float(np.mean([r["diff"][p][a] for r in recs])) for p in ("0", "2", "10")}}
    return {"rivals": out, "PRIMARY_pass_all": all(v["pass"] for v in out.values())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    for f, h in lock()["sha256"].items():
        if hashlib.sha256((OUT / f).read_bytes()).hexdigest() != h:
            raise SystemExit(f"{f} does not match the lock")
    path = OUT / ("smoke.json" if a.smoke else "results.json")
    if a.smoke:
        spec = importlib.util.spec_from_file_location("trackc_226_for_236", SRC / "226_trackc_branch_policy_dev.py")
        dev = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(dev)
        jobs = [(w, SMOKE_SEED, 60, 100, 10) for w in dev.practice_worlds()[:2]]
    else:
        if path.exists():
            raise SystemExit("the locked test was already run")
        problems = registry.check_free(scenario=(SEED, SEED), purpose="stage2_dev")
        if problems:
            raise SystemExit("\n".join(problems))
        rows = []
        for off, wp in zip((0, 1000), WORLDS):      # both sets number worlds 0-499; set new4 gets +1000 (ids for seeds and files)
            with wp.open(newline="") as fh:
                rows += [{k: (int(v) + off if k == "world" else float(v)) for k, v in r.items()} for r in csv.DictReader(fh)]
        if len({r["world"] for r in rows}) != len(rows):
            raise SystemExit("world ids repeat across the two sets")
        jobs = [(w, SEED, 600, 1500, 150) for w in rows]
    t0, recs = time.time(), []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(test_world, jobs)):
            recs.append(r)
            print(f"{time.time() - t0:.0f} s: {i + 1}/{len(jobs)} worlds done", flush=True)    # no scores before the end
    v = verdicts(recs)
    path.write_text(json.dumps({"label": "SIMULATION; development seed block; new worlds (third and fourth fresh sets) of the assumed family", "smoke": a.smoke,
                                "n_worlds": len(recs), "lock": lock(), "runtime_s": time.time() - t0, "verdicts": v, "worlds": recs}, indent=1))
    for k, x in v["rivals"].items():
        print(k, x)
    print("PRIMARY", v["PRIMARY_pass_all"], "wrote", path)


if __name__ == "__main__":
    main()
