"""Script 226: train and check the branch-trained scan policy on practice worlds (SIMULATION, development only).

Worlds: the 61 controlled mixture_drift_q worlds that are NOT among the 7 primary worlds. The 7 primary worlds are
never loaded here. 49 worlds train, 12 are held out for the development check.
Comparators are chosen inside each held-out world on separate patients for the same score (an advantage for them):
the best of 56 fixed schedules, and the best scan rule of the script 194 catalog.

  python src/226_trackc_branch_policy_dev.py --objective robust --penalty 5 --tag robust5 [--final]
--final trains on all 61 worlds and skips the check.
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
sys.path.insert(0, str(SRC))
import trackc_branch_policy as bp  # noqa: E402
import trackc_calibration as cal  # noqa: E402
import trackc_ppo_baseline as ppo  # noqa: E402
import trackc_policies as pol  # noqa: E402
import trackc_regime as rg  # noqa: E402
import trackc_sim as tc  # noqa: E402

PRIMARY = (119, 217, 306, 307, 366, 448, 471)
WORLDS = ROOT / "output" / "trackc_stage2_D_negative_controls_mixture_drift_q" / "controlled_worlds.csv"
OUT = ROOT / "output" / "trackc_branch_policy_dev"
SEED_TRAIN, SEED_DEV = 20262083, 20262084     # free stage2_dev seeds (registry entry for script 226)


def practice_worlds():
    with WORLDS.open(newline="") as fh:
        rows = [{k: (int(v) if k == "world" else float(v)) for k, v in r.items()} for r in csv.DictReader(fh)]
    return [w for w in rows if w["world"] not in PRIMARY]


def split(worlds):
    order = np.random.default_rng([SEED_TRAIN, 999]).permutation(len(worlds))
    return [worlds[i] for i in order[12:]], [worlds[i] for i in order[:12]]


def mixed_batch(worlds, n, seed):
    per = int(np.ceil(n / len(worlds)))
    return cal.concat([cal.draw_patients(w, per, [*seed, w["world"]]) for w in worlds])


def train(worlds, ex, objective, penalty, chunks, chunk_n, iterations, log):
    prev = None
    for it in range(iterations):
        models = [None] * bp.N_EPOCHS
        for k in range(bp.N_EPOCHS - 1, -1, -1):
            t = time.time()
            jobs = [(mixed_batch(worlds, chunk_n, [SEED_TRAIN, it, k, c]), [SEED_TRAIN, 50 + it, k, c], k, models,
                     prev, objective, penalty) for c in range(chunks)]
            parts = list(ex.map(bp.branch_job, jobs))
            X, G = np.concatenate([a for a, _ in parts]), np.concatenate([b for _, b in parts])
            models[k] = bp.fit_stage(X, G)
            log(f"iter {it} epoch {k}: n {len(X)}, mean gain of 1/2/3 courses {np.round((G - G[:, :1]).mean(0)[1:], 1)}, "
                f"{time.time() - t:.0f} s")
        prev = models
    return models


def score(out, objective, penalty):
    t = np.minimum(out["ttp_rano"], bp.TAU)
    if objective == "robust":
        t = np.minimum(t, out["ttp_baseline"])
    return t - penalty * out["courses_through_cutoff"]


def run(scen, policy, seed, budget=tc.BUDGET):
    s = dict(scen, scan_every=np.full(len(scen["r"]), bp.EVERY))
    return tc.simulate_two_endpoints(s, policy, seed=list(seed), stop_endpoint="observed_two_scan", budget=budget,
                                     course_cutoff_days=bp.TAU)


def outcome_table(scen, seed, arms):
    """ttp_baseline, ttp_rano, courses for each arm: float32 array (n_arms, 3, n)."""
    outs = [run(scen, f(), seed, b) for f, b in arms]
    return np.array([[o["ttp_baseline"], o["ttp_rano"], o["courses_through_cutoff"]] for o in outs], np.float32)


def table_score(tab, objective, penalty):
    t = np.minimum(tab[..., 1, :], bp.TAU)
    if objective == "robust":
        t = np.minimum(t, tab[..., 0, :])
    return t - penalty * tab[..., 2, :]


def dev_speed():
    """Development only: stop at cycle 27 (day 756 > 730) and use a 0.5 d step. Locked tests use the full engine."""
    tc.N_CYCLES, tc.HORIZON, tc.DT = 27, 27 * tc.CYCLE_DAYS, 0.5


def comparator_job(args):
    """Outcomes of all fixed schedules and scan rules on the selection and evaluation patients of one world (cached)."""
    w, n_sel, n_eval = args
    path = OUT / f"comparators_w{w['world']}_{n_sel}_{n_eval}.npz"
    if path.exists():
        return
    dev_speed()
    sched, names = rg.candidate_schedules()
    rules = rg.policy_arms()
    fixed = [((lambda m=m: pol.Schedule(m)), tc.BUDGET) for m in sched]
    res = {"names": names, "rules": list(rules)}
    for part, n, k in (("sel", n_sel, 1), ("ev", n_eval, 2)):
        scen, seed = cal.draw_patients(w, n, [SEED_DEV, k, w["world"]]), [SEED_DEV, k + 2, w["world"]]
        res["fixed_" + part] = outcome_table(scen, seed, fixed)
        res["rule_" + part] = outcome_table(scen, seed, list(rules.values()))
    np.savez_compressed(path, **res)


def check_world(args):
    w, models, n_sel, n_eval, objective, penalty = args
    dev_speed()
    z = np.load(OUT / f"comparators_w{w['world']}_{n_sel}_{n_eval}.npz")
    ev = cal.draw_patients(w, n_eval, [SEED_DEV, 2, w["world"]])
    tabs = {"branch": outcome_table(ev, [SEED_DEV, 4, w["world"]], [(lambda: bp.BranchPolicy(models), tc.BUDGET)])[0]}
    rec = {"world": w["world"]}
    for kind, label, names in (("fixed", "best_fixed", "names"), ("rule", "best_rule", "rules")):
        i = int(table_score(z[kind + "_sel"], objective, penalty).mean(1).argmax())
        rec[kind], tabs[label] = str(z[names][i]), z[kind + "_ev"][i]
    v = {a: table_score(t, objective, penalty) for a, t in tabs.items()}
    for a, t in tabs.items():
        rec[a] = {"score": float(v[a].mean()), "rano": float(np.minimum(t[1], bp.TAU).mean()),
                  "baseline": float(np.minimum(t[0], bp.TAU).mean()), "courses": float(t[2].mean())}
    for a in ("best_fixed", "best_rule"):
        d = v["branch"] - v[a]
        rec["vs_" + a] = {"diff": float(d.mean()), "se": float(d.std(ddof=1) / np.sqrt(len(d)))}
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--objective", choices=("robust", "rano"), default="robust")
    ap.add_argument("--penalty", type=float, default=5.0)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--chunks", type=int, default=14)
    ap.add_argument("--chunk-n", type=int, default=5000)
    ap.add_argument("--iterations", type=int, default=2)
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--n-sel", type=int, default=400)
    ap.add_argument("--n-eval", type=int, default=1000)
    ap.add_argument("--final", action="store_true")
    ap.add_argument("--ppo-updates", type=int, default=0, help="train the PPO rival instead")
    ap.add_argument("--comparators", action="store_true", help="only cache the comparator outcomes")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    worlds = practice_worlds()
    if len(worlds) != 61:
        raise SystemExit(f"expected 61 practice worlds, got {len(worlds)}")
    tr, dev = (worlds, []) if a.final else split(worlds)
    log = lambda s: print(s, flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        if a.comparators:
            list(ex.map(comparator_job, [(w, a.n_sel, a.n_eval) for w in dev]))
            return log(f"comparators cached, {time.time() - t0:.0f} s")
        if a.ppo_updates:
            models = ppo.train(lambda u: [mixed_batch(tr, a.chunk_n, [SEED_TRAIN, 500 + u, c]) for c in range(a.workers)],
                               ex, a.objective, a.penalty, a.ppo_updates, log, seed=SEED_TRAIN)
        else:
            models = train(tr, ex, a.objective, a.penalty, a.chunks, a.chunk_n, a.iterations, log)
        (OUT / f"model_{a.tag}.pkl").write_bytes(pickle.dumps(models))
        recs = list(ex.map(check_world, [(w, models, a.n_sel, a.n_eval, a.objective, a.penalty) for w in dev]))
    for r in recs:
        log(f"world {r['world']}: vs fixed {r['vs_best_fixed']['diff']:+.1f} (se {r['vs_best_fixed']['se']:.1f}) [{r['fixed']}], "
            f"vs rule {r['vs_best_rule']['diff']:+.1f} (se {r['vs_best_rule']['se']:.1f}) [{r['rule']}]; "
            f"rano {r['branch']['rano']:.0f}/{r['best_fixed']['rano']:.0f}/{r['best_rule']['rano']:.0f}, courses "
            f"{r['branch']['courses']:.1f}/{r['best_fixed']['courses']:.1f}/{r['best_rule']['courses']:.1f}")
    if recs:
        for b in ("vs_best_fixed", "vs_best_rule"):
            log(f"{b}: median {np.median([r[b]['diff'] for r in recs]):+.1f}, worlds > 0: {sum(r[b]['diff'] > 0 for r in recs)}/{len(recs)}")
    (OUT / f"dev_{a.tag}.json").write_text(json.dumps({"label": "SIMULATION; development; practice worlds only",
                                                       "args": vars(a), "runtime_s": time.time() - t0, "worlds": recs}, indent=1))


if __name__ == "__main__":
    main()
