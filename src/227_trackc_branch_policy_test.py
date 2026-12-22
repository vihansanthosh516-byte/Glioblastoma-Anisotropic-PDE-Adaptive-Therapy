"""Script 227: one-shot test of the frozen branch-trained scan policy on the 7 primary worlds (SIMULATION).

Rules: paper/trackc_branch_policy_test_plan_2026-12-22.md. Models are frozen before the run and checked by sha256.
  python src/227_trackc_branch_policy_test.py --smoke    2 PRACTICE worlds, small n, to check the code
  python src/227_trackc_branch_policy_test.py            the locked test (refuses to run twice)
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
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
import trackc_policies as pol  # noqa: E402
import trackc_regime as rg  # noqa: E402
import trackc_seed_registry as registry  # noqa: E402
import trackc_sim as tc  # noqa: E402

OUT = ROOT / "output" / "trackc_branch_policy_test_2026-12-22"
MODELS = {"branch": OUT / "model_branch.pkl", "ppo": OUT / "model_ppo.pkl"}
OLD = ROOT / "output" / "trackc_controller_calibrated_2026-12-20" / "results.json"
SEED, SMOKE_SEED = 20262085, 20262084
PENALTY = 5.0
N_WORLDS = 7


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, SRC / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def run(scen, policy, seed, budget=tc.BUDGET):
    s = dict(scen, scan_every=np.full(len(scen["r"]), bp.EVERY))
    o = tc.simulate_two_endpoints(s, policy, seed=list(seed), stop_endpoint="observed_two_scan", budget=budget,
                                  course_cutoff_days=bp.TAU)
    return np.array([o["ttp_baseline"], o["ttp_rano"], o["courses_through_cutoff"]], float)


def utility(o, penalty=PENALTY):
    return np.minimum(np.minimum(o[0], o[1]), bp.TAU) - penalty * o[2]


def rano(o):
    return np.minimum(o[1], bp.TAU)


def diff(a, b):
    d = a - b
    se = d.std(ddof=1) / np.sqrt(len(d))
    z, zb = stats.norm.ppf(0.975), stats.norm.ppf(1 - 0.025 / N_WORLDS)
    return {"mean": float(d.mean()), "se": float(se), "ci95": [float(d.mean() - z * se), float(d.mean() + z * se)],
            "bonferroni_lo": float(d.mean() - zb * se), "n": len(d)}


def rule_arms():
    """Every scan rule: the script 194 catalog and the raw on/off grid of script 211."""
    arms = dict(rg.policy_arms())
    bench = _load("trackc_policy_benchmark_227", "211_trackc_policy_benchmark.py")
    cat = bench.baseline_policy_catalog(bench.PolicyBenchmarkSettings())
    arms.update({n: (s["factory"], s["max_courses"]) for n, s in cat.items() if s["family"] == "raw_threshold_grid"})
    filters = {n: (s["factory"], s["max_courses"]) for n, s in cat.items() if s["family"] == "state_estimation"}
    return arms, filters


def old_patients(w, models):
    """The new policies on the 20 evaluation patients and noise of script 225 (paired with all its arms)."""
    s225 = _load("trackc_225_for_227", "225_trackc_controller_calibrated.py")
    scen = cal.draw_patients(w, 20, seed=[s225.SEED_SCEN["evaluation"], w["world"]])
    seed = [s225._int_seed(s225.SEED_POLICY, w["world"], 3)]
    old = next(r for r in json.loads(OLD.read_text())["worlds"] if r["world"] == w["world"])["per_patient"]
    check = run(scen, tc.Periodic(1), seed, 6)
    if not np.allclose(np.minimum(check[1], bp.TAU), old["standard_six_course"]["rmst_rano"]):
        raise RuntimeError("script 225 patients were not reproduced")
    res = {"old": {a: o["robust_utility"] for a, o in old.items() if not a.startswith("matched_fixed_mix")}}
    res.update({m: utility(run(scen, bp.BranchPolicy(models[m]), seed)).tolist() for m in models})
    return res


def test_world(args):
    w, base, n_sel, n_eval, n_filter, smoke = args
    old = None
    models = {m: pickle.loads(p.read_bytes()) for m, p in MODELS.items()}
    if not smoke:
        old = old_patients(w, models)                      # full 52-cycle engine, so the noise stream matches script 225
    tc.N_CYCLES, tc.HORIZON = 27, 27 * tc.CYCLE_DAYS       # nothing after day 730 is scored; full 0.25 d step
    wid = w["world"]
    sel, ev, evf = (cal.draw_patients(w, n, [base, wid, k]) for k, n in ((1, n_sel), (2, n_eval), (3, n_filter)))
    ks, ke, kf = ([base, wid, k] for k in (11, 12, 13))
    sched, names = rg.candidate_schedules()
    rules, filters = rule_arms()
    fx = [run(sel, pol.Schedule(m), ks) for m in sched]
    rl = {n: run(sel, f(), ks, b) for n, (f, b) in rules.items()}
    best = int(np.argmax([utility(o).mean() for o in fx]))
    best_r = int(np.argmax([rano(o).mean() for o in fx]))
    rule = max(rl, key=lambda n: utility(rl[n]).mean())
    outs = {m: run(ev, bp.BranchPolicy(models[m]), ke) for m in models}
    outs["fixed"] = run(ev, pol.Schedule(sched[best]), ke)
    outs["fixed_for_rano"] = run(ev, pol.Schedule(sched[best_r]), ke)
    outs["rule"] = run(ev, rules[rule][0](), ke, rules[rule][1])
    b = outs["branch"]
    rec = {"world": wid, "selected": {"fixed": names[best], "fixed_for_rano": names[best_r], "rule": rule},
           "arms": {a: {"utility": float(utility(o).mean()), "rano": float(rano(o).mean()),
                        "baseline": float(np.minimum(o[0], bp.TAU).mean()), "courses": float(o[2].mean())}
                    for a, o in outs.items()},
           "utility_diff": {a: diff(utility(b), utility(o)) for a, o in outs.items() if a != "branch"},
           "rano_diff": {a: diff(rano(b), rano(o)) for a, o in outs.items() if a != "branch"},
           "penalty_sensitivity_vs_fixed": {str(p): diff(utility(b, p), utility(outs["fixed"], p)) for p in (0, 2, 10)}}
    bf = utility(run(evf, bp.BranchPolicy(models["branch"]), kf))
    rec["filter_diff"] = {n: diff(bf, utility(run(evf, f(), kf, c))) for n, (f, c) in filters.items()}
    rec["script225_patients"] = old
    return rec


def verdicts(recs):
    def count(key, arm, field):
        rows = [r[key][arm] for r in recs]
        lo = [x["bonferroni_lo"] if field == "bonf" else x["ci95"][0] for x in rows]
        return {"median": float(np.median([x["mean"] for x in rows])), "n_above_0": int(sum(v > 0 for v in lo)),
                "n_worlds": len(rows)}
    n = len(recs)
    out = {"P1_vs_best_fixed": count("utility_diff", "fixed", "bonf"), "P2_vs_best_rule": count("utility_diff", "rule", "bonf"),
           "S1_script225_score_vs_same_fixed": count("rano_diff", "fixed", "ci"),
           "S2_vs_ppo": count("utility_diff", "ppo", "ci"),
           "S3_rano_vs_fixed_chosen_for_rano": count("rano_diff", "fixed_for_rano", "ci")}
    for k in ("P1_vs_best_fixed", "P2_vs_best_rule"):
        out[k]["pass"] = out[k]["n_above_0"] == n
    for k in ("S1_script225_score_vs_same_fixed", "S2_vs_ppo"):
        out[k]["pass"] = out[k]["n_above_0"] >= 5 and out[k]["median"] > 0
    for f in recs[0]["filter_diff"]:
        out["S4_vs_" + f] = count("filter_diff", f, "ci")
    if recs[0]["script225_patients"]:
        q = [r["script225_patients"] for r in recs]
        new = np.concatenate([x["branch"] for x in q])
        out["S5_script225_patients_pooled"] = {a: diff(new, np.concatenate([x["old"][a] for x in q]))
                                               for a in q[0]["old"] if all(a in x["old"] for x in q)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    dev = _load("trackc_226_for_227", "226_trackc_branch_policy_dev.py")
    lock = json.loads((OUT / "lock.json").read_text())
    for m, p in MODELS.items():
        if hashlib.sha256(p.read_bytes()).hexdigest() != lock[m]:
            raise SystemExit(f"model {m} does not match the lock")
    path = OUT / ("smoke.json" if a.smoke else "results.json")
    if a.smoke:
        jobs = [(w, SMOKE_SEED, 60, 200, 30, True) for w in dev.practice_worlds()[:2]]
    else:
        if path.exists():
            raise SystemExit("the locked test was already run")
        problems = registry.check_free(scenario=(SEED, SEED), purpose="stage2_dev")
        if problems:
            raise SystemExit("\n".join(problems))
        import csv
        with dev.WORLDS.open(newline="") as fh:
            rows = [{k: (int(v) if k == "world" else float(v)) for k, v in r.items()} for r in csv.DictReader(fh)]
        jobs = [(w, SEED, 1000, 4000, 400, False) for w in rows if w["world"] in dev.PRIMARY]
        assert len(jobs) == N_WORLDS
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        recs = list(ex.map(test_world, jobs))
    v = verdicts(recs)
    path.write_text(json.dumps({"label": "SIMULATION; development seed block, fresh patients", "smoke": a.smoke,
                                "lock": lock, "runtime_s": time.time() - t0, "verdicts": v, "worlds": recs}, indent=1))
    for k, x in v.items():
        if k != "S5_script225_patients_pooled":
            print(k, x)
    print("wrote", path, round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
