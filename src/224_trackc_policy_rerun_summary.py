#!/usr/bin/env python3
"""Script 224: summary of the Track C policy rerun (paper/trackc_policy_rerun_plan_2026-12-20.md).
Reads script 194 outputs (new: mixture_drift_q; old: mixture). Writes output/trackc_policy_rerun_summary_2026-12-20.json.
SIMULATION ONLY. Descriptive; nothing is tuned."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
NEW = ROOT / "output" / "trackc_stage2_E_regime_map_mixture_drift_q" / "arms_by_world.csv"
OLD = ROOT / "output" / "trackc_stage2_E_regime_map_mixture" / "arms_by_world.csv"
PRIMARY = {119, 217, 306, 307, 366, 448, 471}
OUT = ROOT / "output" / "trackc_policy_rerun_summary_2026-12-20.json"


def load(path, worlds=None):
    d = defaultdict(dict)  # (endpoint, arm, tau) -> world -> row
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            w = int(r["world"])
            if worlds is None or w in worlds:
                d[(r["endpoint"], r["arm"], int(r["tau"]))][w] = r
    return d


def summarise(d, ref_arm="soc6"):
    out = {}
    for (ep, arm, tau), rows in sorted(d.items()):
        if arm == ref_arm:
            continue
        g = np.array([float(r["diff_vs_ref"]) for r in rows.values()])
        lo = np.array([float(r["ci_lo"]) for r in rows.values()])
        c = np.array([float(r["courses_diff_vs_ref"]) for r in rows.values()])
        reg = np.array([float(r["regret_cvar10"]) for r in rows.values()])
        out[f"{ep}|{arm}|{tau}"] = {"n_worlds": len(g), "gain_median": float(np.median(g)), "gain_min": float(g.min()),
                                    "gain_max": float(g.max()), "n_gain_ci_above_0": int((lo > 0).sum()),
                                    "courses_diff_median": float(np.median(c)), "regret_cvar10_median": float(np.median(reg))}
    return out


def headroom(d, ep="3b_rano", tau=730):
    inf, bf = d.get((ep, "informed_family_max", tau), {}), d.get((ep, "best_fixed", tau), {})
    h = [float(inf[w]["rmst"]) - float(bf[w]["rmst"]) for w in inf if w in bf]
    return {"n": len(h), "median": float(np.median(h)) if h else None, "min": float(min(h)) if h else None,
            "max": float(max(h)) if h else None}


def main():
    new_p, new_all, old = summarise(load(NEW, PRIMARY)), summarise(load(NEW)), summarise(load(OLD))
    simple = [k for k in new_p if k.startswith("3b_rano|") and k.endswith("|730")
              and not any(s in k for s in ("informed", "best_fixed"))]
    q1 = {k.split("|")[1]: new_p[k]["n_gain_ci_above_0"] for k in simple}
    flips = {}
    for k, v in new_p.items():
        if k in old and np.sign(v["gain_median"]) != np.sign(old[k]["gain_median"]) and abs(old[k]["gain_median"]) > 2:
            flips[k] = {"old_median": old[k]["gain_median"], "new_median": v["gain_median"]}
    res = {"label": "SIMULATION; dev seeds; descriptive", "plan": "paper/trackc_policy_rerun_plan_2026-12-20.md",
           "primary_worlds": sorted(PRIMARY),
           "Q1_simple_rules_n_primary_worlds_with_ci_above_0_3b_730": q1,
           "Q2_headroom_informed_minus_best_fixed_3b_730": {"new_primary": headroom(load(NEW, PRIMARY)),
                                                            "new_all": headroom(load(NEW)), "old_mixture": headroom(load(OLD))},
           "Q3_sign_flips_vs_old_mixture_abs_old_gt_2d": flips,
           "primary": new_p, "all_controlled": new_all, "old_mixture": old}
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("Q1_simple_rules_n_primary_worlds_with_ci_above_0_3b_730",
                                           "Q2_headroom_informed_minus_best_fixed_3b_730")}, indent=1))
    print("flips:", json.dumps(flips, indent=1))
    for k in sorted(new_p, key=lambda k: -new_p[k]["gain_median"]):
        if k.startswith("3b_rano|") and k.endswith("|730"):
            v, o = new_p[k], old.get(k, {})
            print(f"{k:40s} new med {v['gain_median']:7.1f} [{v['gain_min']:6.1f},{v['gain_max']:6.1f}] "
                  f"ci>0 {v['n_gain_ci_above_0']}/7 courses {v['courses_diff_median']:5.2f} | old med {o.get('gain_median', float('nan')):7.1f}")


if __name__ == "__main__":
    main()
