"""Reads output/rowfix_<mode>_2026-12-26.json and applies the locked rules (paper/rowfix_test_rules_2026-12-26.md). py -3.14 src/rowfix_judge.py practice|test"""
import json
import sys
from pathlib import Path

import numpy as np

F = Path(__file__).resolve().parent.parent / f"output/rowfix_{sys.argv[1]}_2026-12-26.json"
D = json.loads(F.read_text())
FIX = ("slip", "drops", "resort", "part", "hidden", "drift")
T = list(dict.fromkeys(r["table"] for r in D["runs"]))
M = list(D["runs"][0]["right_wrong"])
A = {(r["table"], r["kind"]): r["right_wrong"] for r in D["runs"]}
right = np.array([[[A[t, k][m][0] for k in FIX] for m in M] for t in T])
wrong = np.array([[[A[t, k][m][1] for k in FIX] for m in M] for t in T])
net, us = (right - wrong).mean(2), M.index("rowfix")
rng = np.random.default_rng(1)
pick = rng.integers(0, len(T), (10000, len(T)))
out = {"tables": len(T), "methods": {}}
for j, m in enumerate(M):
    d = net[:, us] - net[:, j]
    ci = np.quantile(d[pick].mean(1), [.025, .975])
    out["methods"][m] = dict(right=right[:, j].mean(), wrong=wrong[:, j].mean(), net=net[:, j].mean(), ours_higher_by=d.mean(), ci95=ci.tolist(), by_kind={k: [right[:, j, q].mean(), wrong[:, j, q].mean()] for q, k in enumerate(FIX)})
rival = [m for m in M if m not in ("rowfix", "rowfix, level only")]
best = max(rival, key=lambda m: out["methods"][m]["net"])
v = {"1_clearly_above_every_rival": all(out["methods"][m]["ci95"][0] > 0 for m in rival), "2_at_least_0.05_above_best_rival": out["methods"][best]["ours_higher_by"] >= .05,
     "3_wrong_names_at_most_1pct_on_average": out["methods"]["rowfix"]["wrong"] <= .01, "4_clean_tables_at_most_1pct_wrong_each": max(A[t, "none"]["rowfix"][1] for t in T) <= .01,
     "5_random_order_at_most_1pct_named_each": max(sum(A[t, "random"]["rowfix"]) for t in T) <= .01}
out |= dict(best_rival=best, rules=v, PASS=all(v.values()), secondary_partners_help=out["methods"]["rowfix, level only"]["ci95"][0] > 0,
            clean={t: A[t, "none"]["rowfix"] for t in T}, random={t: A[t, "random"]["rowfix"] for t in T}, per_table={t: dict(zip(M, net[i].round(4).tolist())) for i, t in enumerate(T)})
D["summary"] = out
F.write_text(json.dumps(D, indent=1, default=lambda q: q.item()))
for m, q in out["methods"].items():
    print(f"{m:<20} right {q['right']:.3f} wrong {q['wrong']:.3f} net {q['net']:.3f} | ours higher by {q['ours_higher_by']:.3f} ({q['ci95'][0]:.3f} to {q['ci95'][1]:.3f}) |", " ".join(f"{k} {a:.2f}/{b:.2f}" for k, (a, b) in q["by_kind"].items()))
print({k: out[k] for k in ("best_rival", "rules", "PASS", "secondary_partners_help", "clean", "random")})
for t, q in out["per_table"].items():
    print(t, q)
