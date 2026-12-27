"""Applies the locked rules of the second test (paper/rowfix_test2_rules_2026-12-26.md) to output/rowfix2_<mode>_2026-12-26.json. py -3.14 src/rowfix_judge2.py practice|test"""
import json
import sys
from pathlib import Path

import numpy as np

F = Path(__file__).resolve().parent.parent / f"output/rowfix2_{sys.argv[1]}_2026-12-26.json"
D = json.loads(F.read_text())
SYM, OLD = ("symbol", "symbol lost"), ("slip", "drops", "resort", "part", "hidden", "drift")
OURS = ("rowfix", "rowfix, very sure", "rowfix, level only")  # parts of the new tool; every other method is a rival
T = list(dict.fromkeys(r["table"] for r in D["runs"]))
M = list(D["runs"][0]["right_wrong"])
A = {(r["table"], r["kind"]): r for r in D["runs"]}
pick = np.random.default_rng(1).integers(0, len(T), (10000, len(T)))


def table(kinds, key="right_wrong"):
    V = np.array([[[A[t, k][key][m] for k in kinds] for m in M] for t in T]).mean(2)  # table x method x (right, wrong)
    net, us, out = V[..., 0] - V[..., 1], M.index("rowfix"), {}
    for j, m in enumerate(M):
        d = net[:, us] - net[:, j]
        out[m] = dict(right=V[:, j, 0].mean(), wrong=V[:, j, 1].mean(), net=net[:, j].mean(), ours_higher_by=d.mean(), ci95=np.quantile(d[pick].mean(1), [.025, .975]).tolist(), tables_ours_higher=int((d > 0).sum()))
    return out


sym, old, gene = table(SYM), table(OLD), table(SYM, "right_wrong_gene")
rival = [m for m in M if m not in OURS]
best = max(rival, key=lambda m: sym[m]["net"])
clean, rand = {t: A[t, "none"]["right_wrong"]["rowfix"] for t in T}, {t: A[t, "random"]["right_wrong"]["rowfix"] for t in T}
v = {"1a_clearly_above_every_rival": all(sym[m]["ci95"][0] > 0 for m in rival), "1b_at_least_0.05_above_best_rival": sym[best]["ours_higher_by"] >= .05,
     "2_wrong_names_at_most_half_of_best_rival": sym["rowfix"]["wrong"] <= sym[best]["wrong"] / 2,
     "3_old_kinds_at_most_0.02_below_tool_of_test_1": old["rowfix of test 1"]["ours_higher_by"] >= -.02,
     "4a_clean_tables_at_most_1pct_wrong_each": max(q[1] for q in clean.values()) <= .01, "4b_random_order_at_most_1pct_named_each": max(map(sum, rand.values())) <= .01}
said = np.mean([A[t, k]["says_wrong"] for t in T for k in SYM])
D["summary"] = dict(tables=len(T), best_rival=best, rules=v, PASS=all(v.values()), symbol_kinds=sym, old_kinds=old, symbol_kinds_by_gene=gene, clean=clean, random=rand, wrong_the_tool_expects=said,
                    per_table={t: {m: np.mean([A[t, k]["right_wrong"][m] for k in SYM], 0).round(4).tolist() for m in M} for t in T})
F.write_text(json.dumps(D, indent=1, default=lambda q: q.item()))
for n, q in (("SORTED BY GENE", sym), ("OLD KINDS", old), ("SORTED BY GENE, scored by gene", gene)):
    print(n)
    for m, r in q.items():
        print(f"  {m:<20} right {r['right']:.3f} wrong {r['wrong']:.3f} net {r['net']:.3f} | ours higher by {r['ours_higher_by']:.3f} ({r['ci95'][0]:.3f} to {r['ci95'][1]:.3f}), in {r['tables_ours_higher']} of {len(T)} tables")
print("best rival:", best, "| wrong names the tool itself expects:", round(float(said), 3))
print(v, "\nPASS" if all(v.values()) else "\nFAIL", "\nclean", clean, "\nrandom", rand)
for t, q in D["summary"]["per_table"].items():
    print(t, {m: q[m] for m in ("rowfix", "rowfix, very sure", best)})
