"""Applies the rules of the third test (paper/rowfix_test3_rules_DRAFT_2026-12-28.md) to output/rowfix_test3_2026-12-28.json.   py -3.14 src/rowfix_judge3.py [file]"""
import json
import sys
from pathlib import Path

import numpy as np

F = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "output/rowfix_test3_2026-12-28.json"
D = json.loads(F.read_text())
PLATE = ("plates swapped and turned", "plate skipped")
SYM, OLD = ("symbol", "symbol lost"), ("slip", "drops", "resort", "part", "hidden", "drift")
A = {(r["table"], r["kind"]): r for r in D["runs"]}
T = list(dict.fromkeys(t for t, _ in A))
M = list(D["runs"][0]["scores"])
MUFU, RIVALS = [m for m in M if m.startswith("MuFu")], [m for m in M if m != "rowfix"]
pick = np.random.default_rng(3).integers(0, len(T), (10000, len(T)))


def compare(get):
    """get(table, method) -> list of (right, wrong). Equal weight for every kind and table; 95% interval over tables"""
    V = np.array([[np.mean(get(t, m), 0) for m in M] for t in T])
    net, out = V[..., 0] - V[..., 1], {}
    for j, m in enumerate(M):
        d = net[:, M.index("rowfix")] - net[:, j]
        out[m] = dict(right=V[:, j, 0].mean(), wrong=V[:, j, 1].mean(), net=net[:, j].mean(), rowfix_higher_by=d.mean(), ci95=np.quantile(d[pick].mean(1), [.025, .975]).tolist(), tables_rowfix_higher=int((d > 0).sum()))
    return out


main = compare(lambda t, m: [A[t, k]["scores"][m]["all"] for k in SYM + OLD + PLATE])
home = compare(lambda t, m: [A[t, k]["scores"][m]["moved"] for k in PLATE])
gene = compare(lambda t, m: [A[t, k]["scores"][m]["gene"] for k in SYM + OLD + PLATE])
gsym = compare(lambda t, m: [A[t, k]["scores"][m]["gene"] for k in SYM])
best, bm = max(RIVALS, key=lambda m: main[m]["net"]), max(MUFU, key=lambda m: home[m]["net"])
clean, rand = {t: A[t, "none"]["scores"]["rowfix"]["all"] for t in T}, {t: A[t, "random"]["scores"]["rowfix"]["all"] for t in T}
rules = {"1a_clearly_above_every_rival": all(main[m]["ci95"][0] > 0 for m in RIVALS), "1b_at_least_0.05_above_the_best_rival": main[best]["rowfix_higher_by"] >= .05,
         "2_on_plates_not_more_than_0.05_below_the_best_MuFu": home[bm]["ci95"][0] > -.05,
         "3a_clean_tables_at_most_1pct_wrong_each": max(q[1] for q in clean.values()) <= .01, "3b_random_order_at_most_1pct_named_each": max(map(sum, rand.values())) <= .01}
second = {"by_gene_clearly_above_every_rival": all(gene[m]["ci95"][0] > 0 for m in RIVALS), "by_gene_sorted_by_gene_only": all(gsym[m]["ci95"][0] > 0 for m in RIVALS)}
copy = {c: {m: np.mean([r["copy"][c][m] for r in D["runs"] if r["copy"]], 0).tolist() for m in ("CADE", "rowfix")} for c in ("exact copy", "copy rounded to 2 decimals")}
crash = sum(bool(r["crash"]) for r in D["runs"])
D["summary"] = dict(tables=len(T), rules=rules, PASS=all(rules.values()), second=second, best_rival=best, best_mufu_on_plates=bm, main=main, plates_moved_rows=home, by_gene=gene, by_gene_symbol_kinds=gsym,
                    with_a_copy=copy, clean=clean, random=rand, crashes=crash, says_wrong=np.mean([A[t, k]["says_wrong"] for t in T for k in SYM + OLD + PLATE]),
                    per_kind={k: {m: np.mean([A[t, k]["scores"][m]["all"] for t in T], 0).tolist() for m in M} for k in dict.fromkeys(k for _, k in A)})
F.write_text(json.dumps(D, indent=1, default=lambda q: q.item()))
for n, q in (("MAIN: all ten kinds", main), ("PLATES, moved rows", home), ("MAIN, counted by gene", gene), ("SORTED BY GENE, counted by gene", gsym)):
    print(n)
    for m, r in q.items():
        print(f"  {m:<40} right {r['right']:.3f} wrong {r['wrong']:.3f} | rowfix higher by {r['rowfix_higher_by']:.3f} ({r['ci95'][0]:.3f} to {r['ci95'][1]:.3f}), {r['tables_rowfix_higher']} of {len(T)}")
print("with a copy of the same data (right, wrong):", json.dumps(copy), "\nbest rival", best, "| best MuFu", bm, "| crashes", crash, "\nrules", rules, "\nsecond", second, "\nPASS" if all(rules.values()) else "\nFAIL")
