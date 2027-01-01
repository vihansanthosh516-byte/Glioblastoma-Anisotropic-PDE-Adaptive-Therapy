"""Sixth rowfix test: rowfix after the repairs made since test 5, against rowfix as in test 4 and simple rivals, on fresh tables. Rules: paper/rowfix_test6_rules_2026-12-31.md
The parts, methods and scores are those of test 5 (src/rowfix_test5.py); only the tables and two rules differ.
get     downloads the next GPL570 series of the order drawn for test 3 (entry check as before); the first is the correct table
try     the 16 used tables of test 5, to see that everything runs and what to expect
test    the locked run (once). Finished parts are kept, so a stopped test goes on where it was
judge   applies the rules"""
import gzip
import json
import sys

import rowfix_test5 as V  # first: it also limits the math threads

import numpy as np

T = V.T
DAY = "2026-12-31"
D6 = T.ROOT / "data/external/rowfix_test6"
LIST, OUT, TRY = (T.ROOT / f"output/rowfix_test6{q}_{DAY}.{e}" for q, e in (("_tables", "tsv"), ("", "json"), ("_used_tables", "json")))
WANT = {"GPL570": 21}  # with the correct table. The other chip families have at most 1 unused series left
SISTERS = ("GSE68029",)  # series of the same study as a used table or as the correct table


def study(d, g):
    """the study (super series) and the contact person of a series"""
    with gzip.open(d / f"{g}_series_matrix.txt.gz", "rt", encoding="utf8", errors="replace") as h:
        L = [l.rstrip("\n").replace('"', "").split("\t") for _, l in zip(range(80), h)]
    return {v for l in L if l[0] == "!Series_relation" for v in l[1:] if "Series of" in v}, " ".join(v for l in L if l[0] == "!Series_contact_name" for v in l[1:])


def get():
    J = [l.split("\t") for l in V.OLD_ORDER.read_text(encoding="utf8").splitlines()]
    seen = {l.split("\t")[1] for l in V.LIST.read_text(encoding="utf8").splitlines()[1:]}
    out = [J[0]]
    for f in WANT:
        L = [q for q in J[1:] if q[0] == f]
        out += [q for q in L[max(i for i, q in enumerate(L) if q[2] in seen) + 1:] if q[2] not in SISTERS]
    D6.mkdir(parents=True, exist_ok=True)
    T.ORDER, T.LIST, T.D4, T.WANT = D6 / "order.tsv", LIST, D6, WANT
    T.ORDER.write_text("\n".join("\t".join(q) for q in out) + "\n", encoding="utf8")
    T.get()


def judge(runs):
    s = V.judge(runs)
    r, old = s["rules"], "rowfix before"
    del r["3_by_chance_not_more_than_0.03_below_before"]
    r["3_by_chance_not_more_than_0.02_below_before"] = bool(s["by_chance"][old]["ci95"][0] > -.02)
    r["6_exact_copy_not_more_than_0.02_below_before"] = bool(s["exact_copy_sorted_by_gene"][old]["ci95"][0] > -.02)
    s["rules"], s["PASS"] = dict(sorted(r.items())), all(r.values())
    return s


def jobs(L):
    return [(f, (*a[:-1], a[-1] + 1_000_000)) for f, a in V.jobs(L)]  # other seeds than in test 5


if __name__ == "__main__":
    a, T.jobs = sys.argv[1], jobs
    if a == "get":
        get()
    if a == "relations":
        for g in [l.split("\t")[1] for l in LIST.read_text(encoding="utf8").splitlines()[1:]]:
            print(g, *study(D6, g))
    if a == "try":
        T.LIST = V.LIST
        T.folder(V.D5)
        runs = T.go(T.fresh(), D6 / "try_parts")
        s = judge(runs)
        TRY.write_text(json.dumps(dict(simulated_mistakes=True, used_tables=True, summary=s, runs=runs), indent=1))
        V.show(s)
    if a == "test":
        if OUT.exists():
            sys.exit("the test was already run")
        T.LIST = LIST
        T.folder(D6)
        OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=T.go(T.fresh(), D6 / "test_parts")), indent=1))
    if a in ("test", "judge"):
        d = json.loads(OUT.read_text())
        d["summary"] = judge(d["runs"])
        OUT.write_text(json.dumps(d, indent=1))
        V.show(d["summary"])
