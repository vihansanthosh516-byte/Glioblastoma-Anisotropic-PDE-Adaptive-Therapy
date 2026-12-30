"""Fifth rowfix test: rowfix after the changes made since test 4, against rowfix as in test 4 and simple rivals, on fresh tables. Rules: paper/rowfix_test5_rules_2026-12-30.md
get     downloads the next series of the order drawn for test 3 (entry check as in tests 3 and 4); the first of each chip family is the correct table
try     the 16 used tables of test 4, to see that everything runs and what to expect
test    the locked run (once). Finished parts are kept, so a stopped test goes on where it was
judge   applies the rules"""
import json
import sys
import time

import rowfix_test4 as T  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

DAY = "2026-12-30"
D5 = T.ROOT / "data/external/rowfix_test5"
LIST, OUT, TRY = (T.ROOT / f"output/rowfix_test5{q}_{DAY}.{e}" for q, e in (("_tables", "tsv"), ("", "json"), ("_used_tables", "json")))
OLD_ORDER, OLD_LIST = T.ORDER, T.LIST
T.BEFORE = "3ff54e5"  # rowfix as in locked test 4
WANT = {"GPL570": 11, "GPL10558": 8}  # with the correct table. The other two chip families have no unused series left
SISTERS = ("GSE118790", "GSE118792", "GSE118793")  # same study (GSE118793) as GSE118791, which was used to improve rowfix
KINDS = ("symbol", "slip", "hidden", "none", "random")
HURT = KINDS[:3]
RIVALS = ("window by window", "one shift", "MuFu, all name orders and mean values", "nothing")


def get():
    """T.get with the series that test 4 did not reach"""
    J = [l.split("\t") for l in OLD_ORDER.read_text(encoding="utf8").splitlines()]
    seen = {l.split("\t")[1] for l in OLD_LIST.read_text(encoding="utf8").splitlines()[1:]}
    out = [J[0]]
    for f in WANT:
        L = [q for q in J[1:] if q[0] == f]
        out += [q for q in L[max(i for i, q in enumerate(L) if q[2] in seen) + 1:] if q[2] not in SISTERS]
    D5.mkdir(parents=True, exist_ok=True)
    T.ORDER, T.LIST, T.D4, T.WANT = D5 / "order.tsv", LIST, D5, WANT
    T.ORDER.write_text("\n".join("\t".join(q) for q in out) + "\n", encoding="utf8")
    T.get()


def whole(job):
    g, p, ref, kind, seed = job
    old, crash, t0 = T.before(), [], time.time()
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref)
    sym = B2.symbols(p)
    Xc, Rc = W.clean(X), W.clean(R)
    x, y = W.nscore(Xc.mean(1)), dict(zip(rid, W.nscore(Rc.mean(1))))
    O, at = W.orders(bad) | W.by_symbol(bad, sym), {k: i for i, k in enumerate(rid)}
    plates = [M.mufu(B3.groups(Xc), B3.groups(Rc), list(o), at, M.helped) for o in O.values()]
    out = T.tools(X, bad, R, rid, old, crash, symbol=sym) | {"window by window": B.by_window(x, y, O), "one shift": B.one_shift(x, y, O), "nothing": bad,
                                                              "MuFu, all name orders and mean values": max(plates, key=lambda v: sum(q is not None for q in v))}
    if kind == "symbol":
        o = sorted(range(len(true)), key=lambda i: true[i])
        copy = T.tools(X, bad, Xc[o], [true[i] for i in o], old, crash, symbol=sym)
    gene = lambda q: sym.get(q, "") or q
    full = lambda v: list(v) + [None] * (len(true) - len(v))
    return dict(part="whole", table=g, kind=kind, seed=seed, crash=crash, scores={k: B.score(full(v), true) for k, v in out.items()},
                wrong_gene={k: float(np.mean([q is not None and gene(q) != gene(t) for q, t in zip(full(v), true)])) for k, v in out.items()},
                copy={k: B.score(v, true) for k, v in copy.items()} if kind == "symbol" else {}, seconds=round(time.time() - t0))


def jobs(L):
    a = [(T.small, (g, r, w, 12_000_000 + 100 * i + 10 * j)) for i, (g, p, r) in enumerate(L) for j, w in enumerate(("most varying", "by chance"))]
    return a + [(whole, (g, p, r, k, 12_100_000 + 100 * i + j)) for i, (g, p, r) in enumerate(L) for j, k in enumerate(KINDS)]


def judge(runs):
    pick = lambda n: np.random.default_rng(5).integers(0, n, (10000, n))
    S1, S2 = [r for r in runs if r["part"] == "small"], [r for r in runs if r["part"] == "whole"]
    L = list(dict.fromkeys(r["table"] for r in S1))

    def lead(V):
        """V: method -> table x (right, wrong). Lead of rowfix over every other method, 95% interval over tables"""
        net, out = {m: v[:, 0] - v[:, 1] for m, v in V.items()}, {}
        for m, v in V.items():
            d = net["rowfix"] - net[m]
            out[m] = dict(right=v[:, 0].mean(), wrong=v[:, 1].mean(), rowfix_higher_by=d.mean(), ci95=np.quantile(d[pick(len(d))].mean(1), [.025, .975]).tolist())
        return out

    def smalls(what, kinds):
        A = {r["table"]: r["runs"] for r in S1 if r["rows"] == what}
        return {m: np.array([np.mean([np.mean([q["scores"][m] for q in A[t] if q["kind"] == k], 0) for k in kinds], 0) for t in L]) for m in S1[0]["runs"][0]["scores"]}

    W2 = {(r["table"], r["kind"]): r for r in S2}
    wholes = lambda kinds: {m: np.array([np.mean([W2[t, k]["scores"][m] for k in kinds], 0) for t in L]) for m in S2[0]["scores"]}
    vary, chance, big = lead(smalls("most varying", T.FIX)), lead(smalls("by chance", T.FIX)), lead(wholes(HURT))
    copy = lead({m: np.array([W2[t, "symbol"]["copy"][m] for t in L]) for m in ("rowfix", "rowfix before")})
    clean = np.concatenate([smalls(w, ("none",))["rowfix"][:, 1] for w in ("most varying", "by chance")])
    clean_whole = wholes(("none",))["rowfix"][:, 1]
    rand = max([sum(q["scores"]["rowfix"]) for r in S1 for q in r["runs"] if q["kind"] == "random"] + [sum(r["scores"]["rowfix"]) for r in S2 if r["kind"] == "random"])
    above = lambda V, m, by=0.: V[m]["ci95"][0] > 0 and V[m]["rowfix_higher_by"] >= by
    old = "rowfix before"
    rules = {"1a_most_varying_above_every_rival_by_at_least_0.05": all(above(vary, m, .05) for m in RIVALS), "1b_most_varying_above_rowfix_of_test_4": above(vary, old),
             "2_most_varying_at_most_3pct_wrong": vary["rowfix"]["wrong"] <= .03, "3_by_chance_not_more_than_0.03_below_before": chance[old]["ci95"][0] > -.03,
             "4a_whole_tables_above_every_rival": all(above(big, m) for m in RIVALS), "4b_whole_tables_above_rowfix_of_test_4": above(big, old),
             "5a_small_no_mistake_at_most_1pct_wrong_on_average_and_3pct_in_each_table": clean.mean() <= .01 and clean.max() <= .03,
             "5b_whole_no_mistake_at_most_1pct_wrong_in_each_table": clean_whole.max() <= .01, "5c_random_order_at_most_1pct_named_in_each_run": rand <= .01}
    A = {r["table"]: r["runs"] for r in S1 if r["rows"] == "most varying"}
    silent = [t for t in L if np.mean([sum(q["scores"]["rowfix"]) for q in A[t] if q["kind"] in T.FIX]) < .1]
    kinds = {w: {k: {m: v.mean(0).tolist() for m, v in smalls(w, (k,)).items()} for k in T.SMALL} for w in ("most varying", "by chance")}
    kinds["whole"] = {k: {m: v.mean(0).tolist() for m, v in wholes((k,)).items()} for k in KINDS}
    return dict(tables=len(L), rules={k: bool(v) for k, v in rules.items()}, PASS=bool(all(rules.values())), most_varying=vary, by_chance=chance, whole_tables=big, exact_copy_sorted_by_gene=copy,
                wrong_gene_sorted={m: float(np.mean([W2[t, "symbol"]["wrong_gene"][m] for t in L])) for m in S2[0]["scores"]}, silent_tables=len(silent), per_kind=kinds, clean_small_mean=float(clean.mean()),
                clean_small_worst=float(clean.max()), clean_whole_worst=float(clean_whole.max()), random_most_named=float(rand), crashes=[c for r in runs for c in r["crash"]])


def show(s):
    for k in ("most_varying", "by_chance", "whole_tables", "exact_copy_sorted_by_gene"):
        print(k)
        for m, r in s[k].items():
            print(f"  {m:<40} right {r['right']:.3f} wrong {r['wrong']:.3f} | rowfix higher by {r['rowfix_higher_by']:.3f} ({r['ci95'][0]:.3f} to {r['ci95'][1]:.3f})")
    print({k: v for k, v in s.items() if k not in ("most_varying", "by_chance", "whole_tables", "exact_copy_sorted_by_gene", "per_kind", "rules")})
    for k, v in s["rules"].items():
        print("  ", "held  " if v else "BROKEN", k)
    print("PASS" if s["PASS"] else "FAIL")


if __name__ == "__main__":
    a, T.jobs = sys.argv[1], jobs
    if a == "get":
        get()
    if a == "try":
        T.folder(T.D4)
        runs = T.go(T.fresh(), D5 / "try_parts")
        s = judge(runs)
        TRY.write_text(json.dumps(dict(simulated_mistakes=True, used_tables=True, summary=s, runs=runs), indent=1))
        show(s)
    if a == "test":
        if OUT.exists():
            sys.exit("the test was already run")
        T.LIST = LIST
        T.folder(D5)
        OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=T.go(T.fresh(), D5 / "test_parts")), indent=1))
    if a in ("test", "judge"):
        d = json.loads(OUT.read_text())
        d["summary"] = judge(d["runs"])
        OUT.write_text(json.dumps(d, indent=1))
        show(d["summary"])
