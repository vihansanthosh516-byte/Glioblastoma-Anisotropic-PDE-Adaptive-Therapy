"""Seventh rowfix test: rowfix with a pool of correct tables from several labs, on fresh tables. Rules: paper/rowfix_test7_rules_2026-12-31.md
The correct tables are used GPL570 tables of tests 4 to 6, so every fresh table can be a test table. The rivals get the same pool.
get     downloads the GPL570 series that are left in the order drawn for test 3; entry check; shared samples, same studies, near copies
try     four used tables of test 6, to see that everything runs
test    the locked run (once). Finished parts are kept, so a stopped test goes on where it was
judge   applies the rules"""
import json
import sys
import time

import rowfix_test6 as S  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

T, V = S.T, S.V
D7 = T.ROOT / "data/external/rowfix_test7"
LIST, OUT = (T.ROOT / f"output/rowfix_test7{q}_{S.DAY}.{e}" for q, e in (("_tables", "tsv"), ("", "json")))
USED = ((V.OLD_LIST, T.D4), (V.LIST, V.D5), (S.LIST, S.D6))
COPIES = ("GSE168457", "GSE86574", "GSE68015")  # hold near copies of samples of GSE34824 or GSE66354 (found with nearest())
CHIP, LABS, REPEATS = "GPL570", 10, 3
NEW, ONE, OLD = "rowfix, pool", "rowfix, one table", "rowfix of test 4, one table"
KINDS = ("symbol", "slip", "hidden", "none", "random")
HURT = KINDS[:3]


def used():
    return [(d, l.split("\t")[1]) for f, d in USED for l in f.read_text(encoding="utf8").splitlines()[1:] if l.split("\t")[2] == CHIP]


def load(d, g):
    T.folder(d)
    n, X = B2.load(g)
    return n, W.clean(X)


def samples(d, g):
    T.folder(d)
    return T.P3.samples(g)


def get():
    seen = {g for _, g in used()}
    L = [l.split("\t") for l in (S.D6 / "order.tsv").read_text(encoding="utf8").splitlines()[1:]]
    L = [q[2] for q in L if q[0] == CHIP]
    L = L[max(i for i, g in enumerate(L) if g in seen) + 1:]
    D7.mkdir(parents=True, exist_ok=True)
    T.P3.fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/{CHIP}/annot/{CHIP}.annot.gz", D7 / f"{CHIP}.annot.gz")
    why, lev, old = dict(near_copies=0, file=0, shared_or_same_study=0, small=0, entry=0), {}, used()
    ids, study = {q: samples(*q) for q in old}, {q: S.study(*q)[0] for q in old}
    for g in L:
        if g in COPIES:
            why["near_copies"] += 1
            continue
        if not T.P3.fetch(T.P3.url(g), D7 / f"{g}_series_matrix.txt.gz"):
            why["file"] += 1
            continue
        i, s = samples(D7, g), S.study(D7, g)[0]
        if any(i & k for k in ids.values()) or any(s & k for k in study.values()):
            why["shared_or_same_study"] += 1
            continue
        n, X = load(D7, g)
        if len(n) < 5000 or len(set(n)) < len(n) or X.shape[1] < 12:
            why["small"] += 1
            continue
        ids[g], study[g], lev[g] = i, s, dict(zip(n, W.nscore(X.mean(1)).tolist()))
    base = {g: dict(zip(n, W.nscore(X.mean(1)).tolist())) for q in old for g, (n, X) in [(q[1], load(*q))]}  # the usual levels come from the used tables too
    names = sorted(set().union(*lev.values(), *base.values()))
    fit = {g: T.S.screen(list(v), np.array(list(v.values())), T.S.usual(list((lev | base).items()), {g}), names) for g, v in lev.items()}
    ok = [g for g in lev if fit[g]["kind"] == "fits"]
    why["entry"] = len(lev) - len(ok)
    print("taken", len(ok), "| left out:", why)  # tables that do not pass are not named: see the scan rules
    LIST.write_text("\n".join(["use\tseries\tplatform\tsamples\tbytes"] + [f"test\t{g}\t{CHIP}\t{len(ids[g])}\t{(D7 / f'{g}_series_matrix.txt.gz').stat().st_size}" for g in ok]) + "\n", encoding="utf8")
    print(LIST.read_text(encoding="utf8"))
    who = {S.study(*q)[1] for q in old}
    print("same contact person as a used table:", [g for g in ok if S.study(D7, g)[1] in who])
    rows = np.random.default_rng(7).permutation(sorted(set.intersection(*[set(lev[g]) for g in ok], *[set(v) for v in base.values()])))[:4000]

    def z(d, g):
        n, X = load(d, g)
        at = {q: i for i, q in enumerate(n)}
        X = X[[at[q] for q in rows]].astype("f8")
        X -= X.mean(0)
        return X / np.linalg.norm(X, axis=0)
    U = {g: z(d, g) for d, g in old} | {g: z(D7, g) for g in ok}
    for g in ok:
        r, h = max((float((U[g].T @ u).max()), h) for h, u in U.items() if h != g)
        print(g, "nearest sample of another series", round(r, 4), h, "|", S.study(D7, g)[1])


def helpers(d, g, seed):
    """the pool (up to 10 used tables, not of the same study or contact person) and one of these tables alone"""
    s, who = S.study(d, g)
    L = [q for q in used() if q[1] != g and S.study(*q)[1] != who and not S.study(*q)[0] & s]
    A = [load(*L[i]) for i in np.random.default_rng(seed).permutation(len(L))[:LABS]]
    return next(q for q in A if len(q[0]) > 50000), W.pool(A)  # two used tables hold only a part of the names


def tools(X, bad, one, pool, O, old, crash, **k):
    (rid, R), (ids, P, labs), out = one, pool, {}
    for name, f in ((NEW, lambda: W.repair(X, bad, P, ids, sure=.8, labs=labs, **k)), (ONE, lambda: W.repair(X, bad, R, rid, sure=.8, **k)), (OLD, lambda: old.repair(X, bad, R, rid, sure=.8, **k))):
        try:
            out[name] = f()["name"]
        except Exception as e:  # a crash counts as no names, and is reported
            crash.append(name + " " + repr(e))
            out[name] = [None] * len(X)
    x = W.nscore(X.mean(1))
    for what, n, r in (("one table", rid, R), ("pool", ids, P)):
        y, at = dict(zip(n, W.nscore(r.mean(1)))), {q: i for i, q in enumerate(n)}
        plates = [M.mufu(B3.groups(X), B3.groups(r), list(o), at, M.helped) for o in O.values()]
        out |= {f"window by window, {what}": B.by_window(x, y, O), f"one shift, {what}": B.one_shift(x, y, O), f"MuFu, {what}": max(plates, key=lambda v: sum(q is not None for q in v))}
    return out | {"nothing": bad}


def marks(out, true):
    return {k: B.score(list(v) + [None] * (len(true) - len(v)), true) for k, v in out.items()}


def small(job):
    """1,000 rows of a table. The correct tables are whole, and their rows are in random order, so that they do not show the right order"""
    d, g, what, seed = job
    old, crash, runs, t0 = T.before(), [], [], time.time()
    one, (ids, P, labs) = helpers(d, g, seed)
    n0, X0 = load(d, g)
    both = set(one[0]) & set(ids)
    keep = [i for i, q in enumerate(n0) if q in both]
    for s in range(REPEATS):
        rng = np.random.default_rng(seed + s)
        k = [keep[i] for i in np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))]
        n, X, a, b = [n0[i] for i in k], X0[k], rng.permutation(len(one[0])), rng.permutation(len(ids))
        o1, p1 = ([one[0][i] for i in a], one[1][a]), ([ids[i] for i in b], P[b], tuple(m[b] for m in labs))
        for kind in T.SMALL:
            rows, bad = T.damage(kind, n, rng)
            runs.append(dict(kind=kind, repeat=s, scores=marks(tools(X[rows], bad, o1, p1, W.orders(bad), old, crash), [n[i] for i in rows])))
    return dict(part="small", table=g, rows=what, seed=seed, crash=crash, runs=runs, seconds=round(time.time() - t0))


def whole(job):
    d, g, kind, seed = job
    old, crash, t0 = T.before(), [], time.time()
    one, pool = helpers(d, g, seed)
    T.folder(d)
    true, X, bad = M.make(g, CHIP, kind, seed)
    sym = B2.symbols(CHIP)
    out = tools(W.clean(X), bad, one, pool, W.orders(bad) | W.by_symbol(bad, sym), old, crash, symbol=sym)
    gene = lambda q: sym.get(q, "") or q
    return dict(part="whole", table=g, kind=kind, seed=seed, crash=crash, scores=marks(out, true),
                wrong_gene={k: float(np.mean([q is not None and gene(q) != gene(t) for q, t in zip(list(v) + [None] * (len(true) - len(v)), true)])) for k, v in out.items()}, seconds=round(time.time() - t0))


def jobs(L):
    a = [(small, (d, g, w, 14_000_000 + 100 * i + 10 * j)) for i, (d, g) in enumerate(L) for j, w in enumerate(("most varying", "by chance"))]
    return a + [(whole, (d, g, k, 14_100_000 + 100 * i + j)) for j, k in enumerate(KINDS) for i, (d, g) in enumerate(L)]


def judge(runs):
    S1, S2 = [r for r in runs if r["part"] == "small"], [r for r in runs if r["part"] == "whole"]
    L = list(dict.fromkeys(r["table"] for r in S1))
    pick = np.random.default_rng(7).integers(0, len(L), (10000, len(L)))
    methods = list(S2[0]["scores"])
    rivals = [m for m in methods if m not in (NEW, ONE, OLD)]
    A, C = {(r["table"], r["rows"]): r["runs"] for r in S1}, {(r["table"], r["kind"]): r["scores"] for r in S2}

    def lead(Q):
        """Q: method -> table x (right, wrong). Lead of rowfix with the pool over every other method, 95% interval over tables"""
        out = {}
        for m, v in Q.items():
            e = (Q[NEW][:, 0] - Q[NEW][:, 1]) - (v[:, 0] - v[:, 1])
            out[m] = dict(right=v[:, 0].mean(), wrong=v[:, 1].mean(), pool_higher_by=e.mean(), ci95=np.quantile(e[pick].mean(1), [.025, .975]).tolist(), tables_where_pool_is_lower=int((e < 0).sum()))
        return out

    small1 = lambda w, kinds: {m: np.array([np.mean([np.mean([q["scores"][m] for q in A[t, w] if q["kind"] == k], 0) for k in kinds], 0) for t in L]) for m in methods}
    smalls = lambda w, kinds: small1(w, kinds) if w != "both" else {m: (small1("most varying", kinds)[m] + small1("by chance", kinds)[m]) / 2 for m in methods}
    wholes = lambda kinds: {m: np.array([np.mean([C[t, k][m] for k in kinds], 0) for t in L]) for m in methods}
    both, vary, chance, big, gene = lead(smalls("both", T.FIX)), lead(smalls("most varying", T.FIX)), lead(smalls("by chance", T.FIX)), lead(wholes(HURT)), lead(wholes(("symbol",)))
    above = lambda Q, m, by=0.: Q[m]["ci95"][0] > 0 and Q[m]["pool_higher_by"] >= by
    clean = np.concatenate([smalls(w, ("none",))[NEW][:, 1] for w in ("most varying", "by chance")])
    clean_whole = wholes(("none",))[NEW][:, 1]
    rand = max([sum(q["scores"][NEW]) for r in S1 for q in r["runs"] if q["kind"] == "random"] + [sum(C[t, "random"][NEW]) for t in L])
    rules = {"1a_most_varying_above_every_rival_by_at_least_0.05": all(above(vary, m, .05) for m in rivals), "1b_small_both_kinds_of_rows_above_rowfix_with_one_table": above(both, ONE), "1c_small_both_kinds_of_rows_above_rowfix_of_test_4": above(both, OLD),
             "2_most_varying_at_most_3pct_wrong": vary[NEW]["wrong"] <= .03, "3_mean_not_below_one_table_or_test_4_in_each_kind_of_rows": all(Q[m]["pool_higher_by"] >= 0 for Q in (vary, chance) for m in (ONE, OLD)),
             "4a_whole_tables_above_every_rival": all(above(big, m) for m in rivals), "4b_whole_tables_above_rowfix_with_one_table": above(big, ONE), "4c_whole_tables_above_rowfix_of_test_4": above(big, OLD),
             "5a_small_no_mistake_at_most_1pct_wrong_on_average_and_3pct_in_each_table": clean.mean() <= .01 and clean.max() <= .03,
             "5b_whole_no_mistake_at_most_1pct_wrong_in_each_table": clean_whole.max() <= .01, "5c_random_order_at_most_1pct_named_in_each_run": rand <= .01}
    kinds = {w: {k: {m: v.mean(0).tolist() for m, v in smalls(w, (k,)).items()} for k in T.SMALL} for w in ("most varying", "by chance")} | {"whole": {k: {m: v.mean(0).tolist() for m, v in wholes((k,)).items()} for k in KINDS}}
    return dict(tables=len(L), rules={k: bool(v) for k, v in rules.items()}, PASS=bool(all(rules.values())), small_both=both, most_varying=vary, by_chance=chance, whole_tables=big, sorted_by_gene=gene,
                wrong_gene_sorted={m: float(np.mean([r["wrong_gene"][m] for r in S2 if r["kind"] == "symbol"])) for m in methods}, per_kind=kinds, clean_small_mean=float(clean.mean()), clean_small_worst=float(clean.max()),
                clean_whole_worst=float(clean_whole.max()), random_most_named=float(rand), crashes=[c for r in runs for c in r["crash"]])


def show(s):
    for k in ("small_both", "most_varying", "by_chance", "whole_tables", "sorted_by_gene"):
        print(k)
        for m, r in s[k].items():
            print(f"  {m:<30} right {r['right']:.3f} wrong {r['wrong']:.3f} | pool higher by {r['pool_higher_by']:.4f} ({r['ci95'][0]:.4f} to {r['ci95'][1]:.4f}), lower in {r['tables_where_pool_is_lower']}")
    print({k: v for k, v in s.items() if isinstance(v, (int, float, list))}, s["wrong_gene_sorted"])
    for k, v in s["rules"].items():
        print("  ", "held  " if v else "BROKEN", k)
    print("PASS" if s["PASS"] else "FAIL")


if __name__ == "__main__":
    a, T.jobs = sys.argv[1], jobs
    if a == "get":
        get()
    if a == "try":
        show(judge(T.go([(S.D6, g) for g in ("GSE34482", "GSE46531", "GSE33331", "GSE117905")], D7 / "try_parts")))
    if a == "test":
        if OUT.exists():
            sys.exit("the test was already run")
        L = [(D7, l.split("\t")[1]) for l in LIST.read_text(encoding="utf8").splitlines()[1:]]
        OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=T.go(L, D7 / "test_parts")), indent=1))
    if a in ("test", "judge"):
        d = json.loads(OUT.read_text())
        d["summary"] = judge(d["runs"])
        OUT.write_text(json.dumps(d, indent=1))
        show(d["summary"])
