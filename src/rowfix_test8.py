"""Eighth rowfix test: rowfix with several correct tables and the choice between them (repair_many), on new tables of all diseases and two chips. Rules: paper/rowfix_test8_rules_2026-12-31.md
Tables: src/rowfix_test8_tables.py. The correct tables (library) are as new as the test tables. Scores and intervals as in test 7.
practice [small|whole]   the 16 practice tables, may be looked at
test       the locked run (once). Finished parts are kept, so a stopped test goes on where it was
judge      applies the rules"""
import json
import sys
import time

import rowfix_test8_tables as D  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

R, T = D.R, D.T
R.NEW = NEW = "rowfix, several tables"
POOL, ONE, OLD = "rowfix, pool only", R.ONE, R.OLD
OUT, TRY = (T.ROOT / f"output/rowfix_test8{q}_2026-12-31.json" for q in ("", "_practice"))


def tables(role):
    return [tuple(l.split("\t")[1:3]) for l in D.LIST.read_text(encoding="utf8").splitlines()[1:] if l.split("\t")[0] == role]


def helpers(g, p, seed):
    """10 tables of the library for this chip. The first one that holds nearly all names is the single correct table"""
    L = [h for h, q in tables("library") if q == p]
    A = [R.load(D.D8, L[i]) for i in np.random.default_rng(seed).permutation(len(L))[:10]]
    return A, next(i for i, q in enumerate(A) if len(q[0]) >= .9 * max(len(n) for n, _ in A))


def tools(X, bad, A, i, O, old, crash, **k):
    out, (ids, P, labs), (rid, V) = {}, W.pool(A), A[i]
    for name, f in ((NEW, lambda: W.repair_many(X, bad, A, sure=.8, **k)), (ONE, lambda: W.repair(X, bad, V, rid, sure=.8, **k)), (OLD, lambda: old.repair(X, bad, V, rid, sure=.8, **k))):
        try:
            out[name] = f()["name"]
        except Exception as e:  # a crash counts as no names, and is reported
            crash.append(name + " " + repr(e))
            out[name] = [None] * len(X)
    x = W.nscore(X.mean(1))
    for what, n, r in (("one table", rid, V), ("pool", ids, P)):
        y, at = dict(zip(n, W.nscore(r.mean(1)))), {q: j for j, q in enumerate(n)}
        plates = [M.mufu(B3.groups(X), B3.groups(r), list(o), at, M.helped) for o in O.values()]
        out |= {f"window by window, {what}": B.by_window(x, y, O), f"one shift, {what}": B.one_shift(x, y, O), f"MuFu, {what}": max(plates, key=lambda v: sum(q is not None for q in v))}
    return out | {"nothing": bad}


def small(job):
    """1,000 rows of a table. The correct tables are whole, and their rows are in random order, so that they do not show the right order"""
    g, p, what, seed = job
    old, crash, runs, t0 = T.before(), [], [], time.time()
    A, one = helpers(g, p, seed)
    rng = np.random.default_rng(seed)
    n0, X0 = R.load(D.D8, g)
    both = set(W.pool([(n, V[:, :1]) for n, V in A])[0]) & set(A[one][0])
    keep = [i for i, q in enumerate(n0) if q in both]
    k = [keep[i] for i in np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))]
    n, X = [n0[i] for i in k], X0[k]
    A = [([n1[i] for i in a], V[a]) for n1, V in A for a in [rng.permutation(len(n1))]]
    for kind in T.SMALL:
        rows, bad = T.damage(kind, n, rng)
        runs.append(dict(kind=kind, repeat=0, scores=R.marks(tools(X[rows], bad, A, one, W.orders(bad), old, crash), [n[i] for i in rows])))
    return dict(part="small", table=g, chip=p, rows=what, seed=seed, crash=crash, runs=runs, seconds=round(time.time() - t0))


def whole(job):
    g, p, kind, seed = job
    old, crash, t0 = T.before(), [], time.time()
    A, one = helpers(g, p, seed)
    T.folder(D.D8)
    true, X, bad = M.make(g, p, kind, seed)
    sym = B2.symbols(p)
    out = tools(W.clean(X), bad, A, one, W.orders(bad) | W.by_symbol(bad, sym), old, crash, symbol=sym)
    gene = lambda q: sym.get(q, "") or q
    return dict(part="whole", table=g, chip=p, kind=kind, seed=seed, crash=crash, scores=R.marks(out, true),
                wrong_gene={k: float(np.mean([q is not None and gene(q) != gene(t) for q, t in zip(list(v) + [None] * (len(true) - len(v)), true)])) for k, v in out.items()}, seconds=round(time.time() - t0))


def jobs(L, base):
    a = [(small, (g, p, w, base + 100 * i + 10 * j)) for i, (g, p) in enumerate(L) for j, w in enumerate(("most varying", "by chance"))]
    return a, [(whole, (g, p, k, base + 100_000 + 100 * i + j)) for j, k in enumerate(R.KINDS) for i, (g, p) in enumerate(L)]


def judge(runs):
    s = R.judge(runs)
    r, vary, chance = s["rules"], s["most_varying"], s["by_chance"]
    above = lambda m: bool(vary[m]["ci95"][0] > 0)
    for k in [k for k in r if k[:2] in ("1b", "1c", "3_")]:
        del r[k]
    r["1b_most_varying_above_rowfix_with_one_table"], r["1c_most_varying_above_rowfix_of_test_4"] = above(ONE), above(OLD)
    r["3_by_chance_not_more_than_0.02_below_one_table_and_test_4"] = all(bool(chance[m]["ci95"][0] > -.02) for m in (ONE, OLD))
    chips = {}
    for p in D.CHIPS:
        q = R.judge([v for v in runs if v["chip"] == p])
        chips[p] = {k: q[k] for k in ("tables", "small_both", "most_varying", "by_chance", "whole_tables", "sorted_by_gene")}
    r["6_mean_above_one_table_and_test_4_for_each_chip"] = all(bool(chips[p][k][m]["pool_higher_by"] > 0) for p in chips for k in ("most_varying", "whole_tables") for m in (ONE, OLD))
    s["rules"], s["PASS"], s["each_chip"] = dict(sorted(r.items())), all(r.values()), chips
    return s


def show(s):
    R.show(s)
    for p, q in s["each_chip"].items():
        for k in ("most_varying", "by_chance", "whole_tables", "sorted_by_gene"):
            print(p, k, *[f"{m}: {100 * q[k][m]['right']:.1f}/{100 * q[k][m]['wrong']:.1f} |" for m in (NEW, ONE, OLD, "window by window, pool", "MuFu, pool")])


def go(J, part):
    T.jobs = lambda _: J
    return T.go(None, D.D8 / part)


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "practice":
        S1, S2 = jobs(tables("practice"), 15_000_000)
        some = {g for p in D.CHIPS for g in [t for t, q in tables("practice") if q == p][:4]}  # whole tables are slow: 4 for each chip
        runs = go(S1 if sys.argv[2] == "small" else [j for j in S1 + S2 if j[1][0] in some], "practice_parts")
        if sys.argv[2] == "small":
            runs = [q for r in runs for q in r["runs"] for q in [q | {k: r[k] for k in ("table", "chip", "rows", "crash")}]]
            for w in ("most varying", "by chance"):
                for p in D.CHIPS:
                    for k in (T.FIX, ("none",), ("random",)):
                        A_ = [q for q in runs if q["rows"] == w and q["chip"] == p and q["kind"] in k]
                        print(w, p, k[0], {m: tuple((100 * np.mean([q["scores"][m] for q in A_], 0)).round(1).tolist()) for m in (NEW, ONE, OLD, "window by window, pool", "MuFu, pool")}, "worst", round(100 * max(q["scores"][NEW][1] for q in A_), 1))
            print("crashes", [q["crash"] for q in runs if q["crash"]][:3])
        else:
            s = judge(runs)
            TRY.write_text(json.dumps(dict(simulated_mistakes=True, practice_tables=True, summary=s, runs=runs), indent=1))
            show(s)
    if a == "test":
        if OUT.exists():
            sys.exit("the test was already run")
        OUT.write_text(json.dumps(dict(simulated_mistakes=True, runs=go(sum(jobs(tables("test"), 16_000_000), []), "test_parts")), indent=1))
    if a in ("test", "judge"):
        d = json.loads(OUT.read_text())
        d["summary"] = judge(d["runs"])
        OUT.write_text(json.dumps(d, indent=1))
        show(d["summary"])
