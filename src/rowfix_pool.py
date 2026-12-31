"""rowfix with one correct table and with a pool of correct tables from several labs. Only tables that were used before (tests 4 to 6); made-up mistakes, not a locked test.
py -3.14 src/rowfix_pool.py small|sorted1|sorted2|sorted3|sorted4|other|mufu"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import rowfix_test6 as S  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_bench2 as B2
import rowfix_bench3 as B3
import rowfix_vs_mufu as M

T, V = S.T, S.V
OUT = T.ROOT / "output" / "rowfix_pool_2026-12-31.json"
LABS = 10
BUILD = ("GSE11285", "GSE34482", "GSE75003", "GSE46531", "GSE117905")  # the pool was built while looking at these
SETS = ((V.OLD_LIST, T.D4), (V.LIST, V.D5), (S.LIST, S.D6))


def series(k):
    return [(SETS[k][1], *l.split("\t")[:3]) for l in SETS[k][0].read_text(encoding="utf8").splitlines()[1:]]  # folder, use, series, chip


def load(d, g):
    T.folder(d)
    n, X = B2.load(g)
    return n, W.clean(X)


def targets():
    """(folder, series, chip, its single correct table, the lists that the pool comes from). Pool and target are never from the same test."""
    out = []
    for k, chips, source in ((0, ("GPL570",), (2,)), (1, ("GPL570",), (2,)), (1, ("GPL10558",), (0,)), (2, ("GPL570",), (0, 1))):
        ref = None
        for d, use, g, p in series(k):
            if p not in chips:
                continue
            if use == "reference":
                ref = g
            else:
                out.append((d, g, p, ref, source))
    return out


def helpers(d, g, p, source, seed):
    who = S.study(d, g)[1]
    L = [(e, h) for k in source for e, _, h, q in series(k) if q == p and S.study(e, h)[1] != who]
    return W.pool([load(*L[i]) for i in np.random.default_rng(seed).permutation(len(L))[:LABS]])


def small(job):
    d, g, p, ref, source, what, seed = job
    one, (ids, R, labs) = load(d, ref), helpers(d, g, p, source, seed)
    n0, X0 = load(d, g)
    rng, at, both = np.random.default_rng(seed), [{q: i for i, q in enumerate(r)} for r in (one[0], ids)], set(one[0]) & set(ids)
    keep = [i for i, q in enumerate(n0) if q in both]
    k = np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))
    n, X, out = [n0[keep[i]] for i in k], X0[[keep[i] for i in k]], []
    o1, o2 = rng.permutation(len(one[0])), rng.permutation(len(ids))
    level = lambda r, m, a: dict(zip(n, W.nscore(np.array([m[a[q]] for q in n]))))
    y1, y2 = level(None, one[1].mean(1), at[0]), level(None, R.mean(1), at[1])
    for kind in T.SMALL:
        rows, bad = T.damage(kind, n, rng)
        true, Z, O = [n[i] for i in rows], X[rows], W.orders(bad)
        x = W.nscore(Z.mean(1))
        full = lambda v: T.B.score(list(v) + [None] * (len(true) - len(v)), true)
        out.append({"table": g, "rows": what, "kind": kind,
                    "one table": full(W.repair(Z, bad, one[1][o1], [one[0][i] for i in o1], sure=.8)["name"]),
                    "pool": full(W.repair(Z, bad, R[o2], [ids[i] for i in o2], sure=.8, labs=tuple(m[o2] for m in labs))["name"]),
                    "window by window, one table": full(B.by_window(x, y1, O)), "window by window, pool": full(B.by_window(x, y2, O))})
    return out


def whole(job):
    d, g, p, ref, source, kind, seed = job
    one, (ids, R, labs) = load(d, ref), helpers(d, g, p, source, seed)
    T.folder(d)
    true, X, bad = M.make(g, p, kind, seed)
    sym = B2.symbols(p)
    O, x = W.orders(bad) | W.by_symbol(bad, sym), W.nscore(W.clean(X).mean(1))
    full = lambda v: T.B.score(list(v) + [None] * (len(true) - len(v)), true)
    f = lambda r, i, **k: W.repair(X, bad, r, i, symbol=sym, sure=.8, **k)["name"]
    w = lambda r, i: B.by_window(x, dict(zip(i, W.nscore(r.mean(1)))), O)
    return [{"table": g, "rows": "whole", "kind": kind, "one table": full(f(one[1], one[0])), "pool": full(f(R, ids, labs=labs)),
             "window by window, one table": full(w(one[1], one[0])), "window by window, pool": full(w(R, ids))}]


def mufu(job):
    """MuFu on the whole tables of the other parts (same tables, mistakes and pools), with the best name order and the mean values, as in test 5"""
    d, g, p, ref, source, kind, seed = job
    one, (ids, R, _) = load(d, ref), helpers(d, g, p, source, seed)
    T.folder(d)
    true, X, bad = M.make(g, p, kind, seed)
    O, Xc = W.orders(bad) | W.by_symbol(bad, B2.symbols(p)), B3.groups(W.clean(X))

    def f(r, names):
        at = {k: i for i, k in enumerate(names)}
        v = max((M.mufu(Xc, B3.groups(r), list(o), at, M.helped) for o in O.values()), key=lambda v: sum(q is not None for q in v))
        return T.B.score(list(v) + [None] * (len(true) - len(v)), true)
    return [{"table": g, "rows": "whole", "kind": kind, "MuFu, one table": f(one[1], one[0]), "MuFu, pool": f(R, ids)}]


def show(rows):
    M4 = [k for k in rows[0] if k not in ("table", "rows", "kind")]
    for grp, f in (("built on", lambda q: q["table"] in BUILD), ("checked", lambda q: q["table"] not in BUILD)):
        for w in dict.fromkeys(q["rows"] for q in rows):
            for k in dict.fromkeys(q["kind"] for q in rows):
                A = [q for q in rows if q["rows"] == w and q["kind"] == k and f(q)]
                if A:
                    print(grp, w, k, len(A), *[f"{m}: {100 * np.mean([q[m][0] for q in A]):.1f}/{100 * np.mean([q[m][1] for q in A]):.2f} ({100 * max(q[m][1] for q in A):.1f}) |" for m in M4])


if __name__ == "__main__":
    part, L = sys.argv[1], targets()
    if part == "small":
        J, f = [(*t, w, 81000 + 100 * i) for i, t in enumerate(L) for w in ("most varying", "by chance")], small
    elif part == "other":
        J, f = [(*t, k, 82000 + 100 * i) for i, t in enumerate(L) if i % 5 == 0 for k in ("none", "hidden", "random")], whole
    elif part == "mufu":
        J, f = [(*t, k, (83000 if k == "symbol" else 82000) + 100 * i) for i, t in enumerate(L) for k in ("symbol", "none", "hidden") if k == "symbol" or i % 5 == 0], mufu
    else:
        J, f = [(*t, "symbol", 83000 + 100 * i) for i, t in enumerate(L) if i % 4 == int(part[-1]) - 1], whole
    print(len(L), "tables,", len(J), "jobs", flush=True)
    done = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else dict(labs_in_pool=LABS, columns=("right", "wrong"))
    rows = done.setdefault(part, [])
    if part != "small":  # slow: keep each finished table, so that a stopped run can go on
        J = [j for j in J if (j[1], j[5]) not in {(q["table"], q["kind"]) for q in rows}]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(f, J):
            rows += r
            OUT.write_text(json.dumps(done, indent=1), encoding="utf8")
    show(rows)
