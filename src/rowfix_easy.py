"""rowfix after the repairs made since locked test 5, against the versions of test 5 and test 4. Only tables that were used before (tests 4 and 5); made-up mistakes, not a locked test.
py -3.14 src/rowfix_easy.py small|sorted1|sorted2|sorted3|sorted4|other   (parts of a few minutes)"""
import json
import subprocess
import sys
import types
from concurrent.futures import ProcessPoolExecutor

import rowfix_test5 as V  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench2 as B2
import rowfix_vs_mufu as M

T = V.T
OLD = {"test 5": "290aba8", "test 4": "3ff54e5"}
OUT = T.ROOT / "output" / "rowfix_easy_2026-12-30.json"


def version(commit):
    T.BEFORE = commit
    return T.before()


def tables():
    T.LIST = V.OLD_LIST
    a = [(T.D4, *q) for q in T.fresh()]
    T.LIST = V.LIST
    return a + [(V.D5, *q) for q in T.fresh()]


def small(job):
    d, g, p, ref, what, seed = job
    T.folder(d)
    tools = {"now": W} | {k: version(c) for k, c in OLD.items()}
    n0, X0 = B2.load(g)
    rid, R = B2.load(ref)
    X0, R = W.clean(X0), W.clean(R)
    at, rng, out = set(rid), np.random.default_rng(seed), []
    keep = [i for i, q in enumerate(n0) if q in at]
    k = np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))
    n, X, p = [n0[keep[i]] for i in k], X0[[keep[i] for i in k]], rng.permutation(len(rid))
    for kind in T.SMALL:
        rows, bad = T.damage(kind, n, rng)
        true = [n[i] for i in rows]
        out.append(dict(kind=kind, **{m: T.B.score(t.repair(X[rows], bad, R[p], [rid[i] for i in p], sure=.8)["name"], true) for m, t in tools.items()}))
    return [dict(table=g, rows=what, **q) for q in out]


def whole(job):
    d, g, p, ref, kind, seed = job
    T.folder(d)
    tools = {"now": W, "test 5": version(OLD["test 5"])}
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref)
    sym = B2.symbols(p)
    f = lambda R, ids: {m: T.B.score(t.repair(X, bad, R, ids, symbol=sym, sure=.8)["name"], true) for m, t in tools.items()}
    out = [dict(table=g, rows="whole", kind=kind, **f(R, rid))]
    if kind == "symbol":
        o = sorted(range(len(true)), key=lambda i: true[i])
        out.append(dict(table=g, rows="whole", kind="symbol, exact copy", **f(W.clean(X)[o], [true[i] for i in o])))
    return out


if __name__ == "__main__":
    part, L = sys.argv[1], tables()
    if part == "small":
        J, f = [(*t, w, 61000 + 100 * i) for i, t in enumerate(L) for w in ("most varying", "by chance")], small
    elif part == "other":
        J, f = [(*t, k, 62000 + 100 * i) for i, t in enumerate(L) if i % 4 == 0 for k in ("none", "hidden", "random")], whole
    else:
        J, f = [(*t, "symbol", 63000 + 100 * i) for i, t in enumerate(L) if i % 4 == int(part[-1]) - 1], whole
    with ProcessPoolExecutor(4) as ex:
        rows = [q for r in ex.map(f, J) for q in r]
    done = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else dict(versions=OLD)
    done[part] = rows
    OUT.write_text(json.dumps(done, indent=1), encoding="utf8")
    for w in dict.fromkeys(q["rows"] for q in rows):
        for k in dict.fromkeys(q["kind"] for q in rows):
            A = [q for q in rows if q["rows"] == w and q["kind"] == k]
            print(w, k, len(A), *[f"{m}: {100 * np.mean([q[m][0] for q in A]):.1f}/{100 * np.mean([q[m][1] for q in A]):.2f} (worst {100 * max(q[m][1] for q in A):.1f}) |" for m in ("now", *OLD) if m in A[0]])
