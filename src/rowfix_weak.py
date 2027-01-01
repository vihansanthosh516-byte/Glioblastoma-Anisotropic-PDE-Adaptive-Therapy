"""rowfix before and after the change for tables with weak levels (the learned weights stay near the level clue). Only tables that were used before; made-up mistakes, not a locked test.
py -3.14 src/rowfix_weak.py"""
import json
from concurrent.futures import ProcessPoolExecutor

import rowfix_test4 as T  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench2 as B2
import rowfix_vs_mufu as M

T.SM.BEFORE = "a12f8b0"  # last commit without the change
BUILD_REF = "GSE46538"  # built on the 7 older tables and the test 4 tables compared with this one; the rest was only checked afterwards
OUT = T.B.ROOT / "output" / "rowfix_weak_2026-12-29.json"


def small(job):
    new, g, ref, what, seed, shuffles = job
    T.folder(T.D4 if new else T.OLD3)
    old = T.SM.before()
    n0, X0 = B2.load(g)
    rid, R = B2.load(ref)
    X0, R = W.clean(X0), W.clean(R)
    at = set(rid)
    keep = [i for i, q in enumerate(n0) if q in at]
    rng = np.random.default_rng(seed)
    k = np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))
    n, X, p, out = [n0[keep[i]] for i in k], X0[[keep[i] for i in k]], rng.permutation(len(rid)), []
    for kind in T.SMALL[:-1] + ("random",) * shuffles:
        rows, bad = T.damage(kind, n, rng)
        true = [n[i] for i in rows]
        a, b = [T.B.score(m.repair(X[rows], bad, R[p], [rid[i] for i in p], sure=.8)["name"], true) for m in (old, W)]
        out.append(dict(kind=kind, before=a, now=b))
    return dict(group="build" if not new or ref == BUILD_REF else "check", table=g, rows=what, seed=seed, runs=out)


def whole(job):
    g, p, ref, kind, seed = job
    T.folder(T.D4)
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref)
    a, b = [m.repair(X, bad, R, rid, symbol=B2.symbols(p), sure=.8)["name"] for m in (T.SM.before(), W)]
    return dict(table=g, kind=kind, same_names=a == b, before=T.B.score(a, true), now=T.B.score(b, true))


def run(q):
    return q[0](q[1])


if __name__ == "__main__":
    tables = [(0, g, r) for g, r in T.SM.G.TABLES.items()] + [(1, g, r) for g, p, r in T.fresh()]
    # seeds that were not used while the change was built
    J = [(small, (*t, w, 31000 + 100 * i + s, 5)) for i, t in enumerate(tables) for w, m in (("most varying", 2), ("by chance", 1)) for s in range(m)]
    J += [(whole, (g, p, r, k, 6000 + i)) for i, (g, p, r) in enumerate(T.fresh()) if g in ("GSE35493", "GSE43378", "GSE104291", "GSE40904") for k in ("none", "slip")]
    with ProcessPoolExecutor(4) as ex:
        A = list(ex.map(run, J))
    s, w = [q for q in A if "rows" in q], [q for q in A if "rows" not in q]
    sums = []
    for grp in ("build", "check"):
        for rows in ("most varying", "by chance"):
            for kind in T.SMALL:
                v = {m: np.array([r[m] for q in s if q["group"] == grp and q["rows"] == rows for r in q["runs"] if r["kind"] == kind]) for m in ("before", "now")}
                sums.append(dict(group=grp, rows=rows, kind=kind, runs=len(v["now"]), **{m: dict(right=a[:, 0].mean().round(4), wrong=a[:, 1].mean().round(4), worst_wrong=a[:, 1].max().round(4)) for m, a in v.items()}))
                print(grp, rows, kind, len(v["now"]), *[f"{m}: {100 * a[:, 0].mean():.1f}/{100 * a[:, 1].mean():.2f} worst {100 * a[:, 1].max():.1f} |" for m, a in v.items()])
    for q in w:
        print("whole", *q.values())
    OUT.write_text(json.dumps(dict(before=T.SM.BEFORE, pull=W.PULL, summary=sums, small=s, whole=w), indent=1, default=lambda v: v.item()), encoding="utf8")
