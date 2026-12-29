"""rowfix with and without the strong-evidence rule for small tables (trust=2 against no rule). Only tables that were used before; made-up mistakes, not a locked test.
py -3.14 src/rowfix_keep.py"""
import json
from concurrent.futures import ProcessPoolExecutor

import rowfix_test4 as T  # first: it also limits the math threads

import numpy as np

import rowfix as W
import rowfix_bench2 as B2
import rowfix_vs_mufu as M

BUILD_REF = "GSE46538"  # the rule was built on the 7 older tables and the test 4 tables compared with this one; the rest was only checked afterwards
TRUST = (0, 1, 1.5, 2, 2.5, 3)  # 0 = no rule; 2 was set before this comparison
OUT = T.B.ROOT / "output" / "rowfix_keep_2026-12-29.json"


def small(job):
    new, g, ref, what, samples, kinds, seed = job
    T.folder(T.D4 if new else T.OLD3)
    n0, X0 = B2.load(g)
    rid, R = B2.load(ref)
    X0, R = W.clean(X0), W.clean(R)
    at = set(rid)
    keep = [i for i, q in enumerate(n0) if q in at]
    rng = np.random.default_rng(seed)
    if samples:
        X0 = X0[:, np.sort(rng.choice(X0.shape[1], min(samples, X0.shape[1]), replace=False))]
    k = np.sort(np.argsort(-X0[keep].std(1))[:1000] if what == "most varying" else rng.choice(len(keep), 1000, replace=False))
    n, X, p, out = [n0[keep[i]] for i in k], X0[[keep[i] for i in k]], rng.permutation(len(rid)), {}
    for kind in kinds:
        rows, bad = T.damage(kind, n, rng)
        true = [n[i] for i in rows]
        r = W.repair(X[rows], bad, R[p], [rid[i] for i in p], sure=.8, trust=-1e9)
        fit, chance = r.get("fit", np.zeros(len(true))), r.get("chance", 0)
        out[kind] = [T.B.score([q if c == 0 or v > c * chance else None for q, v in zip(r["name"], fit)], true) for c in TRUST]
    return dict(group="build" if not new or ref == BUILD_REF else "check", table=g, rows=what, samples=samples, seed=seed, right_wrong=out)


def whole(job):
    g, p, ref, kind, seed = job
    T.folder(T.D4)
    true, X, bad = M.make(g, p, kind, seed)
    rid, R = B2.load(ref)
    a, b = [W.repair(X, bad, R, rid, symbol=B2.symbols(p), sure=.8, trust=t)["name"] for t in (-1e9, 2.)]
    return dict(table=g, kind=kind, same_names=a == b)


def run(q):
    return q[0](q[1])


if __name__ == "__main__":
    tables = [(0, g, r) for g, r in T.SM.G.TABLES.items()] + [(1, g, r) for g, p, r in T.fresh()]
    J = [(small, (*t, w, 0, T.SMALL, 8000 + 100 * i + s)) for i, t in enumerate(tables) for w in ("most varying", "by chance") for s in range(2)]
    # correct tables only, few samples, so that the evidence per row is weak
    J += [(small, (*t, w, m, ("none",), 20000 + 100 * i + 10 * m + s)) for i, t in enumerate(tables) for w in ("most varying", "by chance") for m in (4, 10) for s in range(3)]
    J += [(whole, (g, p, r, k, 5000 + i)) for i, (g, p, r) in enumerate(T.fresh()) if g in ("GSE35493", "GSE43378", "GSE137310") for k in ("none", "slip")]
    with ProcessPoolExecutor(4) as ex:
        R = list(ex.map(run, J))
    s, w = [q for q in R if "rows" in q], [q for q in R if "kind" in q]
    sums = []
    for grp in ("build", "check"):
        for rows in ("most varying", "by chance"):
            for name, m, K in (("mistakes", 0, T.FIX), ("correct table", 0, ("none",)), ("correct table", 4, ("none",)), ("correct table", 10, ("none",)), ("random order", 0, ("random",))):
                V = np.array([np.mean([q["right_wrong"][k] for k in K], 0) for q in s if q["group"] == grp and q["rows"] == rows and q["samples"] == m])
                sums.append(dict(group=grp, rows=rows, case=name, samples=m or "all", runs=len(V), right=V[:, :, 0].mean(0).round(4).tolist(), wrong=V[:, :, 1].mean(0).round(4).tolist(), worst_wrong=V[:, :, 1].max(0).round(4).tolist()))
                print(*[f"{k}={v}" for k, v in sums[-1].items()])
    print("whole tables with the same names:", sum(q["same_names"] for q in w), "of", len(w))
    OUT.write_text(json.dumps(dict(trust=TRUST, summary=sums, small=s, whole=w), indent=1, default=lambda v: v.item()), encoding="utf8")
