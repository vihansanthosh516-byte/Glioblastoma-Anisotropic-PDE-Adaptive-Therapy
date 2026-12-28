"""MuFu (Tu et al. 2004, BMC Genomics 5:64) rebuilt from the text of the paper, on the PRACTICE tables of rowfix_bench2. Our copy, not the original program.
A practice check, not a locked test. Choices below were fixed before the first run.   py -3.14 src/rowfix_vs_mufu.py mufu | rowfix [workers]
The paper gives no numbers for "outlier" and "close to the mean": here outlier = more than 3.09 SD (p < .001, one side), close = less than 2.5 SD."""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import rowfix_bench as B
import rowfix_bench2 as B2
from rowfix_speed import full_speed

import numpy as np

import rowfix as W

FAR, CLOSE, PAIRS = 3.09, 2.5, 4
PLATE = ("plates swapped and turned", "plate skipped")  # the mistakes MuFu was made for
JOBS = [(g, p, k, 9_300_000 + 100 * i + j) for i, (g, p) in enumerate(B.PRACTICE.items()) for j, k in enumerate(B2.KINDS + PLATE)]


def make(g, p, kind, seed):
    rng = np.random.default_rng(seed)
    n, X = B2.load(g)
    if kind not in PLATE:
        rows, bad = B2.damage(kind, n, B2.symbols(p), rng)
        return [n[i] for i in rows], X[rows], bad
    P = [n[i:i + 384] for i in range(0, len(n), 384)]
    c = rng.choice(len(P) - 1, 6, replace=False)
    if kind == PLATE[1]:
        del P[c[0]]
        bad = [k for q in P for k in q]
        return n[:len(bad)], X[:len(bad)], bad
    for a, b in (c[:2], c[2:4]):
        P[a], P[b] = P[b], P[a]
    for a in c[4:]:
        P[a] = P[a][::-1]
    return n, X, [k for q in P for k in q]


def cor(A, C):
    """Pearson correlation of every row of A with every row of C"""
    f = lambda M: (M - M.mean(1, keepdims=True)) / np.maximum(np.linalg.norm(M - M.mean(1, keepdims=True), axis=1, keepdims=True), 1e-9)
    return f(A) @ f(C).T


def plates(v, size):
    n = -(-len(v) // size) * size
    return np.r_[v, np.full(n - len(v), v.mean())].reshape(-1, size)


def distances(X, R, names, at, size):
    """distance matrices D and D' (turned plate) for the pairs of arrays. Rows: plates of the table; columns: plates of names"""
    i = np.array([at.get(k, -1) for k in names])
    D, T = [], []
    for a, b in zip(np.linspace(0, X.shape[1] - 1, PAIRS).astype(int), np.linspace(0, R.shape[1] - 1, PAIRS).astype(int)):
        r = np.where(i >= 0, R[i, b], np.nan)
        r = np.where(np.isnan(r), np.nanmean(r), r)
        A, C = plates(X[:, a], size), plates(r, size)
        m = min(len(A), len(C))
        D.append(1 - cor(A[:m], C[:m]))
        T.append(1 - cor(A[:m, ::-1], C[:m]))
    return np.array(D), np.array(T)


def by_paper(D, T):
    """for each plate: (plate, turned) or None = flagged without a repair"""
    N, out, off = D.shape[1], {}, ~np.eye(D.shape[1], dtype=bool)
    rank = lambda M: (M < np.diagonal(M, axis1=1, axis2=2)[:, :, None]).sum(2) + 1
    d, t, Rk, Rt = np.diagonal(D, axis1=1, axis2=2), np.diagonal(T, axis1=1, axis2=2), rank(D), rank(T)
    st = lambda q: (q.mean(1), np.maximum(q.std(1), 1e-9))
    (dm, ds), (tm, ts), (xm, xs) = st(d), st(t), st(D[:, off])
    top = max(1, .05 * N)
    ok = lambda same, mean, sd, other, om, os: (abs(same - mean) < CLOSE * sd).all() and (abs(same - om) > FAR * os).all()
    for x in range(N):
        if not (Rk[:, x] > top).all():  # the flag must agree in all comparisons
            out[x] = (x, False)
            continue
        out[x] = None
        if (Rt[:, x] <= top).all() and (t[:, x] < d[:, x]).all() and ok(t[:, x], dm, ds, None, tm, ts) and ok(d[:, x], tm, ts, None, dm, ds):
            out[x] = (x, True)
            continue
        y = int(D[:, x].mean(0).argmin())
        if y != x and (D[:, x, y] < d[:, x]).all() and ok(D[:, x, y], dm, ds, None, xm, xs) and ok(d[:, x], xm, xs, None, dm, ds):
            out[x] = (y, False)
    return out


def helped(D, T):
    """more generous than the paper: no need that most plates are right. A pair counts when each is the best match of the other in all comparisons"""
    N, out = D.shape[1], {}
    for x in range(N):
        out[x] = None
        for M, turned in ((D, False), (T, True)):
            y = M[:, x].argmin(1)
            if (y == y[0]).all() and (M[:, :, y[0]].argmin(1) == x).all() and (M[:, x, y[0]] < (T if M is D else D)[:, x].min(1)).all():
                out[x] = (int(y[0]), turned)
    return out


def mufu(X, R, names, at, rule):
    """384 plates first, then 96 for the plates that were flagged without a repair"""
    out, todo = [None] * len(X), np.ones(len(X), bool)
    for size in (384, 96):
        for x, v in rule(*distances(X, R, names, at, size)).items():
            for i in range(size):
                r = x * size + i
                if v is None or r >= len(X) or not todo[r]:
                    continue
                k = v[0] * size + (size - 1 - i if v[1] else i)
                out[r] = names[k] if k < len(names) else None
        for x in range(0, len(X), size):  # a plate is done as a whole
            if any(q is not None for q in out[x:x + size]):
                todo[x:x + size] = False
    return out


def score(names, true, bad):
    moved = [i for i, (a, b) in enumerate(zip(bad, true)) if a != b]
    return dict(all=B.score(names, true), moved=B.score([names[i] for i in moved], [true[i] for i in moved]) if moved else None, n_moved=len(moved))


def run(a):
    job, tool = a
    g, p, kind, seed = job
    true, X, bad = make(*job)
    rid, R = B2.load(B2.REF[p])
    at, t0 = {k: i for i, k in enumerate(rid)}, time.time()
    if tool == "rowfix":
        full_speed()
        res = {"rowfix": W.repair(X, bad, R, rid, symbol=B2.symbols(p), sure=.8)["name"]}
    else:
        Xc, Rc = W.clean(X), W.clean(R)
        res = {"MuFu, as in the paper": mufu(Xc, Rc, bad, at, by_paper), "MuFu, generous rule": mufu(Xc, Rc, bad, at, helped)}
        best = []  # the most help: also try plates made from every name order that rowfix knows, keep the one with most repaired rows
        for o in (W.orders(bad) | W.by_symbol(bad, B2.symbols(p))).values():
            q = mufu(Xc, Rc, list(o), at, helped)
            best.append((sum(k is not None for k in q), len(best), q))
        res["MuFu, generous rule and all name orders"] = max(best)[2]
    return dict(table=g, kind=kind, seed=seed, rows=len(X), seconds=round(time.time() - t0), right_wrong={k: score(v, true, bad) for k, v in res.items()})


if __name__ == "__main__":
    tool, workers = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4
    jobs = [(j, tool) for j in JOBS if tool == "mufu" or j[2] in PLATE]
    with ProcessPoolExecutor(workers) as ex:
        res = []
        for q in ex.map(run, jobs):
            res.append(q)
            print(q["table"], q["kind"], f"{q['seconds']}s |", " | ".join(f"{k}: " + " ".join("-" if v is None else f"{v[0]:.3f}/{v[1]:.3f}" for v in (s["all"], s["moved"])) for k, s in q["right_wrong"].items()), flush=True)
    (B.ROOT / f"output/rowfix_vs_mufu_{tool}_2026-12-28.json").write_text(json.dumps(dict(simulated_mistakes=True, practice_tables=True, runs=res), indent=1))
