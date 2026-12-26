"""rowfix benchmark: known mistakes are put into copies of correct public tables, then every method tries to find the right name of every row.
py -3.14 src/rowfix_bench.py practice | test [workers]      Rules for the test: paper/rowfix_test_rules_2026-12-26.md"""
import gzip
import json
import os
import sys
import time
import warnings

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import rowfix as W
from rowfix_speed import full_speed

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
G = ROOT / "data/external/rowfix_geo"
REF = {"GPL570": "GSE7696", "GPL96": "GSE87823", "GPL10558": "GSE131837"}
PRACTICE = {"GSE5281": "GPL570", "GSE50161": "GPL570", "GSE100935": "GPL570"}
TEST = {"GSE134783": "GPL570", "GSE36245": "GPL570", "GSE117070": "GPL570", "GSE137905": "GPL570", "GSE9489": "GPL570", "GSE112825": "GPL570",
        "GSE19027": "GPL96", "GSE49355": "GPL96", "GSE37200": "GPL96", "GSE164883": "GPL10558", "GSE112943": "GPL10558"}
KINDS = ("none", "slip", "drops", "resort", "part", "hidden", "drift", "random")


def load(g):
    """names and values of a series matrix, in file order"""
    c = G / f"{g}.npz"
    if not c.exists():
        f = G / f"{g}_series_matrix.txt.gz"
        f = f if f.exists() else ROOT / f"data/external/trackA_{g.lower()}/{g}_series_matrix.txt.gz"
        ids, rows, on = [], [], False
        with gzip.open(f, "rt", encoding="utf8", errors="replace") as h:
            for l in h:
                if l.startswith("!series_matrix_table_begin"):
                    on = True
                    next(h)
                elif l.startswith("!series_matrix_table_end"):
                    break
                elif on:
                    q = l.rstrip("\n").split("\t")
                    ids.append(q[0].strip('"'))
                    rows.append([float(v) if v.strip('"') not in ("", "null", "NA", "NaN") else np.nan for v in q[1:]])
        V = np.array(rows, "f4")
        ok = np.isfinite(V).mean(1) > .5
        np.savez(c, ids=np.array(ids)[ok], V=V[ok])
    z = np.load(c)
    return [str(k) for k in z["ids"]], z["V"]


def damage(kind, n, rng):
    """n: right names in row order. Returns (kept rows, names as they would be published)"""
    N, rows, bad = len(n), np.arange(len(n)), list(n)

    def drop(bad, k):
        out = set(rng.choice(len(bad), k, replace=False).tolist())
        return [q for i, q in enumerate(bad) if i not in out]

    def cut(bad):
        c = np.sort(rng.choice(np.arange(500, len(bad) - 500), rng.integers(2, 6), replace=False))
        p = [list(bad[a:b]) for a, b in zip(np.r_[0, c], np.r_[c, len(bad)])]
        return [q for i in rng.permutation(len(p)) for q in p[i]]

    if kind == "slip":  # a few names lost at one place, everything below moves up
        a, k = rng.integers(int(.05 * N), int(.6 * N)), rng.integers(1, 4)
        bad = bad[:a] + bad[a + k:]
    if kind == "drops":  # names lost at many places
        bad = drop(bad, int(rng.integers(10, 60)))
    if kind in ("resort", "hidden", "drift"):  # names sorted in another way than the values, some names missing
        o = [q for q in W.orders(n).values() if np.mean([a == b for a, b in zip(q, n)]) < .5]
        bad = drop(o[rng.integers(len(o))], int(rng.integers(0, 80)))
    if kind == "hidden":  # the values are in no standard order: big pieces of the table have changed places
        rows = cut(rows)
    if kind == "drift":  # and many single rows (1 in 100) sit a little away from their place, as seen in a real case
        key = np.arange(N) + np.where(rng.random(N) < .01, rng.integers(-150, 151, N), 0.)
        rows = cut(np.argsort(key, kind="stable"))
    if kind == "random":  # the values are in random order: nobody can repair this from the order, the right answer is "no name"
        rows = rng.permutation(N)
    if kind == "part":  # one stretch turned within itself, the rest is right
        L = int(rng.uniform(.05, .3) * N)
        a, k = rng.integers(0, N - L), rng.integers(1, L)
        bad = bad[:a] + bad[a + k:a + L] + bad[a:a + k] + bad[a + L:]
    return np.array(rows)[:len(bad)], bad


def one_shift(x, ref, O):
    """a careful person: try every order with every single shift, take the best"""
    best, L = (-1, None), 1 << int(np.ceil(np.log2(2 * max(len(x), max(map(len, O.values()))))))
    F = np.fft.rfft(x, L)
    for o in O.values():
        c = np.fft.irfft(np.conj(F) * np.fft.rfft(np.array([ref.get(k, 0.) for k in o]), L), L)
        j = int(np.argmax(c))
        if c[j] > best[0]:
            best = (c[j], (o, j if j < L // 2 else j - L))
    o, d = best[1]
    return [o[i + d] if 0 <= i + d < len(o) else None for i in range(len(x))]


def by_window(x, ref, O, win=150):
    """each stretch of rows takes its own best order and shift"""
    best = {}
    for o in O.values():
        for a, j, c in W.shifts(x, np.array([ref.get(k, 0.) for k in o]), win, 1):
            if c > best.get(a, (-1,))[0]:
                best[a] = (c, o, j)
    out = [None] * len(x)
    for a, (_, o, j) in best.items():
        for i in range(win):
            if j + i < len(o):
                out[a + i] = o[j + i]
    return out


def by_value(X, R, names, rid, more):
    """no use of order. more=False: sort both by level. more=True: linear assignment on level, spread and skew inside level slices of 1,500"""
    from scipy.optimize import linear_sum_assignment
    at = {k: i for i, k in enumerate(rid)}
    n = [k for k in names if k in at]
    M = R[[at[k] for k in n]]
    f = lambda V: np.column_stack([W.nscore(q) for q in (V.mean(1), V.std(1), ((W.Z(V)) ** 3).mean(1))])
    a, b = f(X), f(M)
    i, j = np.argsort(a[:, 0]), np.argsort(b[:, 0])
    j = j[np.round(np.linspace(0, len(j) - 1, len(i))).astype(int)]
    out = [None] * len(X)
    for s in range(0, len(i), 1500):
        p, q = i[s:s + 1500], j[s:s + 1500]
        if more:
            r, c = linear_sum_assignment((a[p, None] - b[None, q]) ** 2 @ np.array([1., .5, .2]))
            p, q = p[r], q[c]
        for u, v in zip(p, q):
            out[u] = n[v]
    return out


def score(got, true):
    """share of rows with the right name, share with a wrong name"""
    r = np.array([g == t for g, t in zip(got, true)])
    s = np.array([g is not None for g in got])
    return [float(r.mean()), float((s & ~r).mean())]


def helped(a):
    """matching without any order, with help that a real user would not have: only 1,000 variable rows, the same probes on both sides;
    the seeded method also gets 1,500 right anchors. Every method also sees the level. Chance is 0.001."""
    g, seed = a
    full_speed()
    import ot
    from scipy.optimize import linear_sum_assignment, quadratic_assignment
    rng = np.random.default_rng(seed)
    n, X = load(g)
    rid, R = load(REF[(PRACTICE | TEST)[g]])
    X, R = W.clean(X), W.clean(R)
    at = {k: i for i, k in enumerate(rid)}
    both = [(i, at[k]) for i, k in enumerate(n) if k in at]
    A, B = X[[i for i, _ in both]], R[[j for _, j in both]]
    pick = rng.permutation(np.argsort(-(W.nscore(A.std(1)) + W.nscore(B.std(1))))[:5000])
    s, seeds, p = pick[:1000], pick[1000:2500], rng.permutation(1000)
    cor = lambda V, i, j: W.Z(V[i]) @ W.Z(V[j]).T / V.shape[1]
    Ca, Cb = cor(A, s, s).astype(float), cor(B, s[p], s[p]).astype(float)
    xa, xb = W.nscore(A.mean(1))[s], W.nscore(B.mean(1))[s[p]]
    right = lambda q: float((p[q] == np.arange(1000)).mean())
    lev, u = -(xa[:, None] - xb[None]) ** 2, np.ones(1000) / 1000
    out = {"level only": right(linear_sum_assignment(-lev)[1])}
    start = ot.sinkhorn(u, u, -lev, .2, numItermax=2000) * 1000
    out["graph matching (FAQ)"] = right(quadratic_assignment(Ca, Cb, options=dict(maximize=True, P0=start))["col_ind"])
    T = ot.gromov.fused_gromov_wasserstein(-lev / 4, 1 - Ca, 1 - Cb, u, u, alpha=.5, max_iter=200)
    out["optimal transport (fused Gromov-Wasserstein)"] = right(linear_sum_assignment(-T)[1])
    Pa, Pb = W.Z(cor(A, s, seeds)), W.Z(cor(B, s[p], seeds))
    out["seeded matching"] = right(linear_sum_assignment(-(Pa @ Pb.T / 1500 + .1 * lev))[1])
    return g, out


def run(a):
    g, kind, seed = a
    full_speed()
    rng, t0 = np.random.default_rng(seed), time.time()
    n, X = load(g)
    rid, R = load(REF[(PRACTICE | TEST)[g]])
    rows, bad = damage(kind, n, rng)
    X, true = X[rows], [n[i] for i in rows]
    Xc, Rc = W.clean(X), W.clean(R)
    x, y = W.nscore(Xc.mean(1)), W.nscore(Rc.mean(1))
    ref, O = dict(zip(rid, y)), W.orders(bad)
    try:
        r = W.repair(X, bad, R, rid)
    except Exception as e:  # a crash counts as no names
        print("CRASH", g, kind, repr(e))
        r = dict(first=[None] * len(X), name=[None] * len(X), evidence=np.nan, agree=np.nan, shifts=[])
    out = {"nothing": score(bad, true), "sort by level": score(by_value(Xc, Rc, bad, rid, False), true), "assignment": score(by_value(Xc, Rc, bad, rid, True), true),
           "one shift": score(one_shift(x, ref, O), true), "window by window": score(by_window(x, ref, O), true), "rowfix, level only": score(r["first"], true), "rowfix": score(r["name"], true)}
    return dict(table=g, kind=kind, rows=len(X), seed=seed, seconds=round(time.time() - t0), evidence=float(r["evidence"]), agree=r["agree"], shifts=len(r["shifts"]), right_wrong=out)


if __name__ == "__main__":
    mode, workers = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5
    T, base = (PRACTICE, 9_100_000) if mode == "practice" else (TEST, 9_200_000)
    jobs = [(g, k, base + 100 * i + j) for i, g in enumerate(T) for j, k in enumerate(KINDS)]
    for p in sorted(set(T.values())):
        print("correct table", REF[p], load(REF[p])[1].shape)
    for g in T:
        n, X = load(g)
        print(g, X.shape, "names also in the correct table", np.mean(np.isin(n, load(REF[T[g]])[0])).round(3), flush=True)
    res = []
    with ProcessPoolExecutor(workers) as ex:
        h = [ex.submit(helped, (g, base + 50 + i)) for i, g in enumerate(T)]
        for r in ex.map(run, jobs):
            res.append(r)
            print(f"{r['table']:<10}{r['kind']:<9}{r['seconds']:>4}s evidence {r['evidence']:.2f} |", " | ".join(f"{k} {v[0]:.3f}/{v[1]:.3f}" for k, v in r["right_wrong"].items()), flush=True)
        h = dict(q.result() for q in h)
    print("without order, with help:", json.dumps(h, indent=0))
    (ROOT / f"output/rowfix_{mode}_2026-12-26.json").write_text(json.dumps(dict(simulated_mistakes=True, runs=res, without_order_with_help=h), indent=1))
