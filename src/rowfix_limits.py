"""When can the place of a stretch of rows be found? Checks the theorems of paper/rowfix_math_2026-12-28.md.
Model: x = r y[place + i] + sqrt(1 - r^2) noise, y standard normal, the place is one of M candidates. s = 1/sqrt(1 - r^2), information per row I = ln s.
py -3.14 src/rowfix_limits.py sim | real"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import rowfix_bench as B

import numpy as np

import rowfix as W

LS = (2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 50, 64, 80, 100, 150, 200)
sq = lambda r: 1 / np.sqrt(1 - r * r)
upper = lambda r, L, M: min(1., .5 * (M - 1) * sq(r) ** (-L / 2))              # theorem 1, any set of orders
upper_shift = lambda r, L, M: min(1., .5 * (M - 1) * ((1 + sq(r)) / 2) ** -L)  # theorem 1, shifts of one order
lower = lambda r, L, M: max(0., 1 - (L * np.log(sq(r)) + np.log(2)) / np.log(M))  # theorem 2, any method


def find(x, y, starts, at, r, L):
    """best place (most likely one) of the windows x[at : at + L] among all windows of y that begin at starts"""
    V = np.lib.stride_tricks.sliding_window_view(y, L)
    X = np.lib.stride_tricks.sliding_window_view(x, L)[at].astype("f4")
    best, arg = np.full(len(at), -np.inf, "f4"), np.zeros(len(at), int)
    for a in range(0, len(starts), 40000):
        k = starts[a:a + 40000]
        Y = V[k].astype("f4")
        S = r * (X @ Y.T) - (r * r / 2) * (Y ** 2).sum(1)
        j = S.argmax(1)
        v = S[np.arange(len(at)), j]
        up = v > best
        best[up], arg[up] = v[up], k[j[up]]
    return arg


def sim():
    rng, out = np.random.default_rng(20261228), []
    for r in (.5, .7, .8, .9, .95):
        for M in (1000, 20000):
            for L in LS:
                e = []
                for _ in range(10):
                    y = rng.standard_normal(M + L - 1)
                    x = r * y + np.sqrt(1 - r * r) * rng.standard_normal(len(y))
                    at = rng.integers(0, M, 200)
                    e.append(np.mean(find(x, y, np.arange(M), at, r, L) != at))
                q = dict(r=r, M=M, L=L, error=float(np.mean(e)), lower=lower(r, L, M), upper_shift=upper_shift(r, L, M), upper=upper(r, L, M))
                out.append(q)
                if q["error"] == 0 and q["upper_shift"] < 1e-3:
                    break
    return out


def slip():
    """theorem 3: one row next to a slip, two possible names, best choice"""
    rng, out = np.random.default_rng(5), []
    for r in (.5, .7, .8, .9, .95):
        y, w = rng.standard_normal((2, 2_000_000))
        x = r * y + np.sqrt(1 - r * r) * rng.standard_normal(len(y))
        out.append(dict(r=r, error=float(np.mean((x - r * y) ** 2 > (x - r * w) ** 2)), formula=float(.5 - np.arctan(r / np.sqrt(2 * (1 - r * r))) / np.pi)))
    return out


def real(a):
    out = []
    for g, p in [a]:
        n, X = B.load(g)
        rid, R = B.load(B.REF[p])
        ref = dict(zip(rid, W.nscore(W.clean(R).mean(1))))
        keep = [i for i, k in enumerate(n) if k in ref]
        x, names = W.nscore(W.clean(X).mean(1)[keep]), [n[i] for i in keep]
        O, seen = [], set()
        for o in W.orders(names).values():
            if tuple(o) not in seen:
                seen.add(tuple(o))
                O.append(list(o))
        O = [names] + [o for o in O if o != names]
        num = {k: i for i, k in enumerate(names)}
        ids = np.concatenate([[num[k] for k in o] for o in O])
        yy = W.nscore(np.array([ref[k] for k in names]))
        r, N = float(np.corrcoef(x, yy)[0, 1]), len(names)
        rng = np.random.default_rng(7)
        mix = rng.permutation(N)
        for what, xx, y1 in (("real order", x, yy), ("same rows, shuffled", x[mix], yy[mix])):
            y = y1[ids]
            for L in (8, 12, 16, 24, 32, 50, 100, 150, 300, 600):
                starts = np.concatenate([np.arange(i * N, (i + 1) * N - L + 1) for i in range(len(O))])
                at = rng.integers(0, N - L, 200)
                f = find(xx, y, starts, at, r, L)
                err = np.mean([(ids[a:a + L] != ids[b:b + L]).any() for a, b in zip(at, f)])
                M = len(starts)
                out.append(dict(table=g, what=what, r=r, orders=len(O), M=M, L=L, error=float(err), lower=lower(r, L, M), upper=upper(r, L, M)))
                if err == 0:
                    break
    return out


if __name__ == "__main__":
    res = dict(places=sim(), slip=slip()) if sys.argv[1] == "sim" else dict(practice_tables=True, places=[q for v in ProcessPoolExecutor(3).map(real, B.PRACTICE.items()) for q in v])
    for k, v in res.items():
        if isinstance(v, list):
            for q in v:
                print(k, {a: round(b, 4) if isinstance(b, float) else b for a, b in q.items()})
    (B.ROOT / f"output/rowfix_limits_{sys.argv[1]}_2026-12-28.json").write_text(json.dumps(res, indent=1))
