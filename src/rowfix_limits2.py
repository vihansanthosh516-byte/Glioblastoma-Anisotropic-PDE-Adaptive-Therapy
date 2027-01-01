"""Limits of repair when neighboring rows depend on each other. Checks theorems 5 and 6 of paper/rowfix_math2_2026-12-28.md.
py -3.14 src/rowfix_limits2.py path | cause   (cause needs the practice tables in data/external/rowfix_geo)"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numba as nb
import numpy as np
from scipy.stats import norm

import rowfix as W
import rowfix_bench as B

nj = nb.njit(cache=False)


# ---------- theorem 5: one stretch, values y and true place given ----------
def scan(X, Y1, use, yo, st, L):
    """X: windows of x, Y1: their true r y, use: list of (mean of the noise, its variance per window).
    Returns the place found by least squares, the place found by correlation, and one bound of theorem 5 per entry of use."""
    V, n = np.lib.stride_tricks.sliding_window_view(yo, L), len(X)
    best, arg = np.full((2, n), -np.inf), np.zeros((2, n), int)
    tot = np.zeros((len(use), n))
    for i in range(0, len(st), 10000):
        k = st[i:i + 10000]
        Y = V[k]
        s, q = Y.sum(1)[:, None], (Y ** 2).sum(1)[:, None]
        p = Y @ X.T
        fit = 2 * p - q                                                                  # least squares, up to a constant
        cor = (L * p - s * X.sum(1)) / np.sqrt((L * q - s * s) * (L * (X ** 2).sum(1) - X.sum(1) ** 2))
        for j, z in enumerate((fit, cor)):
            w = z.argmax(0)
            v = z[w, np.arange(n)]
            up = v > best[j]
            best[j, up], arg[j, up] = v[up], k[w[up]]
        D = (Y1 ** 2).sum(1) - 2 * (Y @ Y1.T) + q                                        # |d|^2 for d = r y_true - r y_other
        ok = D > 1e-9
        D = np.where(ok, D, 1)
        for j, (m, v) in enumerate(use):
            c = (Y1 * m).sum(1) - Y @ m.T
            tot[j] += (norm.sf((D + 2 * c) / (2 * np.sqrt(v * D))) * ok).sum(0)
    return arg[0], arg[1], np.minimum(tot, 1)


def table(g):
    n, X = B.load(g)
    rid, R = B.load("GSE7696")
    ref = dict(zip(rid, W.nscore(W.clean(R).mean(1))))
    keep = [i for i, k in enumerate(n) if k in ref]
    x, names = W.nscore(W.clean(X).mean(1)[keep]), [n[i] for i in keep]
    O = [names]
    for o in W.orders(names).values():
        if all(o != q for q in O):
            O.append(list(o))
    num = {k: i for i, k in enumerate(names)}
    return x, W.nscore(np.array([ref[k] for k in names])), np.concatenate([[num[k] for k in o] for o in O]), len(O)


def cause(g):
    x, y, ids, nO = table(g)
    N, r = len(x), float(np.corrcoef(x, y)[0, 1])
    yo, e, out = r * y[ids], x - r * y, []
    # global curve of x against y (mean of x in 100 level groups): is a bent curve enough to explain the errors?
    grp = np.argsort(np.argsort(y)) * 100 // N
    curve = (np.bincount(grp, x) / np.bincount(grp))[grp] - r * y
    for L in (50, 100, 300):
        st = np.concatenate([np.arange(i * N, (i + 1) * N - L + 1) for i in range(nO)])
        at = np.random.default_rng(L).integers(0, N - L, 200)
        w = at[:, None] + np.arange(L)
        X, Y, E, C = x[w], y[w], e[w], curve[w]
        line = [np.polyfit(u, v, 1) for u, v in zip(Y, X)]
        slope = np.array([q[0] for q in line])
        G = np.array([q[1] + (q[0] - r) * u for q, u in zip(line, Y)])
        use = ((0 * E, np.full(200, 1 - r * r)), (0 * E, E.var(1)), (C, (E - C).var(1)),
               (0 * E + E.mean(1)[:, None], E.var(1)), (G, (E - G).var(1) * L / (L - 2)))
        f1, f2, bd = scan(X, r * Y, use, yo, st, L)
        miss = lambda f: np.array([(ids[b:b + L] != ids[a:a + L]).any() for a, b in zip(at, f)], float)
        T = np.column_stack([miss(f1), slope, miss(f2), bd.T])
        low = T[:, 1] <= np.quantile(T[:, 1], .25)
        out.append(dict(table=g, r=r, L=L, places=len(st), error=float(T[:, 0].mean()), error_free_line=float(T[:, 2].mean()), slope_quantiles_5_50_95=np.quantile(T[:, 1], [.05, .5, .95]).tolist(),
                        errors=int(T[:, 0].sum()), errors_in_flattest_quarter=int(T[low, 0].sum()),
                        **dict(zip(("bound_same_noise_everywhere", "bound_own_noise_size", "bound_bent_curve", "bound_own_offset", "bound_own_line"), T[:, 3:].mean(0).tolist()))))
    return out


# ---------- theorem 6: the whole path with slips, noise may depend on neighbors ----------
@nj
def viterbi(D, v, k):
    n, M = D.shape
    s, back = -D[0] / (2 * v), np.empty((n, M), np.int64)
    for i in range(1, n):
        j = s.argmax()
        for b in range(M):
            back[i, b] = b if s[b] >= s[j] - k else j
        s = np.maximum(s, s[j] - k) - D[i] / (2 * v)
    p = np.empty(n, np.int64)
    p[-1] = s.argmax()
    for i in range(n - 1, 0, -1):
        p[i - 1] = back[i, p[i]]
    return p


@nj
def path_bound(w, a, k):
    """w[i, b]: weight of row i if named by state b; a: true states. Upper bound of P(row i gets a wrong state)."""
    n, M = w.shape
    z = np.exp(-k / 2)

    def sweep(w, a):
        F = np.zeros((n, M))
        for i in range(n):
            free = 1. if i and a[i] != a[i - 1] else 0.
            tot = F[i - 1].sum() if i else 0.
            for b in range(M):
                if b == a[i]:
                    continue
                if i == 0:
                    F[i, b] = w[i, b]
                    continue
                enter = 1. if b == a[i - 1] else z
                F[i, b] = w[i, b] * (enter + F[i - 1, b] + z * (tot - F[i - 1, b])) * (1 / z if free else 1.)
        return F

    f, g = sweep(w, a), sweep(w[::-1], a[::-1])[::-1]
    out = np.zeros(n)
    for i in range(n):
        for b in range(M):
            if b != a[i]:
                out[i] += f[i, b] * g[i, b] / w[i, b]
    return np.minimum(out, 1)


def path(c):
    r, phi, k = c
    rng, n, M, T = np.random.default_rng(3), 600, 200, 400
    y = rng.standard_normal(n + M)
    a = np.repeat([20, 21, 150, 149, 90], [200, 100, 100, 50, 150])      # true shift of each row, 4 slips
    Y = r * np.lib.stride_tricks.sliding_window_view(y, M)[:n]
    lam = (1 - r * r) * (1 + phi) / (1 - phi)                              # largest eigenvalue of the noise is below this
    t = Y[np.arange(n), a]
    bd = path_bound(np.exp(-(Y - t[:, None]) ** 2 / (8 * lam)), a, k)
    wrong = np.zeros(n)
    for _ in range(T):
        z = rng.standard_normal(n)
        for i in range(1, n):
            z[i] = phi * z[i - 1] + np.sqrt(1 - phi * phi) * z[i]
        x = t + np.sqrt(1 - r * r) * z
        wrong += viterbi((x[:, None] - Y) ** 2, lam, k) != a
    wrong /= T
    se = np.sqrt(np.maximum(bd * (1 - bd), 0) / T)
    return dict(r=r, neighbor_correlation=phi, jump_cost=k, wrong_rows=float(wrong.sum()), bound=float(bd.sum()), rows=n, rows_above_bound_3se=int((wrong > bd + 3 * se + 1e-12).sum()))


if __name__ == "__main__":
    if sys.argv[1] == "path":
        with ProcessPoolExecutor(3) as ex:
            res = list(ex.map(path, [(r, p, k) for r in (.8, .9, .95) for p in (0., .3, .6) for k in (12., 20.)]))
    else:
        with ProcessPoolExecutor(3) as ex:
            res = [q for v in ex.map(cause, ("GSE5281", "GSE50161", "GSE100935")) for q in v]
    for q in res:
        print({a: round(b, 4) if isinstance(b, float) else b for a, b in q.items()})
    (B.ROOT / f"output/rowfix_limits2_{sys.argv[1]}_2026-12-28.json").write_text(json.dumps(res, indent=1))
