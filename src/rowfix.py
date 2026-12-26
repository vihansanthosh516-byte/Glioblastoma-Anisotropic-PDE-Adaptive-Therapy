"""rowfix: find and repair gene or probe names that sit on the wrong rows of an expression table. No raw files needed.
Input: the table, its names, and one correct table from the same platform (any lab). The input is never changed; output is a name and a confidence for each row.
1. Each stretch of rows is searched in several name orders by the usual level of the probes (cross-correlation). This gives the possible shifts.
2. A hidden Markov model walks down the table. Its state is (name order, shift). Small slips are cheap, far jumps are dear, and "no name" is allowed.
3. Rows that are sure after a first pass become anchors. The evidence for "this row is this probe" is then learned from the table itself (logistic regression on right pairs
   against shifted pairs): level, spread, and how the row correlates with the anchors compared with the correct table. Second pass with that evidence.
4. Rows below the wanted confidence get no name."""
import re

import numpy as np
from scipy.stats import norm

Z = lambda a, ax=-1: (a - a.mean(ax, keepdims=True)) / (a.std(ax, keepdims=True) + 1e-9)
nscore = lambda m: norm.ppf((np.argsort(np.argsort(m)) + .5) / len(m))


def clean(V):
    """log scale, no missing values"""
    V = np.array(V, "f4")
    if np.nanpercentile(V[:: max(1, len(V) // 5000)], 99) > 50:
        V = np.log2(np.maximum(V, 1))
    if np.isnan(V).any():
        V = np.where(np.isnan(V), np.nan_to_num(np.nanmean(V, 1))[:, None], V)
    return V


def orders(names):
    """name orders seen in practice: as in the correct table, text sort, text sort without upper/lower case, number sort"""
    n = [str(k) for k in names]
    first = lambda k: re.match(r"\d+", k)
    num = lambda k: (0, int(first(k).group()), k) if first(k) else (1, 0, k)
    out = {"reference": n, "text": sorted(n), "nocase": sorted(n, key=str.lower), "number": sorted(n, key=num)}
    keep = {}
    for k, o in out.items():
        if not any(o == q for q in keep.values()):
            keep[k] = o
    return keep


def shifts(x, r, win):
    """for stretches of `win` rows of x: best place in the sequence r and its correlation"""
    m, L = len(r), 1 << int(np.ceil(np.log2(len(r) + win)))
    c1, c2 = np.concatenate([[0], np.cumsum(r)]), np.concatenate([[0], np.cumsum(r ** 2)])
    sd = np.sqrt(np.maximum((c2[win:] - c2[:-win]) / win - ((c1[win:] - c1[:-win]) / win) ** 2, 1e-6))
    F, out = np.fft.rfft(r, L), []
    for a in range(0, len(x) - win + 1, win // 2):
        c = np.fft.irfft(F * np.conj(np.fft.rfft(Z(x[a:a + win]), L)), L)[:m - win + 1] / win / sd
        j = int(np.argmax(c))
        out.append((a, j, float(c[j])))
    return out


def bands(x, level, O, wins=(400, 150), band=200, most=8):
    """possible shifts (row minus place), as bands of states. A shift must be seen twice, or once with a very high correlation."""
    out = []
    for o, idx in O.items():
        r, hit = level[idx], []
        for w in wins:
            # chance level for the best of many places, from the same stretches turned around
            null = np.quantile([c for _, _, c in shifts(x[::-1], r, w)], .99)
            hit += [(j - a, c - null) for a, j, c in shifts(x, r, w) if c > null]
        hit = sorted(hit)
        while hit:
            d = np.array([h[0] for h in hit])
            score = np.array([sum(h[1] for h in hit[np.searchsorted(d, q - band // 2):np.searchsorted(d, q + band // 2 + 1)]) for q in d])
            c = d[int(np.argmax(score))]
            near = [h for h in hit if abs(h[0] - c) <= band // 2]
            if len(near) >= 2 or near[0][1] > .15:
                out.append((max(score), o, int(np.median([h[0] for h in near]))))
            hit = [h for h in hit if abs(h[0] - c) > band // 2]
    out.sort(reverse=True)
    keep, t = [], np.arange(len(x))
    # two bands that mean the same names for nearly the same rows are one band
    at = lambda o, c, d: np.where((t + c + d >= 0) & (t + c + d < len(O[o])), O[o][np.clip(t + c + d, 0, len(O[o]) - 1)], -1)
    for _, o, c in out:
        a = at(o, c, 0)
        if not any(abs(c - c2) <= band and (a == at(o2, c2, c - c2))[a >= 0].mean() > .98 for o2, c2 in keep):
            keep.append((o, c))
    return keep[:most]


def walk(n, B, O, evid, band, slip=.003, hop=3e-4, jump=2e-5, block=4000):
    """forward-backward over states (band, shift). evid(rows, names) gives the log evidence that these pairs are right. Returns best name and its probability for each row."""
    S = [(O[o], c + np.arange(-band, band + 1)) for o, c in B]
    w, nb = 2 * band + 1, len(B)
    K = nb * w + 1

    def emit(a, b):
        t = np.arange(a, b)
        N, E = np.full((b - a, K), -1), np.zeros((b - a, K), "f4")
        for q, (idx, d) in enumerate(S):
            p = t[:, None] + d[None]
            ok = (p >= 0) & (p < len(idx))
            nm = np.where(ok, idx[np.clip(p, 0, len(idx) - 1)], -1)
            N[:, q * w:(q + 1) * w] = nm
            i, j = np.where(ok)
            E[i, q * w + j] = evid(t[i], nm[i, j])
        E[:, :-1][N[:, :-1] < 0] = -12
        return N, np.exp(np.clip(E, -12, 12))

    def step(f):
        tot, g = f.sum(), f[:-1].reshape(nb, w)
        s = np.zeros_like(g)
        s[:, 1:] += g[:, :-1]
        s[:, :-1] += g[:, 1:]
        r = np.empty_like(f)
        r[:-1] = ((1 - 2 * slip - hop - jump) * g + slip * s + hop / w * g.sum(1, keepdims=True)).ravel()
        r[-1] = (1 - jump * 5) * f[-1]
        return r + tot * jump / K + np.concatenate([np.full(K - 1, 5 * jump * f[-1] / (K - 1)), [tot * jump * .5]])

    starts = list(range(0, n, block))
    f, keep = np.full(K, 1. / K), []
    for a in starts:
        keep.append(f.copy())
        _, E = emit(a, min(n, a + block))
        for e in E:
            f = step(f) * e
            f /= f.sum()
    name, prob = np.full(n, -1), np.zeros(n)
    g = np.ones(K)
    for a, f in zip(starts[::-1], keep[::-1]):
        b = min(n, a + block)
        N, E = emit(a, b)
        A = np.empty((b - a, K))
        for t, e in enumerate(E):
            f = step(f) * e
            f /= f.sum()
            A[t] = f
        for t in range(b - a - 1, -1, -1):
            p = A[t] * g
            p /= p.sum()
            j = int(np.argmax(p))
            name[a + t], prob[a + t] = N[t, j], p[N[t] == N[t, j]].sum()
            g = step(g * E[t])
            g /= g.sum()
    return name, prob


def one_each(name, prob):
    """a name may be used once: the surer row keeps it"""
    o = np.argsort(-prob, kind="stable")
    o = o[name[o] >= 0]
    _, first = np.unique(name[o], return_index=True)
    out = np.full(len(name), -1)
    out[o[first]] = name[o[first]]
    return out


def evidence(X, R, x, y, row, nam, use=("level", "spread", "partners"), anchors=1500, seed=0):
    """learn from sure pairs (row, nam) how much level, spread and partners say about a right pair"""
    rng = np.random.default_rng(seed)
    sx, sy = nscore(X.std(1)), nscore(R.std(1))
    v = sx[row] + sy[nam]
    a = rng.permutation(np.argsort(-v)[:min(3 * anchors, len(row) // 2)])[:anchors]
    P, Q = None, None
    if "partners" in use:
        f = lambda M, i: Z((Z(M) @ Z(M[i]).T) / M.shape[1]).astype("f4")
        P, Q = f(X, row[a]), f(R, nam[a])
        # the anchors carry overlapping information: turn them into independent directions that both tables share
        U, s, Wt = np.linalg.svd((P[row].T @ Q[nam]) / len(row), full_matrices=False)
        k = 40
        P, Q = P @ U[:, :k], Q @ Wt[:k].T
        w = np.sqrt(np.maximum((P[row] * Q[nam]).mean(0), 0))
        P, Q = P / P.std(0) , Q / Q.std(0)
        P, Q = P / (np.linalg.norm(P, axis=1, keepdims=True) + 1e-6), Q / (np.linalg.norm(Q, axis=1, keepdims=True) + 1e-6)

    def feats(r, n):
        c = [np.ones(len(r))]
        if "level" in use:
            c += [(x[r] - y[n]) ** 2, np.abs(x[r] - y[n]), x[r] * y[n], x[r] ** 2 + y[n] ** 2]
        if "spread" in use:
            c += [(sx[r] - sy[n]) ** 2, np.abs(sx[r] - sy[n])]
        if P is not None:
            s = np.einsum("ij,ij->i", P[r], Q[n])
            c += [s, s * np.maximum(sx[r], -1), s * np.abs(s)]
        return np.column_stack(c)

    t = rng.permutation(np.setdiff1d(np.arange(len(row)), a))[:15000]
    F = np.vstack([feats(row[t], nam[t]), feats(row[t], nam[rng.permutation(t)])])
    l = np.concatenate([np.ones(len(t)), np.zeros(len(t))])
    b = np.zeros(F.shape[1])
    for _ in range(25):
        p = 1 / (1 + np.exp(-np.clip(F @ b, -30, 30)))
        b += np.linalg.solve((F * (p * (1 - p))[:, None]).T @ F + 1e-3 * np.eye(len(b)), F.T @ (l - p) - 1e-3 * b)
    q = F @ b
    auc = (np.argsort(np.argsort(q))[:len(t)].mean() - (len(t) - 1) / 2) / len(t)
    return (lambda r, n: (feats(r, n) @ b).astype("f4")), float(auc)


def repair(X, names, R, rnames, sure=.95, band=200, use=("level", "spread", "partners"), passes=2, say=False):
    """X: table with doubtful names. R, rnames: correct table of the same platform. Returns dict: name per row (None = not sure), probability, verdict on the given names."""
    X, R, rnames = clean(X), clean(R), [str(k) for k in rnames]
    at = {k: i for i, k in enumerate(rnames)}
    x, y = nscore(X.mean(1)), nscore(R.mean(1))
    O = {k: np.array([at[q] for q in o]) for k, o in orders(rnames).items()}
    given = np.array([at.get(str(k), -1) for k in names])
    O["given"] = given[given >= 0]
    B = bands(x, y, O, band=band)
    if say:
        print("  shifts to try", [(o, -c) for o, c in B])
    if not B:
        return dict(name=[None] * len(X), prob=np.zeros(len(X)), agree=np.nan, evidence=np.nan)
    rho = .8
    first = lambda r, n: (-(x[r] - y[n]) ** 2 / (2 * (1 - rho ** 2)) + (1 - rho) * -x[r] * y[n] / (1 - rho ** 2) + (x[r] ** 2 + y[n] ** 2) / 2 - .5 * np.log(1 - rho ** 2)) if False else \
        (-(x[r] ** 2 - 2 * rho * x[r] * y[n] + y[n] ** 2) / (2 * (1 - rho ** 2)) + (x[r] ** 2 + y[n] ** 2) / 2 - .5 * np.log(1 - rho ** 2)).astype("f4")
    ev, auc = first, np.nan
    for p in range(passes):
        name, prob = walk(len(X), B, O, ev, band)
        name = one_each(name, prob)
        k = np.where((name >= 0) & (prob > .99))[0]
        if say:
            print("  pass", p + 1, "sure rows", len(k), "evidence AUC", auc)
        if len(k) < 1000 or p == passes - 1:
            break
        ev, auc = evidence(X, R, x, y, k, name[k], use)
    ok = (name >= 0) & (prob >= sure)
    both = ok & (given >= 0) if len(given) == len(X) else ok & False
    return dict(name=[rnames[q] if o else None for q, o in zip(name, ok)], prob=prob, agree=float((name[both] == given[both]).mean()) if both.any() else np.nan, evidence=auc)
