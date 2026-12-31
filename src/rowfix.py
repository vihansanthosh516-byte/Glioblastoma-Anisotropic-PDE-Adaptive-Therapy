"""rowfix: find and repair gene or probe names that sit on the wrong rows of an expression table. No raw files needed. Run with: py -3.14 (needs numpy, scipy, numba)
Input: the table, its names, and one correct table from the same platform (any lab). The input is never changed; output is a name and a confidence for each row.
1. Each stretch of rows is searched in several name orders by the usual level of the probes (cross-correlation). This gives the possible shifts.
2. A hidden Markov model walks down the table. Its state is (name order, shift). Small slips are cheap, far jumps are dear, and "no name" is allowed.
3. Rows that are sure after a first pass become anchors. The evidence for "this row is this probe" is then learned from the table itself (logistic regression on right pairs
   against shifted pairs): level, spread, and how the row correlates with the anchors compared with the correct table. Second pass with that evidence.
4. Rows below the wanted confidence get no name."""
import re

import numba as nb
import numpy as np
from scipy.stats import norm

Z = lambda a, ax=-1: (a - a.mean(ax, keepdims=True)) / (a.std(ax, keepdims=True) + 1e-9)
nscore = lambda m: norm.ppf((np.argsort(np.argsort(m)) + .5) / len(m))
JOINT = True
LOW = float(np.log(.05))  # some genes differ between two labs: one row cannot count more than this against its place
PULL = 25  # few rows with weak levels: how strongly the learned weights are held near the simple level clue
FULL = ("level", "spread", "partners")


def clean(V):
    """log scale, no missing values"""
    V = np.array(V, "f4")
    if np.nanpercentile(V[:: max(1, len(V) // 5000)], 99) > 50:
        V = np.log2(np.maximum(V, 1))
    if np.isnan(V).any():
        V = np.where(np.isnan(V), np.nan_to_num(np.nanmean(V, 1))[:, None], V)
    return V


def orders(names):
    """name orders seen in practice: as given, text sort, text sort without upper/lower case, number sort, and the last three backwards"""
    n = [str(k) for k in names]
    first = lambda k: re.match(r"\d+", k)
    num = lambda k: (0, int(first(k).group()), k) if first(k) else (1, 0, k)
    out = {"given": n, "text": sorted(n), "nocase": sorted(n, key=str.lower), "number": sorted(n, key=num)}
    out |= {k + " backwards": out[k][::-1] for k in ("text", "nocase", "number")}
    return out


def by_symbol(names, symbol):
    """orders of a table that was sorted by gene symbol while its names were sorted by something else. symbol: probe name -> gene symbol ('' if none; 'A///B' if several).
    Probes without a gene stand at 'NA', as R writes them. Ties stay in name order. Two ways to treat probes with several genes."""
    out = {}
    for k, f in (("symbol", lambda s: "NA" if not s or "///" in s else s), ("first symbol", lambda s: s.split("///")[0] or "NA")):
        out[k] = sorted(names, key=lambda q: (f(symbol.get(q, "")).lower(), q))
    return out


def big_blocks(names, symbol, least=200):
    """where the big blocks of equal keys are in the orders of by_symbol: {order: [(first place, end)]}"""
    out = {}
    for (k, o), f in zip(by_symbol(names, symbol).items(), (lambda s: "NA" if not s or "///" in s else s, lambda s: s.split("///")[0] or "NA")):
        s = np.array([f(symbol.get(q, "")).lower() for q in o])
        c = np.r_[0, np.where(s[1:] != s[:-1])[0] + 1, len(s)]
        out[k] = [(int(a), int(b)) for a, b in zip(c[:-1], c[1:]) if b - a >= least]
    return out


def shifts(x, r, win, step=2):
    """for stretches of `win` rows of x: best place in the sequence r and its correlation"""
    if min(len(r), len(x)) < 2 * win:
        return []
    m, L = len(r), 1 << int(np.ceil(np.log2(len(r) + win)))
    c1, c2 = np.concatenate([[0], np.cumsum(r)]), np.concatenate([[0], np.cumsum(r ** 2)])
    sd = np.sqrt(np.maximum((c2[win:] - c2[:-win]) / win - ((c1[win:] - c1[:-win]) / win) ** 2, 1e-2))
    F, out = np.fft.rfft(r, L), []
    for a in range(0, len(x) - win + 1, win // step):
        c = np.fft.irfft(F * np.conj(np.fft.rfft(Z(x[a:a + win]), L)), L)[:m - win + 1] / win / sd
        j = int(np.argmax(c))
        out.append((a, j, float(c[j])))
    return out


def bands(x, y, O, wins=(400, 150), band=200, most=16):
    """possible shifts (place minus row), as bands of states. A shift must be seen in two stretches, or in one with a very high correlation,
    and it must explain stretches that the shifts already chosen do not explain as well."""
    cand = []
    for o, idx in O.items():
        r, hit = y[idx], []
        for w in wins:
            s = shifts(x, r, w)
            if s:
                null = np.quantile([c for _, _, c in shifts(x[::-1], r, w)], .99)  # chance level for the best of many places: the same stretches turned around
                if "backwards" in o:
                    null = max(null, np.quantile([c for _, _, c in shifts(np.random.default_rng(0).permutation(x), r, w)], .99))
                hit += [(j - a, c - null, (w, a), c) for a, j, c in s if c > null]
        hit.sort()
        while hit:
            d = np.array([h[0] for h in hit])
            cs = np.concatenate([[0], np.cumsum([h[1] for h in hit])])
            c = d[int(np.argmax(cs[np.searchsorted(d, d + band // 2, "right")] - cs[np.searchsorted(d, d - band // 2)]))]
            near = [h for h in hit if abs(h[0] - c) <= band // 2]
            cand.append((o, int(np.median([h[0] for h in near])), near))
            hit = [h for h in hit if abs(h[0] - c) > band // 2]
    keep, seen = [], {}
    while cand and len(keep) < most:
        new = [[h for h in near if h[3] > seen.get(h[2], -1) + .02] for _, _, near in cand]
        gain = [sum(h[1] for h in q) if len(q) >= 2 or (q and q[0][1] > .15) else 0. for q in new]
        i = int(np.argmax(gain))
        if gain[i] <= 0:
            break
        o, c, near = cand.pop(i)
        keep.append((o, c))
        for h in near:
            seen[h[2]] = max(seen.get(h[2], -1), h[3])
    return keep


@nb.njit(fastmath=True, cache=True)
def _emit(t, OO, olen, cen, w, h, x, y, sx, sy, known, P, Q, b, low, N, E):
    k = P.shape[1]
    for q in range(len(cen)):
        for d in range(w):
            s, p = q * w + d, t + cen[q] + d - h
            if p < 0 or p >= olen[q]:
                N[s], E[s] = -1, 6e-6
                continue
            n = OO[q, p]
            N[s] = n
            if not known[n]:
                E[s] = 1.
                continue
            u, v = x[t], y[n]
            e = b[0] + b[1] * (u - v) ** 2 + b[2] * abs(u - v) + b[3] * u * v + b[4] * (u * u + v * v)
            g = sx[t] - sy[n]
            e += b[5] * g * g + b[6] * abs(g)
            if k:
                c = 0.
                for i in range(k):
                    c += P[t, i] * Q[n, i]
                e += b[7] * c + b[8] * c * max(sx[t], -1.) + b[9] * c * abs(c)
            E[s] = np.exp(min(max(e, low), 12.))
    N[-1], E[-1] = -1, 1.


@nb.njit(fastmath=True, cache=True)
def _step(f, out, B, w, slip, hop, jump):
    K = len(f)
    tot, last = 0., f[-1]
    for i in range(K):
        tot += f[i]
    base = tot * jump / K + 5 * jump * last / (K - 1)
    for q in range(B):
        a = q * w
        s = 0.
        for i in range(a, a + w):
            s += f[i]
        s *= hop / w
        for i in range(a, a + w):
            v = (1 - 2 * slip - hop - jump) * f[i] + s + base
            if i > a:
                v += slip * f[i - 1]
            if i < a + w - 1:
                v += slip * f[i + 1]
            out[i] = v
    out[-1] = (1 - 5 * jump) * last + tot * jump * .5


@nb.njit(fastmath=True, cache=True)
def _walk(n, OO, olen, cen, w, h, x, y, sx, sy, known, P, Q, b, low, slip, hop, jump, block):
    B = len(cen)
    K = B * w + 1
    nk = (n + block - 1) // block
    keep, f, g = np.empty((nk, K)), np.full(K, 1. / K), np.empty(K)
    N, E = np.empty(K, np.int64), np.empty(K)
    for t in range(n):
        if t % block == 0:
            keep[t // block] = f
        _emit(t, OO, olen, cen, w, h, x, y, sx, sy, known, P, Q, b, low, N, E)
        _step(f, g, B, w, slip[t], hop, jump)
        s = 0.
        for i in range(K):
            g[i] *= E[i]
            s += g[i]
        for i in range(K):
            f[i] = g[i] / s
    name, prob, band, place = np.full(n, -1), np.zeros(n), np.full(n, -1), np.zeros(n, np.int64)
    back, tmp = np.ones(K), np.empty(K)
    A, EE, NN = np.empty((block, K)), np.empty((block, K)), np.empty((block, K), np.int64)
    for c in range(nk - 1, -1, -1):
        a, z = c * block, min(n, (c + 1) * block)
        f[:] = keep[c]
        for t in range(a, z):
            _emit(t, OO, olen, cen, w, h, x, y, sx, sy, known, P, Q, b, low, NN[t - a], EE[t - a])
            _step(f, g, B, w, slip[t], hop, jump)
            s = 0.
            for i in range(K):
                g[i] *= EE[t - a, i]
                s += g[i]
            for i in range(K):
                f[i] = g[i] / s
                A[t - a, i] = f[i]
        for t in range(z - 1, a - 1, -1):
            s, j, m = 0., 0, -1.
            for i in range(K):
                tmp[i] = A[t - a, i] * back[i]
                s += tmp[i]
                if tmp[i] > m:
                    m, j = tmp[i], i
            v = 0.
            for i in range(K):
                if NN[t - a, i] == NN[t - a, j]:
                    v += tmp[i]
            name[t], prob[t], band[t] = NN[t - a, j], v / s, j // w if j < K - 1 else -1
            place[t] = j % w
            for i in range(K):
                tmp[i] = back[i] * EE[t - a, i]
            _step(tmp, back, B, w, slip[t], hop, jump)
            s = back.sum()
            for i in range(K):
                back[i] /= s
    return name, prob, band, place


def one_each(name, prob):
    """a name may be used once: the surer row keeps it"""
    o = np.argsort(-prob, kind="stable")
    o = o[name[o] >= 0]
    _, first = np.unique(name[o], return_index=True)
    out = np.full(len(name), -1)
    out[o[first]] = name[o[first]]
    return out


def newton(F, l, w, b, to=0., pull=1e-2):
    """one step of logistic regression with weights w. When right and wrong pairs differ very clearly (a copy of the same data) a full step
    can jump too far and never come back, so a step that makes the fit worse is halved.
    to, pull: the weights are held near `to`, each with the strength `pull`"""
    pull = pull * np.ones(len(b))
    loss = lambda b: w @ (np.logaddexp(0, F @ b) - l * (F @ b)) + .5 * pull @ (b - to) ** 2
    p = 1 / (1 + np.exp(-np.clip(F @ b, -30, 30)))
    d = np.linalg.solve((F * (w * p * (1 - p))[:, None]).T @ F + np.diag(pull), F.T @ (w * (l - p)) - pull * (b - to))
    now = loss(b)
    for _ in range(30):
        if loss(b + d) <= now + 1e-9 * abs(now):
            return b + d
        d = d / 2
    return b


def directions(X, R, x, y, sx, sy, row, nam, est, most=100):
    """canonical correlation over the genes: the mixes of samples of table X and of table R that agree best on the sure pairs (row, nam).
    est: other sure pairs, on which the agreement of each direction is measured. Returns P, Q so that P[i] @ Q[j] is the log odds that row i
    belongs to name j, if both sides are normal: sum of -log(1-r^2)/2 + (2 r p q - r^2 (p^2 + q^2)) / (2 (1 - r^2))"""
    def side(M, m, sm):
        z = Z(M).astype(float)
        if z.shape[1] > most:
            z = z @ np.linalg.eigh(z.T @ z)[1][:, -most:]
        return np.c_[z, z * sm[:, None], m, sm, m ** 2, sm ** 2, m * sm]
    A, C = side(X, x, sx), side(R, y[:len(R)], sy[:len(R)])  # y also has places for names that R does not have
    A, C = A - A[row].mean(0), C - C[nam].mean(0)
    def white(M):
        c = M.T @ M / len(M)
        v, U = np.linalg.eigh(c + 1e-3 * np.trace(c) / len(c) * np.eye(len(c)))
        return U / np.sqrt(v) @ U.T
    a, c = white(A[row]), white(C[nam])
    U, _, V = np.linalg.svd(a @ (A[row].T @ C[nam] / len(row)) @ c, full_matrices=False)
    p, q = A @ (a @ U), C @ (c @ V.T)
    p, q = [(m - m[i].mean(0)) / (m[i].std(0) + 1e-9) for m, i in ((p, est[0]), (q, est[1]))]
    g = np.clip((p[est[0]] * q[est[1]]).mean(0), 0, .99)
    p, q, g = p[:, g > .02], q[:, g > .02], g[g > .02]
    w, h, one = g / (1 - g ** 2), g ** 2 / (2 * (1 - g ** 2)), lambda m: np.ones(len(m))
    return (np.c_[p * np.sqrt(w), -(p ** 2) @ h - .5 * np.log(1 - g ** 2).sum(), one(p)].astype("f4"),
            np.c_[q * np.sqrt(w), one(q), -(q ** 2) @ h].astype("f4"))


def evidence(X, R, x, y, sx, sy, row, nam, use=FULL, anchors=1500, k=40, seed=0, start=None):
    """learn from sure pairs (row, nam) how much level, spread and partners say about a right pair. Returns weights, partner profiles and the AUC on held-out sure pairs."""
    rng = np.random.default_rng(seed)
    held, learn = np.array([], int), np.arange(len(row))
    good = np.ones(len(row), bool)
    if len(row) < 1000:  # few rows: learn fewer directions, and keep the test rows out of every step
        k = max(2, min(k, len(row) // 50))
        held, learn = np.split(rng.permutation(len(row)), [len(row) // 4])
    P, Q = np.zeros((len(X), 0), "f4"), np.zeros((len(R), 0), "f4")
    a = np.array([], int)
    if "partners" in use and min(X.shape[1], R.shape[1]) >= 8 and len(row) >= 1000 and JOINT:
        a, o = np.split(rng.permutation(len(row)), [len(row) // 2])  # one half for the directions, the other half for everything that is learned from them
        for _ in range(2):  # some sure rows are wrong all the same (single strangers). They blur the directions, so they are left out and the directions are learned again
            P, Q = directions(X, R, x, y, sx, sy, row[a][good[a]], nam[a][good[a]], (row[o][good[o]], nam[o][good[o]]))
            pairs = lambda n: features(x, y, sx, sy, P, Q, row, n)
            good = alone(pairs(nam), pairs(nam[rng.permutation(len(nam))]), 10)[0] > .5
    elif "partners" in use and min(X.shape[1], R.shape[1]) >= 8:
        a = rng.permutation(learn[np.argsort(-(sx[row] + sy[nam])[learn])][:min(3 * anchors, len(learn) // 2)])[:anchors]
        f = lambda M, i: Z((Z(M) @ Z(M[i]).T) / M.shape[1]).astype("f4")
        P, Q = f(X, row[a]), f(R, nam[a])
        # the anchors carry overlapping information: turn them into a few independent directions that both tables share
        U, _, Wt = np.linalg.svd((P[row[learn]].T @ Q[nam[learn]]) / len(learn), full_matrices=False)
        P, Q = P @ U[:, :k], Q @ Wt[:k].T
        unit = lambda M: (M / M.std(0) / (np.linalg.norm(M / M.std(0), axis=1, keepdims=True) + 1e-6)).astype("f4")
        P, Q = unit(P), unit(Q)

    def feats(r, n):
        d, g = x[r] - y[n], sx[r] - sy[n]
        F = np.zeros((len(r), 10))
        F[:, 0] = 1
        if "level" in use:
            F[:, 1:5] = np.column_stack([d ** 2, np.abs(d), x[r] * y[n], x[r] ** 2 + y[n] ** 2])
        if "spread" in use:
            F[:, 5:7] = np.column_stack([g ** 2, np.abs(g)])
        if P.shape[1]:
            s = np.einsum("ij,ij->i", P[r], Q[n])
            F[:, 7:] = np.column_stack([s, s * np.maximum(sx[r], -1), s * np.abs(s)])
        return F

    t = rng.permutation(np.setdiff1d(np.arange(len(row)), a))[:20000]
    t, v = (t[len(t) // 4:], t[:len(t) // 4]) if not len(held) else (np.setdiff1d(t, held), held)
    t = t[good[t]]  # only for learning: the test rows v keep the bad ones, so that the AUC stays honest
    pair = lambda q: (np.vstack([feats(row[q], nam[q]), feats(row[q], nam[rng.permutation(q)])]), np.repeat([1., 0.], len(q)))
    F, l = pair(t)
    # few rows: the weights stay near those of the first pass, unless the rows clearly say otherwise
    b, hold = (np.zeros(10), {}) if start is None else (start, dict(to=start, pull=PULL * F.var(0) + 1e-2))
    for _ in range(25):
        b = newton(F, l, np.ones(len(l)), b, **hold)
    q = pair(v)[0] @ b
    return b, P, Q, float((np.argsort(np.argsort(q))[:len(v)].mean() - (len(v) - 1) / 2) / len(v))


def features(x, y, sx, sy, P, Q, r, n):
    """what a row and a name say about each other: level, spread, partners (the same terms as in _emit)"""
    d, g = x[r] - y[n], sx[r] - sy[n]
    F = np.zeros((len(r), 10))
    F[:, :7] = np.column_stack([np.ones(len(r)), d ** 2, np.abs(d), x[r] * y[n], x[r] ** 2 + y[n] ** 2, g ** 2, np.abs(g)])
    if P.shape[1]:
        s = np.einsum("ij,ij->i", P[r], Q[n])
        F[:, 7:] = np.column_stack([s, s * np.maximum(sx[r], -1), s * np.abs(s)])
    return F


def alone(F, F0, rounds=30):
    """Single rows can sit in a wrong place while all their neighbours are right; the walk cannot see this. So each row must also speak for itself.
    F: pairs (row, its name). F0: the same rows with names of other rows. The pairs are a mix of right ones and a share e of strangers.
    e and the evidence weights are learned together (EM). Returns the chance that each pair is right, and e."""
    w, b, A = np.full(len(F), .95), np.zeros(10), np.vstack([F, F0])
    l = np.r_[np.ones(len(F)), np.zeros(len(F0))]
    for _ in range(rounds):
        W = np.r_[w, np.full(len(F0), w.sum() / len(F0))]
        for _ in range(4):
            b = newton(A, l, W, b)
        e = np.clip(1 - w.mean(), 1e-4, .5)
        w = 1 / (1 + e / (1 - e) * np.exp(-np.clip(F @ b, -30, 30)))
    return w, float(1 - w.mean())


def pieces(name, bd, O, B, given, known, F, b, fake=3, seed=0, step=0):
    """Each piece of rows with one shift must fit better than the names next to it (the shift of the piece before, of the piece after, the given names),
    and by more than chance can do. Pieces next to each other whose shifts differ by at most `step` rows are judged together. Chance: the best that wrong shifts reach anywhere in this table against the names found.
    Returns for each row the evidence of its piece, and the largest evidence that sets of wrong shifts reached (middle of `fake` sets)."""
    n, place = len(name), {}
    for q, (o, _) in enumerate(B):
        t = np.zeros(max(O[o].max(), name.max()) + 1, int)
        t[O[o]] = np.arange(len(O[o]))
        place[q] = t
    rows = np.where(name >= 0)[0]
    off = np.array([place[bd[i]][name[i]] - i for i in rows])
    cut = np.where((np.diff(off) != 0) | (np.diff(bd[rows]) != 0))[0] + 1
    cut = np.r_[0, cut, len(rows)]
    say = lambda r, m: np.where(known[np.maximum(m, 0)] & (m >= 0), F(r, np.maximum(m, 0)) @ b, 0.)  # a name that the correct table does not have says nothing
    at = lambda r, q, d: np.where((r + d >= 0) & (r + d < len(O[B[q][0]])), O[B[q][0]][np.clip(r + d, 0, len(O[B[q][0]]) - 1)], -1)
    own, D = say(rows, name[rows]), np.full(n, np.inf)
    P = [(cut[i], cut[i + 1], bd[rows[cut[i]]], off[cut[i]]) for i in range(len(cut) - 1)] if len(rows) else []
    G = []  # groups of pieces: first and last piece
    for i in range(len(P)):
        if G and P[i][2] == P[i - 1][2] and abs(P[i][3] - P[i - 1][3]) <= step:
            G[-1][1] = i
        else:
            G.append([i, i])
    for i, j in G:
        u, v, best = P[i][0], P[j][1], np.inf
        r = rows[u:v]
        for m in [given[r]] + [at(r, P[h][2], P[h][3]) for h in (i - 1, j + 1) if 0 <= h < len(P)]:
            if (m != name[r]).mean() > .5:
                best = min(best, (own[u:v] - say(r, m)).sum())
        D[r] = best
    rng, top = np.random.default_rng(seed), []
    for _ in range(fake if P else 0):
        m = 0.
        for d in rng.choice(np.r_[-600:-200, 201:601], 401 if n <= 5000 else 40, replace=False):  # whole tables: fewer shifts, to save time
            e = np.concatenate([say(rows[u:v], at(rows[u:v], q, dd + d)) for u, v, q, dd in P]) - own
            c = np.cumsum(e)
            m = max(m, float((c - np.minimum.accumulate(np.r_[0., c[:-1]])).max()))
        top.append(m)
    return D, float(np.median(top)) if top else 0.


def pool(tables):
    """several correct tables of the same platform as one. tables: [(names, values)], one per lab.
    Each sample is ranked, each gene is centred within its lab, and the usual level is the mean over the labs, so a big lab does not count more.
    Returns names, values, and the usual level and spread of each lab (names x labs), for repair(..., labs=)"""
    tables = [(list(map(str, n)), V) for n, V in tables]
    count = {}
    for n, _ in tables:
        for q in set(n):
            count[q] = count.get(q, 0) + 1
    ids = sorted(q for q, c in count.items() if c > len(tables) / 2)  # one lab that has only a part of the names must not take them away
    parts, level, spread = [], np.full((len(ids), len(tables)), np.nan), np.full((len(ids), len(tables)), np.nan)
    for t, (n, V) in enumerate(tables):
        at = {q: i for i, q in enumerate(n)}
        have = np.array([q in at for q in ids])
        V = np.apply_along_axis(nscore, 0, clean(V)[[at[q] for q in ids if q in at]])
        level[have, t], spread[have, t] = V.mean(1), V.std(1)
        E = np.zeros((len(ids), V.shape[1]))
        E[have] = V - V.mean(1)[:, None]
        parts.append(E)
    level, spread = [np.where(np.isnan(m), np.nanmean(m, 1)[:, None], m) for m in (level, spread)]
    return ids, (np.concatenate(parts, 1) + level.mean(1)[:, None]).astype("f4"), (level, spread)


def agree_on(runs):
    """one answer from several: the run that names the most rows, without the names that most of the runs that name the row do not give.
    runs: lists of names (None = not sure). Returns names, number of the run"""
    best = max(range(len(runs)), key=lambda i: sum(a is not None for a in runs[i]))
    out = []
    for r in zip(*runs):
        given = [a for a in r if a is not None]
        top = max(given, key=given.count) if given else None
        out.append(None if given and top != r[best] and 2 * given.count(top) > len(given) else r[best])
    return out, best


def repair_many(X, names, tables, **k):
    """repair() with several correct tables of the same platform, [(names, values)], one per lab: once with all of them together (see pool)
    and, for a table of at most 5,000 rows, once with each of them alone. In a whole table the pool alone is enough, and each run is slow"""
    ids, R, labs = pool(tables)
    L = [repair(X, names, R, ids, labs=labs, **k)]
    if len(X) <= 5000:
        L += [repair(X, names, V, n, **k) for n, V in tables]
    name, best = agree_on([r["name"] for r in L])
    return L[best] | dict(name=name, run=best, named=[sum(a is not None for a in r["name"]) for r in L])


def weigh(x, L, row, nam, prior=50.):
    """mix of the labs that is most like this table, learned on sure rows. With few rows it stays near equal weights"""
    q = L.shape[1]
    A, w0 = L[nam], np.full(q, 1 / q)
    return L @ (w0 + np.linalg.solve(A.T @ A + prior * np.eye(q), A.T @ (x[row] - A @ w0)))


def refill(name, bd, O, B, known, F, b, skip, low):
    """a stretch without names gets them back if the named rows on both sides have the same shift, the names in between are free,
    and the rows of the stretch together clearly fit these names (more than twice the log of the number of places a stretch can go to)"""
    name, back, used = name.copy(), np.zeros(len(name), bool), np.zeros(max(len(known), name.max() + 1), bool)
    used[name[name >= 0]] = True
    place = [np.zeros(len(known), int) for _ in B]
    for t, (o, _) in zip(place, B):
        t[O[o]] = np.arange(len(O[o]))
    r = np.where(name >= 0)[0]
    if not len(r):
        return name, back
    for u, v in zip(np.r_[-1, r], np.r_[r, len(name)]):
        a, z = u if u >= 0 else v, v if v < len(name) else u  # at the ends of the table only one side has names
        q = bd[a]
        d = place[q][name[a]] - a
        if v - u < 10 or q != bd[z] or q in skip or d != place[q][name[z]] - z:
            continue
        i, o = np.arange(u + 1, v), O[B[q][0]]
        i = i[(i + d >= 0) & (i + d < len(o))]
        m = o[i + d]
        i, m = i[known[m]], m[known[m]]
        if len(i) and not used[m].any() and np.maximum(F(i, m) @ b, low).sum() > 2 * np.log(401 * len(name)):
            name[i], back[i], used[m] = m, True, True
    return name, back


def repair(X, names, R, rnames, sure=.95, band=200, use=FULL, passes=2, slip=.002, hop=3e-4, jump=2e-5, say=False, symbol=None, most_slip=.01, trust=2., labs=None):
    """X: table with doubtful names. R, rnames: correct table of the same platform.
    symbol: probe name -> gene symbol, if the table may have been sorted by gene (see by_symbol).
    labs: level and spread of each lab if R is a pool of several tables (see pool).
    trust: each piece of rows must fit this many times better than chance, against the given names and the names next to it.
    Returns dict: name per row (None = not sure), prob, agree (share of named rows where the given name stays), evidence (AUC), shifts tried"""
    more, blocks = (by_symbol(names, symbol), big_blocks(names, symbol)) if symbol else ({}, {})
    X, R, names, rnames = clean(X), clean(R), [str(k) for k in names], [str(k) for k in rnames]
    at = {k: i for i, k in enumerate(rnames)}
    # names that the correct table does not have can still be placed by the names around them
    extra = [k for k in dict.fromkeys(names) if k not in at]
    alln = rnames + extra
    at.update({k: len(rnames) + i for i, k in enumerate(extra)})
    known = np.arange(len(alln)) < len(rnames)
    given = np.array([at[k] for k in names])
    mine = np.zeros(len(alln), bool)
    mine[given] = True
    use_scale = mine[:len(rnames)] if mine[:len(rnames)].sum() >= 200 else np.ones(len(rnames), bool)
    pad = lambda v: np.concatenate([v, np.zeros(len(extra))])
    def scale(v):  # normal score among the probes that this table has
        s = np.sort(v[use_scale])
        return pad(norm.ppf(np.clip((np.searchsorted(s, v, "left") + np.searchsorted(s, v, "right") + 1) / 2 / (len(s) + 1), .5 / len(s), 1 - .5 / len(s))))
    x, sx, y, sy = nscore(X.mean(1)), nscore(X.std(1)), scale(R.mean(1)), scale(R.std(1) if labs is None else labs[1].mean(1))
    O = {k: np.array([at[q] for q in o]) for k, o in orders(names).items()}
    O |= {k: np.array([at[q] for q in o if q in at]) for k, o in more.items()}  # orders by another column, for example by gene symbol (see by_symbol)
    if .5 < mine.mean() < .999:  # a small part of the genes never stands in the order of the whole list
        O |= {"all " + k: np.array([at[q] for q in o]) for k, o in orders(rnames).items()}
    B = bands(x, y, O, band=band)
    none = dict(first=[None] * len(X), name=[None] * len(X), prob=np.zeros(len(X)), agree=np.nan, evidence=np.nan, shifts=[])
    if say:
        print("  shifts to try", B)
    if not B:
        return none
    def level(rho):  # evidence weights if the levels of right pairs have the correlation rho
        c = 1 / (2 * (1 - rho ** 2))
        return np.array([-.5 * np.log(1 - rho ** 2), 0, 0, 2 * rho * c, .5 - c, 0, 0, 0, 0, 0])

    b, P, Q, auc = level(.8), np.zeros((len(X), 0), "f4"), np.zeros((len(alln), 0), "f4"), np.nan
    F = lambda r, n: features(x, y, sx, sy, P, Q, r, n)
    # rows with the same sort key (probes without a gene) form one big block. Each probe that came in or went out moves the rest of the block by one.
    strangers, loose = 0., np.zeros(len(X), bool)
    for o, c in B:
        for u, v in blocks.get(o, []):
            loose[max(u - c - band, 0):max(v - c + band, 0)] = True
    weak, low = False, -12. if mine.mean() <= .5 else LOW  # small tables did better without the limit
    for p in range(passes):
        m = max(len(O[o]) for o, _ in B)
        OO = np.array([np.concatenate([O[o], np.zeros(m - len(O[o]), int)]) for o, _ in B])
        walk = lambda w, v: _walk(len(X), OO, np.array([len(O[o]) for o, _ in B]), np.array([q for _, q in B]), 2 * band + 1, band, v, y, sx, sy, known, P, Q, w, low, np.where(loose, max(slip, .1), slip), hop, jump, 1000)
        name, prob, bd, place = walk(b, x)
        named = lambda n, q: float(((n >= 0) & (q >= sure)).mean())
        if p == 0 and named(name, prob) < .5:  # maybe the levels agree less than usual (for example if only some genes were kept): learn how much
            rho = .4
            for _ in range(4):
                t = walk(level(rho), x)
                k = np.where((t[0] >= 0) & (t[1] >= .5))[0]
                k = k[known[t[0][k]]]
                if len(k) < 100:
                    break
                rho = float(np.clip(np.corrcoef(x[k], y[t[0][k]])[0, 1], .1, .8))
            else:
                t = walk(level(rho), x)
                if named(*t[:2]) > named(name, prob) and all(named(*walk(level(rho), np.random.default_rng(i).permutation(x))[:2]) < .02 for i in range(5)):  # rows in random order must stay without names
                    (name, prob, bd, place), b, weak = t, level(rho), True
        name = one_each(name, prob)
        k = np.where((name >= 0) & (prob > .99))[0]
        k = k[known[name[k]]]
        if p == 0:  # level only, kept for comparison
            first = [alln[q] if q >= 0 and v >= sure else None for q, v in zip(name, prob)]
        if say:
            print("  pass", p + 1, "slip rate", round(slip, 5), "sure rows", len(k), "evidence AUC", auc)
        if weak and p == 0 and len(k) < 100:  # weak levels alone are not enough: the other clues must confirm the names
            return none
        if len(k) < (100 if weak else 200) or p == passes - 1:
            break
        # how often do names slip in this table? counted between neighbouring sure rows, so a clean table is not cut up
        off = np.array([q for _, q in B])[bd[k]] + place[k]
        near = (np.diff(k) <= 3) & (np.diff(bd[k]) == 0)
        moved = np.abs(np.diff(off))[near]
        slip = float(np.clip(((moved > 0) & (moved <= 10)).sum() / max(near.sum(), 1), 1e-4, most_slip))
        used = np.bincount(bd[k], minlength=len(B)) >= 30  # shifts that no sure row uses are dropped
        old, B = (b, P, Q, B), [q for q, u in zip(B, used) if u]
        if labs is not None:
            y, sy = [scale(weigh(v, np.column_stack([scale(c) for c in m.T]), k, name[k])[:len(rnames)]) for v, m in ((x, labs[0]), (sx, labs[1]))]
        b, P, Q, auc = evidence(X, R, x, y, sx, sy, k, name[k], use, start=b if weak and len(k) < 1000 else None)
        Q = np.vstack([Q, np.zeros((len(extra), Q.shape[1]), "f4")])
        if auc < .6:  # the first pass was not real: names of sure rows say nothing about their values
            if weak:  # the other clues are too weak to help. The levels alone passed the check with rows in random order: keep the first pass
                b, P, Q, B = old
                break
            return none | dict(evidence=auc, shifts=B)
    # names of a gene list change over the years, so in a table sorted by gene single rows can be strangers. Names of probes do not change.
    r = np.where((name >= 0) & np.isin(bd, [i for i, (o, _) in enumerate(B) if o in more]))[0]
    if len(r) > 1000 and auc == auc:
        q = r[known[name[r]]]
        w, strangers = alone(F(q, name[q]), F(q, name[q[np.random.default_rng(1).permutation(len(q))]]))
        prob[r] *= 1 - strangers  # a name that the correct table does not have cannot be checked
        prob[q] *= w / (1 - strangers)
    ok, fit, chance = (name >= 0) & (prob >= sure), np.full(len(X), np.inf), 0.
    if ok.any():  # a few weak rows in a line can fit a wrong shift by chance
        strict = mine.mean() <= .5 and (name[ok] == given[ok]).mean() > .5  # most names look right: then every small piece that leaves them must fit well by itself
        fit, chance = pieces(np.where(ok, name, -1), bd, O, B, given, known, F, b, step=0 if strict else 10)  # whole tables can hold hundreds of small slips, which are too short to be judged one by one
        ok &= fit > trust * chance
    name, back = refill(np.where(ok, name, -1), np.where(ok, bd, -1), O, B, known, F, b, [i for i, (o, _) in enumerate(B) if o in more], low)
    ok, prob, fit = ok | back, np.where(back, np.maximum(prob, sure), prob), np.where(back, np.inf, fit)
    return dict(first=first, name=[alln[q] if o else None for q, o in zip(name, ok)], prob=prob, agree=float((name[ok] == given[ok]).mean()) if ok.any() else np.nan, evidence=auc, shifts=B, strangers=strangers, fit=fit, chance=chance)
