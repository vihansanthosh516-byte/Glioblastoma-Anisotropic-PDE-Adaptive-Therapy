"""rowfix against our own copy of GromovMatcher (arXiv 2306.03218), without mass and time, on tables that were used before.
The copy is written from the paper (unbalanced Gromov-Wasserstein, algorithms 1 and 2, |difference| of distances, rho .05, eps .005, then best match in both directions).
The authors' program was not run. py -3.14 src/rowfix_vs_gromov.py easy | test"""
import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

import rowfix as W
import rowfix_bench as B
import rowfix_bench2 as B2

SIZE, LEVELS = 1000, 24
OLD = B.ROOT / "data/external/rowfix_test3"
TABLES = {"GSE5281": "GSE7696", "GSE50161": "GSE7696", "GSE100935": "GSE7696",                               # practice tables of rowfix
          "GSE62802": "GSE44971", "GSE45117": "GSE44971", "GSE62153": "GSE214832", "GSE42669": "GSE108998"}  # tables of locked test 3, already used
KINDS = ("slip", "resort", "random")


def dist(V):
    """distance between two rows with standard values: sqrt(2 (1 - correlation))"""
    z = W.Z(V.astype("f8"))
    return np.sqrt(np.maximum(2 - 2 * (z @ z.T) / V.shape[1], 0)).astype("f4")


def cost(Dx, Dy, G, t, dt):
    """sum over i, j of G[i, j] |Dx[i, k] - Dy[j, l]|, with |a - b| cut into LEVELS steps"""
    C, u, v = np.zeros(G.shape, "f4"), G.sum(1), G.sum(0)
    for s in t:
        X, Y = (Dx > s).astype("f4"), (Dy > s).astype("f4")
        C += dt * ((X @ u)[:, None] + (Y @ v)[None] - 2 * (X @ G @ Y))
    return C


def match(X, R, gate=None, rho=.05, eps=.005, most=40):
    """names (places in R) for the rows of X, -1 = no name. gate: pairs that are allowed"""
    Dx, Dy = dist(X), dist(R)
    n, m = len(Dx), len(Dy)
    edge = np.linspace(min(Dx.min(), Dy.min()), max(Dx.max(), Dy.max()), LEVELS + 1)
    t, dt = (edge[1:] + edge[:-1]) / 2, edge[1] - edge[0]
    la, lb = -np.log(n), -np.log(m)
    out = np.zeros((n, m)) if gate is None else np.where(gate, 0., 1e3)
    G = np.exp(la + lb) * np.ones((n, m))
    if gate is not None:
        G = G * gate
        G /= G.sum()
    f, g = None, np.zeros(m)
    for it in range(most):
        mass, a, b = G.sum(), G.sum(1), G.sum(0)
        kl = lambda q, l: float((q[q > 0] * (np.log(q[q > 0]) - l)).sum())
        C = cost(Dx, Dy, G.astype("f4"), t, dt) + rho * (kl(a, la) + kl(b, lb)) + eps * kl(G.ravel(), la + lb)
        e, r = eps * mass, rho * mass
        K = -(C + out) / e + la + lb
        f = -K.max(1) if f is None else f                      # f, g: potentials divided by e, kept from step to step
        w = r / (e + r)
        for _ in range(20):                                    # take f and g into the kernel, then plain scaling steps
            M = np.exp(np.clip(K + f[:, None] + g, -700, 300))
            x, y = np.ones(n), np.ones(m)
            for _ in range(25):
                x = np.exp(-w * np.log(M @ y + 1e-300) - (1 - w) * f)
                new = np.exp(-w * np.log(x @ M + 1e-300) - (1 - w) * g)
                move, y = np.abs(np.log(new / y)).max(), new
            f, g = f + np.log(x), g + np.log(y)
            if move < 1e-3:
                break
        H = np.exp(np.clip(K + f[:, None] + g, -700, 50))
        H *= np.sqrt(mass / H.sum())
        moved, G = np.abs(H - G).sum() / H.sum(), H
        if moved < 1e-3:
            break
    p, q = G.argmax(1), G.argmax(0)
    ok = (q[p] == np.arange(n)) & (G.max(1) > 0)
    return np.where(ok, p, -1), it + 1


def rows_of(X, R, what, rng):
    """SIZE rows, kept in the order of the table: by chance, or those that vary most in both tables"""
    if what == "by chance":
        return np.sort(rng.choice(len(X), SIZE, replace=False))
    k = lambda V: np.argsort(np.argsort(V.std(1)))
    return np.sort(np.argsort(-np.minimum(k(X), k(R)))[:SIZE])


def load(g):
    B2.D = OLD
    return B2.load(g)


def pair(g):
    n, X = load(g)
    rid, R = load(TABLES[g])
    at = {k: i for i, k in enumerate(rid)}
    keep = [i for i, k in enumerate(n) if k in at]
    return [n[i] for i in keep], W.clean(X)[keep], W.clean(R)[[at[n[i]] for i in keep]]


def easy(job):
    """cases that the method should win: a copy of the same data, and two halves of the samples of one table"""
    g, what, eps = job
    n, X, _ = pair(g)
    p = np.random.default_rng(1).permutation(X.shape[1])
    a, b = X[:, p[::2]], X[:, p[1::2]]
    k, t0, out = rows_of(a, b, what, np.random.default_rng(2)), time.time(), {}
    mix = np.random.default_rng(3).permutation(SIZE)
    u = np.random.default_rng(4).random(SIZE)                      # a made-up mass that both halves know: about 10 of 1,000 rows fit
    near = np.abs(u[mix][:, None] - u[None]) < .005
    for name, U, V, gate in (("copy", a[k], a[k], None), ("two halves, with a made-up mass", a[k], b[k], near), ("two halves", a[k], b[k], None)):
        m, it = match(U[mix], V, gate, eps=eps)
        out[name] = [float((m == mix).mean()), float(((m >= 0) & (m != mix)).mean()), it]
    return dict(table=g, rows=what, eps=eps, right_wrong_steps=out, seconds=round(time.time() - t0))


def ceiling(X, R):
    """GromovMatcher's own measure when all other 999 names are already known: how often is the right name the best one?"""
    Dx, Dy = dist(X), dist(R)
    return float(np.mean([np.abs(Dx[i][None] - Dy).mean(1).argmin() == i for i in range(len(Dx))]))


def test(job):
    """rowfix and GromovMatcher get the same 1,000 rows of the table and of the reference"""
    g, what, seed = job
    t0, rng, out = time.time(), np.random.default_rng(seed), {}
    n, X, R = pair(g)
    k = rows_of(X, R, what, rng)
    n, X, R = [n[i] for i in k], X[k], R[k]
    y, at = W.nscore(R.mean(1)), {q: i for i, q in enumerate(n)}
    for kind in KINDS:
        rows, bad = B.damage(kind, n, rng)
        V, true = X[rows], [n[i] for i in rows]
        x, O = W.nscore(V.mean(1)), W.orders(bad)
        level = np.abs(x[:, None] - y[None]) < 1
        order = np.zeros(level.shape, bool)
        for o in O.values():
            c = np.array([at[q] for q in o])
            for d in range(-100, 101):                       # any name within 100 rows, in any order that rowfix knows
                i = np.arange(max(0, -d), min(len(V), len(c) - d))
                order[i, c[i + d]] = True
        gates = {"plain": None, "level": level, "order": order, "level and order": level & order}
        if kind == "random":
            gates = {q: gates[q] for q in ("plain", "level")}  # no order to use
        else:
            gates = {q: gates[q] for q in ("order", "level and order")}
        q = out[kind] = {"nothing": B.score(bad, true), "window by window": B.score(B.by_window(x, dict(zip(n, y)), O), true)}
        for name, gate in gates.items():
            m, _ = match(V, R, gate)
            q["GromovMatcher, " + name] = B.score([n[i] if i >= 0 else None for i in m], true)
        q["rowfix"] = B.score(W.repair(V, bad, R, n, sure=.8)["name"], true)
    for kind in KINDS[:2]:                                     # these two do not look at the row order, so they are run once
        out[kind] |= {a: b for a, b in out["random"].items() if a.endswith(("plain", "level"))}
    return dict(table=g, samples=[X.shape[1], R.shape[1]], rows=what, seed=seed, ceiling=round(ceiling(X, R), 3), right_wrong={k: {a: [round(c, 3) for c in b] for a, b in v.items()} for k, v in out.items()}, seconds=round(time.time() - t0))


if __name__ == "__main__":
    if sys.argv[1] == "test":
        J = [(g, w, 9_700_000 + 10 * i + j) for i, g in enumerate(TABLES) for j, w in enumerate(("most varying", "by chance"))]
        part = OLD / "gromov_parts"  # finished runs are kept, so a stopped test goes on where it was
        part.mkdir(exist_ok=True)
        with ProcessPoolExecutor(4) as ex:
            for q in as_completed([ex.submit(test, j) for j in J if not (part / f"{j[2]}.json").exists()]):
                r = q.result()
                (part / f"{r['seed']}.json").write_text(json.dumps(r))
                print(r["table"], r["rows"], r["seconds"], flush=True)
        res = [json.loads((part / f"{j[2]}.json").read_text()) for j in J]
    if sys.argv[1] == "easy":
        J = [(g, w, e) for g in ("GSE5281",) for w in ("most varying", "by chance") for e in (.005, .002)]
        with ProcessPoolExecutor(4) as ex:
            res = []
            for q in as_completed([ex.submit(easy, j) for j in J]):
                r = q.result()
                res.append(r)
                print(r, flush=True)
    (B.ROOT / f"output/rowfix_vs_gromov_{sys.argv[1]}_2026-12-28.json").write_text(json.dumps(res, indent=1))
