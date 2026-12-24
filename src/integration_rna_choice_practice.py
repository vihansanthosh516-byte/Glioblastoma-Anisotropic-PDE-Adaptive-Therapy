"""PRACTICE ONLY (spent labs, SIMULATED survival): our way of choosing patients for a DNA test against published ways. Same final estimator for all (`emcal`).
ours (`cvar`): greedy choice that most lowers the variance of the log HR in the joint model of survival, baseline AND the new lab's RNA quality (intercept and slope of the
TCGA label odds, with a prior). A test of patient i adds information w(1-w) g g', g = change in the full score between loss and no loss.
Published ideas: random; case-control balanced over RNA; extreme residuals; influence (one wave; waves of 5, as in multiwave validation).
Usage: python ... [labs file mode] seed_base worlds"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import integration_rna_newlab_test as T
import numpy as np

H, R = T.H, T.R
WAYS, K, BETAS, STEP = ("random", "casecontrol", "residual", "influence", "influence_waves", "cvar", "cvar_waves"), (20, 40), (0., .6, 1.2), 5
PREC = np.array([.25, 4.])


def em(P, l0, y, idx, start=None, iters=60):
    ab, b, known = np.array([0., 1.]) if start is None else start[3], None if start is None else start[0], np.zeros(len(l0), bool)
    known[np.asarray(idx, int)] = True
    fix = lambda w: np.where(known, y * 1., w)
    w = fix(H.sig(l0) if start is None else start[2])
    for _ in range(iters):
        old = b
        b, h = P.fit(w, b)
        ab = H.logit(l0[:, None], w, prior=np.array([0., 1.]), prec=PREC, b=ab, steps=3)
        w = fix(H.sig(ab[0] + ab[1] * l0 + P.ratio(b, h)))
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b, h, w, ab


def pieces_of(P, l0, f):
    """information matrix now (parameters: log HR, covariates, log baseline, RNA intercept and slope) and each patient's label score change"""
    b, h, w, ab = f
    n, q, K_ = len(l0), len(b), len(h)
    W = np.r_[np.ones(int(P.s.sum())), w, 1 - w]
    r = (W * np.exp(P.X @ b))[:, None] * P.E * h
    I = np.zeros((q + K_ + 2, q + K_ + 2))
    I[:q, :q] = P.X.T @ (r.sum(1)[:, None] * P.X) + np.diag(np.r_[1 / 9, np.full(q - 1, 1 / 25)])
    I[:q, q:q + K_] = P.X.T @ r
    I[q:q + K_, :q] = I[:q, q:q + K_].T
    I[q:q + K_, q:q + K_] = np.diag(r.sum(0) + 1e-6)
    L = np.column_stack([np.ones(n), l0])
    pi = H.sig(L @ ab)
    I[-2:, -2:] = L.T @ ((pi * (1 - pi))[:, None] * L) + np.diag(PREC)
    base = np.exp(P.zt @ b[1:])[:, None] * P.Et * h
    H0 = base.sum(1)
    e1 = np.exp(b[0])
    G = np.column_stack([P.Dt.sum(1) - e1 * H0, -((e1 - 1) * H0)[:, None] * P.zt, -(e1 - 1) * base, L])
    m = w * (1 - w)
    return I - G.T @ (m[:, None] * G), G, m


def cvar(P, l0, f, done, k):
    I, G, m = pieces_of(P, l0, f)
    ev, U = np.linalg.eigh((I + I.T) / 2)
    V, got = U @ np.diag(1 / np.maximum(ev, 1e-3)) @ U.T, []
    free = np.ones(len(l0), bool)
    free[list(done)] = False
    for _ in range(k):
        GV = G @ V
        gain = np.where(free, m * GV[:, 0] ** 2 / (1 + m * (GV * G).sum(1)), -1)
        i = int(np.argmax(gain))
        V = V - m[i] * np.outer(GV[i], GV[i]) / (1 + m[i] * GV[i] @ G[i])
        free[i] = False
        got.append(i)
    return got


def influence(P, l0, f, done, k):
    b, h, w, _ = f
    s = np.sqrt(w * (1 - w)) * np.abs(P.Dt.sum(1) - np.exp(b[0] + P.zt @ b[1:]) * (P.Et @ h))
    s[list(done)] = -1
    return np.argsort(-s)[:k].tolist()


def one(a):
    seed, lab, beta, worlds = a
    rng, (us, ys, zs, _), out = np.random.default_rng(seed), H.load(), []
    U, Y, Z, _ = T.labs()[lab]
    n, st = len(U), lambda q: (q - q.mean()) / q.std()
    c = np.r_[np.zeros(len(us)), np.ones(n)]
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    l0 = np.clip(B[0] + np.column_stack([st(U), Z]) @ B[1:], -7, 7)
    for _ in range(worlds):
        x, zz = np.r_[ys, Y] * 1., np.vstack([zs, Z])
        eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
        life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
        d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, U], c=c)
        E, D = R.strata(d)
        P = R.Pool(d, E, D)
        ref, f0, perm = H.pwe(np.column_stack([x, zz]), E, D, np.ones(len(x)))[0][0], em(P, l0, Y, []), rng.permutation(n)
        dead, hi = P.Dt.sum(1) > 0, l0 > np.median(l0)
        cell = [perm[(dead[perm] == p) & (hi[perm] == q)] for p in (True, False) for q in (True, False)]
        cc = [v[r] for r in range(n) for v in cell if r < len(v)]
        mart = P.Dt.sum(1) - np.exp(P.zt @ f0[0][1:]) * (P.Et @ f0[1]) * (1 + f0[2] * (np.exp(f0[0][0]) - 1))
        o = np.argsort(mart)
        tail = [int(v) for p in zip(o, o[::-1]) for v in p]
        lists = {"random": perm.tolist(), "casecontrol": cc, "residual": tail, "influence": influence(P, l0, f0, [], 40), "cvar": cvar(P, l0, f0, [], 40)}
        row = {q: [em(P, l0, Y, v[:k], f0)[0][0] - ref for k in K] for q, v in lists.items()}
        for q, fn in (("influence_waves", influence), ("cvar_waves", cvar)):
            f, done, row[q] = f0, [], []
            for _ in range(K[-1] // STEP):
                done += fn(P, l0, f, done, STEP)
                f = em(P, l0, Y, done, f)
                if len(done) in K:
                    row[q].append(f[0][0] - ref)
        out.append([row[q] for q in WAYS])
    return out


if __name__ == "__main__":
    base, worlds = int(sys.argv[1]), int(sys.argv[2])
    grid = [(lab, b, r) for lab in T.labs() for b in BETAS for r in range(2)]
    with ProcessPoolExecutor(6) as ex:
        A = np.array(list(ex.map(one, [(base + 1000 * q, g[0], g[1], worlds) for q, g in enumerate(grid)])))  # cell, world, way, k
    ref, rng, res = WAYS.index("influence_waves"), np.random.default_rng(1), {}
    for lab in list(T.labs()) + ["both"]:
        e = np.abs(A[[q for q, g in enumerate(grid) if lab in (g[0], "both")]])
        s = A[[q for q, g in enumerate(grid) if lab in (g[0], "both")]]
        print(f"\n{lab}: mean error (bias) with 20 | 40 tests; lower than influence_waves by % [95%] at 40")
        for j, q in enumerate(WAYS):
            t = np.array([[c[rng.integers(0, worlds, worlds)].mean(0) for c in e] for _ in range(300)]).mean(1)
            g = np.percentile(100 * (1 - t[:, j] / t[:, ref]), [2.5, 97.5], axis=0)
            m = e.mean((0, 1))
            res[f"{lab} {q}"] = dict(error=m[j].tolist(), bias=s[:, :, j].mean((0, 1)).tolist(), lower_pct=(100 * (1 - m[j] / m[ref])).tolist(), ci=g.T.tolist())
            print(f"  {q:<16}{m[j, 0]:.4f} ({s[:, :, j, 0].mean():+.3f}) | {m[j, 1]:.4f} ({s[:, :, j, 1].mean():+.3f})   k20 {100 * (1 - m[j, 0] / m[ref, 0]):+.1f} [{g[0, 0]:.1f},{g[1, 0]:.1f}]  k40 {100 * (1 - m[j, 1] / m[ref, 1]):+.1f} [{g[0, 1]:.1f},{g[1, 1]:.1f}]")
    (H.ROOT / "output" / f"integration_rna_choice_practice_{base}.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "results": res}, indent=1))
