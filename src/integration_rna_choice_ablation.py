"""PRACTICE ONLY (spent labs, SIMULATED survival): which part of `cvar_waves` matters? New seeds. Same estimator for all.
fixed_waves: same variance rule but it treats the RNA odds from TCGA as exactly right (close to published variance-minimizing designs). anchor_only: only the baseline and covariates are ignored.
Usage: seed_base worlds"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import integration_rna_choice_practice as C
import numpy as np

T, H, R, K, STEP = C.T, C.H, C.R, C.K, C.STEP
WAYS = ("residual_waves", "influence_waves", "fixed_waves", "anchor_only", "cvar_waves")


def rule(keep):
    def f(P, l0, fit, done, k):
        I, G, m = C.pieces_of(P, l0, fit)
        j = keep(len(I))
        V, G, got = np.linalg.inv(I[np.ix_(j, j)] + 1e-6 * np.eye(len(j))), G[:, j], []
        free = np.ones(len(l0), bool)
        free[list(done)] = False
        for _ in range(k):
            GV = G @ V
            i = int(np.argmax(np.where(free, m * GV[:, 0] ** 2 / np.maximum(1 + m * (GV * G).sum(1), 1e-9), -1)))
            V = V - m[i] * np.outer(GV[i], GV[i]) / (1 + m[i] * GV[i] @ G[i])
            free[i] = False
            got.append(i)
        return got
    return f


def residual(P, l0, f, done, k):
    b, h, w, _ = f
    r = P.Dt.sum(1) - np.exp(P.zt @ b[1:]) * (P.Et @ h) * (1 + w * (np.exp(b[0]) - 1))
    o = [int(v) for p in zip(np.argsort(r), np.argsort(-r)) for v in p]
    return [i for i in dict.fromkeys(o) if i not in set(done)][:k]


RULES = dict(residual_waves=residual, influence_waves=C.influence, fixed_waves=rule(lambda n: np.arange(n - 2)), anchor_only=rule(lambda n: np.r_[0, n - 2, n - 1]), cvar_waves=C.cvar)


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
        ref, f0, row = H.pwe(np.column_stack([x, zz]), E, D, np.ones(len(x)))[0][0], C.em(P, l0, Y, []), []
        for q in WAYS:
            f, done, r = f0, [], []
            for _ in range(K[-1] // STEP):
                done = done + RULES[q](P, l0, f, done, STEP)
                f = C.em(P, l0, Y, done, f)
                if len(done) in K:
                    r.append(f[0][0] - ref)
            row.append(r)
        out.append(row)
    return out


if __name__ == "__main__":
    base, worlds = int(sys.argv[1]), int(sys.argv[2])
    grid = [(lab, b, r) for lab in T.labs() for b in C.BETAS for r in range(2)]
    with ProcessPoolExecutor(6) as ex:
        A = np.array(list(ex.map(one, [(base + 1000 * q, g[0], g[1], worlds) for q, g in enumerate(grid)])))
    rng, res = np.random.default_rng(1), {}
    for lab in list(T.labs()) + ["both"]:
        e = np.abs(A[[q for q, g in enumerate(grid) if lab in (g[0], "both")]])
        t = np.array([[c[rng.integers(0, worlds, worlds)].mean(0) for c in e] for _ in range(300)]).mean(1)
        m = e.mean((0, 1))
        print(f"\n{lab}: mean error 20 | 40 tests; cvar_waves lower by % [95%]")
        for j, q in enumerate(WAYS):
            g = np.percentile(100 * (1 - t[:, -1] / t[:, j]), [2.5, 97.5], axis=0)
            res[f"{lab} {q}"] = dict(error=m[j].tolist(), cvar_lower_pct=(100 * (1 - m[-1] / m[j])).tolist(), ci=g.T.tolist())
            print(f"  {q:<16}{m[j, 0]:.4f} | {m[j, 1]:.4f}   k20 {100 * (1 - m[-1, 0] / m[j, 0]):+.1f} [{g[0, 0]:.1f},{g[1, 0]:.1f}]  k40 {100 * (1 - m[-1, 1] / m[j, 1]):+.1f} [{g[0, 1]:.1f},{g[1, 1]:.1f}]")
    (H.ROOT / "output" / f"integration_rna_choice_ablation_{base}.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "results": res}, indent=1))
