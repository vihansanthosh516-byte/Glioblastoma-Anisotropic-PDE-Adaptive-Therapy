"""PRACTICE ONLY: adds the published stratum design (Lotspeich 2024 idea: strata, waves, minimize the variance of the effect), adapted by us to survival.
Strata = died or not x RNA label-odds quartile. Each pick goes to the stratum with the largest mean drop in the variance of the log HR; random patient inside it. It knows RNA quality is uncertain, as ours does."""
import sys

import integration_rna_choice_ablation as A
import integration_rna_choice_practice as C
import numpy as np


def strata(P, l0, f, done, k):
    I, G, m = C.pieces_of(P, l0, f)
    V, got, free, rng = np.linalg.inv(I + 1e-6 * np.eye(len(I))), [], np.ones(len(l0), bool), np.random.default_rng(len(done) + int(1e6 * abs(f[0][0])))
    free[list(done)] = False
    g = np.searchsorted(np.quantile(l0, [.25, .5, .75]), l0) + 4 * (P.Dt.sum(1) > 0)
    for _ in range(k):
        GV = G @ V
        gain = m * GV[:, 0] ** 2 / np.maximum(1 + m * (GV * G).sum(1), 1e-9)
        s = max((q for q in range(8) if (free & (g == q)).any()), key=lambda q: gain[free & (g == q)].mean())
        j = free & (g == s)
        M, GG = m[j].mean(), (m[j, None] * G[j]).T @ G[j] / j.sum()  # expected information of a random patient of this stratum
        V = np.linalg.inv(np.linalg.inv(V) + GG)
        i = int(rng.choice(np.flatnonzero(j)))
        free[i] = False
        got.append(i)
    return got


A.RULES["strata_waves"] = strata


if __name__ == "__main__":
    A.WAYS = ("strata_waves", "cvar_waves")
    from concurrent.futures import ProcessPoolExecutor
    base, worlds = int(sys.argv[1]), int(sys.argv[2])
    grid = [(lab, b, r) for lab in A.T.labs() for b in C.BETAS for r in range(2)]
    with ProcessPoolExecutor(6) as ex:
        X = np.abs(np.array(list(ex.map(A.one, [(base + 1000 * q, g[0], g[1], worlds) for q, g in enumerate(grid)]))))
    rng = np.random.default_rng(1)
    for lab in list(A.T.labs()) + ["both"]:
        e = X[[q for q, g in enumerate(grid) if lab in (g[0], "both")]]
        t = np.array([[c[rng.integers(0, worlds, worlds)].mean(0) for c in e] for _ in range(300)]).mean(1)
        for j, q in enumerate(A.WAYS):
            print(lab, q, e.mean((0, 1))[j].round(4), "cvar lower %", (100 * (1 - e.mean((0, 1))[-1] / e.mean((0, 1))[j])).round(1), np.percentile(100 * (1 - t[:, -1] / t[:, j]), [2.5, 97.5], axis=0).round(1).tolist())
