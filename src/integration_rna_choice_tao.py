"""POST HOC (after the locked test; same patients, new survival draws, SIMULATED survival): the rival missing from that test.
tao = Tao, Zeng, Lin 2020 idea for survival as described in PMC12052069, our own simple version: strata of the cheap covariate (RNA label-odds quartiles); inside each stratum take pairs of
the most extreme martingale residuals; pairs go where (label variance in the stratum) x (squared residuals) is largest. One wave, and waves of 5. Same final estimator."""
import sys

import integration_rna_choice_test as Q
import numpy as np


def tao(P, l0, f, done, k):
    b, h, w, _ = f
    r = P.Dt.sum(1) - np.exp(P.zt @ b[1:]) * (P.Et @ h) * (1 + w * (np.exp(b[0]) - 1))
    g, free, got = np.searchsorted(np.quantile(l0, [.25, .5, .75]), l0), np.ones(len(l0), bool), []
    free[list(done)] = False
    p = Q.H.sig(l0)
    v = [p[g == s].mean() * (1 - p[g == s].mean()) for s in range(4)]
    while len(got) < k:
        best = None
        for s in range(4):
            j = np.flatnonzero(free & (g == s))
            if len(j):
                e = (j[np.argmin(r[j])], j[np.argmax(r[j])])
                c = v[s] * sum((r[i] - r[g == s].mean()) ** 2 for i in e)
                if best is None or c > best[0]:
                    best = (c, e)
        for i in dict.fromkeys(int(i) for i in best[1]):
            got.append(i)
            free[i] = False
    return got[:k]


Q.C.influence = tao  # the one-wave slot `influence` of the test loop now holds tao
Q.WAVE["influence_waves"] = tao
Q.RIVALS = ("residual", "influence", "influence_waves")
Q.WAYS = Q.RIVALS + ("fixed_waves", "ours")
Q.T.labs = Q.fresh  # smoke mode reads T.labs and writes no file; set here so the worker processes see it too

if __name__ == "__main__":
    Q.run(True, 8_960_000_000, int(sys.argv[1]))
    print("NOTE: influence = tao (one wave), influence_waves = tao in waves")
