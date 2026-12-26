"""Patient choice on REMBRANDT. Same methods, groups and intervals as src/integration_rna_choice_real.py.
Modes: link (RNA against DNA, no survival) | power SEED DATASETS GROUPS (SIMULATED survival on the real REMBRANDT patients)"""
import os
import sys

if sys.argv[1:2] == ["power"]:
    os.environ["CHOICE_FAST"] = "1"
from concurrent.futures import ProcessPoolExecutor

import integration_rembrandt_data as P
import numpy as np

Z = P.Z
if os.environ.get("CHOICE_FAST"):
    Z.WAYS = ("random", "random2", "residual", "ours")


def sim(a):
    seed, beta, B = a
    _, l0, y, z = P.patients()
    rng, n = np.random.default_rng(seed), len(y)
    eta = beta * y + z @ np.array([.35, 0, .9, .4]) + .4 * rng.standard_normal(n)
    life, cens = (rng.exponential(1, n) / np.exp(eta - .6)) ** (1 / 1.3), rng.uniform(.3, 5, n)
    N, X = Z.job((seed, B, np.minimum(life, cens), (life <= cens) * 1., l0, y, z))
    r = Z.summary(N, X)
    X2 = X.copy()
    X2[:, Z.WAYS.index("ours")] = X[:, Z.WAYS.index("random2")]
    c = Z.summary(N, X2)["random"]["ci95"]
    return [(r[w]["mean_error"], r[w]["difference"], r[w]["ci95"][1] < 0) for w in Z.WAYS] + [(0, 0, c[1] < 0 or c[0] > 0)]


if __name__ == "__main__":
    if sys.argv[1] == "link":
        ids, l0, y, z = P.patients()
        auc = lambda s: float(np.mean([(l0[s & ~y] < v).mean() + .5 * (l0[s & ~y] == v).mean() for v in l0[s & y]]))
        g = z[:, 2] == 1
        print("RNA separates loss from no loss, AUC: all", round(auc(y == y), 3), "| glioblastoma", round(auc(g), 3), "losses", int((g & y).sum()), "of", int(g.sum()))
    if sys.argv[1] == "power":
        s, D, B = map(int, sys.argv[2:5])
        with ProcessPoolExecutor(6) as ex:
            A = np.array(list(ex.map(sim, [(s + q, (0., .3, .6)[q % 3], B) for q in range(D)])))
        print("SIMULATED survival,", D, "data sets,", B, "groups")
        for j, w in enumerate(Z.WAYS):
            print(f"  {w:<10} mean error {A[:, j, 0].mean():.4f}  ours lower in {np.mean(A[:, j, 1] < 0):.2f}  clearly lower in {A[:, j, 2].mean():.2f}")
        print("  false alarm, two random picks:", A[:, -1, 2].mean().round(2))
