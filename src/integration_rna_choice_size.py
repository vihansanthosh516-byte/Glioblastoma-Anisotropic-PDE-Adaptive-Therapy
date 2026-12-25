"""How many patients would settle the patient-choice question? SIMULATED survival only. Real RNA odds, labels, age, IDH of already used patients
(155 array patients, GLASS, CPTAC; pooled), drawn without replacement. Compares ours with random and with the residual rule.
Usage: seed N datasets groups"""
import os
import sys

os.environ["CHOICE_FAST"] = "1"
from concurrent.futures import ProcessPoolExecutor

import integration_rna_newlab_test as T

LABS = T.labs  # taken before the next import, which points T.labs at the array patients
import integration_rna_choice_real as Z
import numpy as np

Z.WAYS = ("random", "residual", "residual_waves", "ours")
H = Z.H


def pool():
    _, l0, y, z = Z.patients()
    us, ys, zs, _ = H.load()
    st = lambda q: (q - q.mean()) / q.std()
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    L, Y, C = [l0], [y], [z]
    for u, yy, zz, _ in LABS().values():
        L.append(np.clip(B[0] + np.column_stack([st(u), zz]) @ B[1:], -7, 7))
        Y.append(yy)
        C.append(zz[:, [0, 3]])
    return np.concatenate(L), np.concatenate(Y), np.vstack(C)


def sim(a):
    seed, beta, n, B = a
    rng = np.random.default_rng(seed)
    l0, y, z = pool()
    i = rng.choice(len(y), n, replace=False)
    l0, y, z = l0[i], y[i], z[i]
    eta = beta * y + z @ np.array([.35, 1.2]) + .4 * rng.standard_normal(n)
    life, cens = (rng.exponential(1, n) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, n)
    r = Z.summary(*Z.job((seed, B, np.minimum(life, cens), (life <= cens) * 1., l0, y, z)))
    return [(r[w]["mean_error"], r[w]["difference"], r[w]["ci95"][1] < 0) for w in Z.WAYS]


if __name__ == "__main__":
    s, n, D, B = map(int, sys.argv[1:5])
    with ProcessPoolExecutor(6) as ex:
        A = np.array(list(ex.map(sim, [(s + q, (0., .3, .6)[q % 3], n, B) for q in range(D)])))
    print("pool", len(pool()[1]), "| N", n, "data sets", D, "groups", B)
    for j, w in enumerate(Z.WAYS):
        print(f"  {w:<15} mean error {A[:, j, 0].mean():.4f}  ours lower in {np.mean(A[:, j, 1] < 0):.2f}  clearly lower in {A[:, j, 2].mean():.2f}")
