"""Track C: power calculation for the RNA MGMT caller test (no patient data used).

Simulates binormal scores for a baseline and a new method on a test set of n patients,
with correlation r between the two scores, and applies the locked test:
paired DeLong one-sided z-test of AUC(method) - AUC(baseline) > 0 at alpha 0.05.
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "trackC_mgmt_rna_gate"


def delong_paired(y, s1, s2):
    pos, neg = y == 1, y == 0
    out = []
    for s in (s1, s2):
        xp, xn = s[pos], s[neg]
        cmp = (xp[:, None] > xn[None, :]).astype(float) + 0.5 * (xp[:, None] == xn[None, :])
        out.append((cmp.mean(), cmp.mean(1), cmp.mean(0)))
    (a1, v10_1, v01_1), (a2, v10_2, v01_2) = out
    m, n = pos.sum(), neg.sum()
    s10 = np.cov(np.vstack([v10_1, v10_2]))
    s01 = np.cov(np.vstack([v01_1, v01_2]))
    var = (s10[0, 0] + s10[1, 1] - 2 * s10[0, 1]) / m + (s01[0, 0] + s01[1, 1] - 2 * s01[0, 1]) / n
    return a2 - a1, (a2 - a1) / np.sqrt(max(var, 1e-12))


def power(n, prev, auc0, auc1, r, reps, rng):
    d0, d1 = np.sqrt(2) * norm.ppf(auc0), np.sqrt(2) * norm.ppf(auc1)
    hits = 0
    for _ in range(reps):
        y = (rng.random(n) < prev).astype(int)
        z = rng.multivariate_normal([0, 0], [[1, r], [r, 1]], size=n)
        s0 = z[:, 0] + d0 * y
        s1 = z[:, 1] + d1 * y
        _, zstat = delong_paired(y, s0, s1)
        hits += zstat > norm.ppf(0.95)
    return hits / reps


def main():
    rng = np.random.default_rng(20261211)
    grid = []
    for n in (100, 130, 160):
        for auc0, auc1 in ((0.80, 0.85), (0.80, 0.87), (0.80, 0.90), (0.75, 0.85)):
            for r in (0.6, 0.8):
                grid.append({"n_test": n, "prevalence": 0.45, "auc_baseline": auc0, "auc_method": auc1,
                             "score_correlation": r, "power": power(n, 0.45, auc0, auc1, r, 1000, rng)})
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "power.json").write_text(json.dumps({"seed": 20261211, "reps": 1000, "alpha_one_sided": 0.05,
                                                 "test": "paired DeLong z, method minus baseline", "grid": grid}, indent=1))
    for g in grid:
        print(g)


if __name__ == "__main__":
    main()
