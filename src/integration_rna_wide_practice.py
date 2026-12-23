"""Practice, SIMULATED survival: every world gets its own random lab change, size and effect (TCGA patients only).
Goal: a version that does not depend on the few lab changes used before. Half of the worlds choose, the other half check.
Usage: integration_rna_wide_practice.py [worlds]"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_rivals as R
import numpy as np
from integration_rna_headroom import flex

H = R.H
SIMPLE = ("soft_pool", "em_pool", "em_pool_z", "avg_simple")
OURS = {"flex": {}, "tail10": dict(tail=.1), "tail30": dict(tail=.3), "wide4": dict(wide=4.), "power70": dict(tail=1e-6, temper=.7), "tail20_p80": dict(temper=.8), "learned_cal": dict(learn=True, temper="cal")}
NAMES = SIMPLE + tuple(OURS) + ("flex+emz", "flex+emz+soft", "tail10+emz", "learned_cal+emz", "flex+soft")


def one(seed):
    rng, data = np.random.default_rng(seed), H.load()
    n, beta = int(rng.choice([119, 250, 500, 970])), float(rng.uniform(0, 1.4))
    sc = (rng.uniform(.2, .75), rng.uniform(-2.5, 2.5), rng.uniform(.7, 1.3), rng.uniform(0, .9), np.exp(rng.uniform(-.9, .9)))
    H.SCEN["random"] = sc
    d = R.make(rng, data, n, beta, "random")
    s = d["c"] == 0
    E, D = R.strata(d)
    us, ys, zs, v, z = d["v"][s], d["x"][s] == 1, d["z"][s], d["v"][~s], d["z"][~s]
    st = lambda q: (q - q.mean()) / q.std()
    prob = lambda f, g: (lambda B: H.sig(B[0] + np.column_stack([g, z]) @ B[1:]))(H.logit(np.column_stack([f, zs]), ys.astype(float)))
    P, pz, w = R.Pool(d, E, D), prob(st(us), st(v)), np.ones(len(s))
    fit = lambda lab: H.pwe(np.column_stack([lab, d["z"]]), E, D, w)[0][0]
    q = {"soft_pool": fit(np.r_[d["x"][s], pz]), "em_pool": R.em_pool(P, prob(us, v)), "em_pool_z": R.em_pool(P, pz)}
    q["avg_simple"] = (q["em_pool"] + q["em_pool_z"]) / 2
    for m, a in OURS.items():
        q[m] = flex(P, us, ys, zs, v, z, **a)
    t = {"emz": "em_pool_z", "soft": "soft_pool"}
    for m in NAMES[len(SIMPLE) + len(OURS):]:
        q[m] = np.mean([q[t.get(p, p)] for p in m.split("+")])
    ref = fit(d["x"])
    return [q[m] - ref for m in NAMES] + [n, beta, *sc]


def main(worlds):
    t0 = time.time()
    with ProcessPoolExecutor(4) as ex:
        A = np.array(list(ex.map(one, range(8_900_000_000, 8_900_000_000 + worlds), chunksize=20)))
    err, X, k = np.abs(A[:, :len(NAMES)]), A[:, len(NAMES):], worlds // 2
    print("seconds", round(time.time() - t0))
    groups = {"n<=250": X[:, 0] <= 250, "n>=500": X[:, 0] >= 500, "b<.7": X[:, 1] < .7, "b>.7": X[:, 1] >= .7, "less loss": X[:, 6] < 1, "more loss": X[:, 6] >= 1, "|shift|>1.2": abs(X[:, 3]) > 1.2, "noise>.45": X[:, 5] > .45}
    print(f"{'':<17}{'choose':>8}{'check':>8}  vs best simple in check (95%)", *(g.rjust(11) for g in groups))
    rng, best = np.random.default_rng(1), min(range(4), key=lambda j: err[k:, j].mean())
    ix = rng.integers(k, worlds, (1000, worlds - k))
    out = {}
    for j, m in enumerate(NAMES):
        ci = np.percentile(1 - err[ix, j].mean(1) / err[ix, best].mean(1), [2.5, 97.5])
        out[m] = {"choose": err[:k, j].mean(), "check": err[k:, j].mean(), "gain": 1 - err[k:, j].mean() / err[k:, best].mean(), "ci95": ci.tolist(), "bias": A[:, j].mean()}
        print(f"{m:<17}{out[m]['choose']:8.4f}{out[m]['check']:8.4f}  {100 * out[m]['gain']:5.1f}% ({100 * ci[0]:.1f} to {100 * ci[1]:.1f})".ljust(64), *(f"{err[g, j].mean():11.3f}" for g in groups.values()))
    (H.ROOT / "output" / "integration_rna_wide_practice_2026-12-22.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "worlds": worlds, "best_simple": NAMES[best], "methods": out}, indent=1, default=float))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2000)
