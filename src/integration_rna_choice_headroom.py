"""PRACTICE ONLY (spent labs GLASS and CPTAC, SIMULATED survival): how much can CHOOSING the k patients who get a DNA test help?
Every way of choosing uses the same two estimators: `em` (EM, RNA label odds from TCGA) and `emcal` (EM that also relearns intercept and slope of those odds in the new lab).
Ways: random | uncertain (label odds near 50%) | influence (label doubt times effect of the label on the log HR score, the known two-phase idea) | balanced (even over RNA) |
cheat (knows the true labels: where the guess is most wrong times its effect; NOT usable, only an upper reference). Writes output/integration_rna_choice_headroom_2026-12-23.json"""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_rna_newlab_test as T
import numpy as np

H, R = T.H, T.R
WAYS, EST, K, BETAS, WORLDS = ("none", "random", "uncertain", "balanced", "influence", "cheat"), ("em", "emcal"), (20, 40), (0., .6, 1.2), 150


def em(P, l0, y, idx, recal, iters=60):
    """label odds l0 from the source; known labels at idx; recal: intercept (prior SD 2) and slope (prior SD 0.5) relearned from all patients"""
    ab, b, known = np.array([0., 1.]), None, np.isin(np.arange(len(l0)), idx)
    fix = lambda w: np.where(known, y * 1., w)
    w = fix(H.sig(l0))
    for _ in range(iters):
        old = b
        b, h = P.fit(w, b)
        if recal:
            ab = H.logit(l0[:, None], w, prior=np.array([0., 1.]), prec=np.array([.25, 4.]), b=ab, steps=3)
        w = fix(H.sig(ab[0] + ab[1] * l0 + P.ratio(b, h)))
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0], b, h, w


def one(a):
    seed, lab, beta, k = a
    rng, (us, ys, zs, _), out = np.random.default_rng(seed), H.load(), []
    U, Y, Z, _ = T.labs()[lab]
    n, st = len(U), lambda q: (q - q.mean()) / q.std()
    c = np.r_[np.zeros(len(us)), np.ones(n)]
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    l0 = np.clip(B[0] + np.column_stack([st(U), Z]) @ B[1:], -7, 7)
    for _ in range(WORLDS):
        x, zz = np.r_[ys, Y] * 1., np.vstack([zs, Z])
        eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
        life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
        d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, U], c=c)
        E, D = R.strata(d)
        P = R.Pool(d, E, D)
        ref = H.pwe(np.column_stack([x, zz]), E, D, np.ones(len(x)))[0][0]
        _, b, h, w = em(P, l0, Y, [], False)
        inf = np.abs(P.Dt.sum(1) - np.exp(b[0] + P.zt @ b[1:]) * (P.Et @ h))
        noise = 1e-6 * rng.random(n)
        pick = {"none": [], "random": rng.choice(n, k, replace=False), "uncertain": np.argsort(np.abs(l0) + noise)[:k],
                "balanced": np.argsort(l0)[np.linspace(0, n - 1, k).round().astype(int)], "influence": np.argsort(-np.sqrt(w * (1 - w)) * inf)[:k], "cheat": np.argsort(-np.abs(w - Y) * inf)[:k]}
        out.append([em(P, l0, Y, pick[q], r)[0] - ref for q in WAYS for r in (False, True)])
    return out


if __name__ == "__main__":
    grid = [(lab, b, k) for lab in T.labs() for b in BETAS for k in K]
    with ProcessPoolExecutor(5) as ex:
        A = np.array(list(ex.map(one, [(8_931_000_000 + 1000 * q, *g) for q, g in enumerate(grid)])))
    names, res = [f"{q}_{r}" for q in WAYS for r in EST], {}
    for lab in list(T.labs()) + ["both"]:
        for k in K:
            i = [q for q, g in enumerate(grid) if lab in (g[0], "both") and g[2] == k]
            e = np.abs(A[i])
            res[f"{lab} k={k}"] = {m: [round(float(e[:, :, j].mean()), 4), round(float(e[:, :, j].mean(0).std() / WORLDS ** .5), 4), round(float(A[i][:, :, j].mean()), 4)] for j, m in enumerate(names)}
            print(f"\n{lab} k={k}   (mean error, standard error, bias)")
            for m, v in res[f"{lab} k={k}"].items():
                print(f"  {m:<18}{v}")
    (H.ROOT / "output" / "integration_rna_choice_headroom_2026-12-23.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "mean_error_se_bias": res}, indent=1))
