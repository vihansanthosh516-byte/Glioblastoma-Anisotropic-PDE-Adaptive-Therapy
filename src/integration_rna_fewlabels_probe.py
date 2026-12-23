"""PRACTICE ONLY (spent labs GLASS and CPTAC, SIMULATED survival): how much do k true DNA results in the new lab help?
All methods get the same k labels (random patients). Writes output/integration_rna_fewlabels_probe_2026-12-23.json"""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_rna_newlab_test as T
import numpy as np

H, R = T.H, T.R
NAMES = ("em_z_no_labels", "em_z_plus_labels", "labels_only", "recalibrated", "oracle_calibration")
K, BETAS = (20, 40), (0., .6, 1.2)


def one(a):
    seed, lab, beta, k, worlds = a
    rng, (us, ys, zs, _), out = np.random.default_rng(seed), H.load(), []
    U, Y, Z, _ = T.labs()[lab]
    n, st, lg = len(U), lambda q: (q - q.mean()) / q.std(), lambda p: np.log(p / (1 - p))
    c = np.r_[np.zeros(len(us)), np.ones(n)]
    B = H.logit(np.column_stack([st(us), zs]), ys * 1.)
    l0 = np.clip(B[0] + np.column_stack([st(U), Z]) @ B[1:], -6, 6)
    cal = lambda i, prec: H.sig((lambda b: b[0] + b[1] * l0)(H.logit(l0[i, None], Y[i] * 1., prior=np.array([0., 1.]), prec=np.array(prec))))
    for _ in range(worlds):
        x, zz = np.r_[ys, Y] * 1., np.vstack([zs, Z])
        eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
        life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
        d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, U], c=c)
        E, D = R.strata(d)
        P, one_ = R.Pool(d, E, D), np.ones(len(x))
        i = rng.choice(n, k, replace=False)
        known = lambda p: np.where(np.isin(np.arange(n), i), Y * 1., p)
        ref = H.pwe(np.column_stack([x, zz]), E, D, one_)[0][0]
        s = np.r_[np.ones(len(us), bool), np.isin(np.arange(n), i)]
        out.append([R.em_pool(P, H.sig(l0)) - ref, R.em_pool(P, known(H.sig(l0))) - ref, H.pwe(np.column_stack([x, zz])[s], E[s], D[s], np.ones(s.sum()))[0][0] - ref,
                    R.em_pool(P, known(cal(i, [.25, 4.]))) - ref, R.em_pool(P, known(cal(np.arange(n), [1e-3, 1e-3]))) - ref])
    return out


if __name__ == "__main__":
    grid = [(lab, b, k) for lab in T.labs() for b in BETAS for k in K]
    with ProcessPoolExecutor(4) as ex:
        A = np.abs(np.array(list(ex.map(one, [(8_930_000_000 + 1000 * q, *g, 100) for q, g in enumerate(grid)]))))
    res = {}
    for lab in T.labs():
        for k in K:
            res[f"{lab} k={k}"] = dict(zip(NAMES, A[[q for q, g in enumerate(grid) if g[0] == lab and g[2] == k]].mean((0, 1)).round(4).tolist()))
            print(lab, k, res[f"{lab} k={k}"])
    (H.ROOT / "output" / "integration_rna_fewlabels_probe_2026-12-23.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "mean_error": res}, indent=1))
