"""Post hoc, SIMULATED survival, new seeds. What do the parts of `adapt` add over the closest published idea (VIBP, PMC13130471)?

joint_min  : yes/no version of the VIBP structure in our own code. One bell curve per group, no covariates in the RNA or label model, label share
             fixed at the source value, lab shift and scale fitted together with survival. NOT the published VIBP software (its marker is continuous).
+level     : joint_min, and the label share may move in the target.
+covariates: +level, and age, grade and IDH enter the label model and the RNA model (bell curves).
adapt      : full candidate (two-part RNA shape).
"""
import json
from concurrent.futures import ProcessPoolExecutor

import integration_rna_survival_hard as H
import numpy as np

M = ("soft_z", "em_transport", "em_target_mix", "joint_min", "+level", "+covariates", "adapt")


def joint(us, ys, zs, v, z, E, D, level, cov, iters=80):
    n = len(v)
    A, As = (z, zs) if cov else (z[:, :0], zs[:, :0])
    (a1, s1), (a0, s0) = H.lin(zs[ys][:, :0], us[ys]), H.lin(As[~ys], us[~ys])
    mu, sd = np.column_stack([np.full(n, a1[0]), a0[0] + A @ a0[1:]]), np.array([s1, s0])
    B0 = H.logit(As, ys.astype(float))
    prec = np.r_[1 / 4 if level else 1e6, np.full(A.shape[1], 4.)]
    X, E2, D2 = np.vstack([np.column_stack([np.full(n, q), z]) for q in (1., 0.)]), np.vstack([E, E]), np.vstack([D, D])
    p = H.sig(B0[0] + A @ B0[1:])
    k, sh, B, b, h = 1., float(np.mean(v - p * mu[:, 0] - (1 - p) * mu[:, 1])), B0.copy(), None, None
    for _ in range(iters):
        q = B[0] + A @ B[1:]
        if b is not None:
            q = q + H.surv_ratio(b, h, z, E, D)
        l = -.5 * ((v[:, None] - sh - k * mu) / (k * sd)) ** 2 - np.log(sd)
        w = H.sig(q + l[:, 0] - l[:, 1])
        W = np.column_stack([w, 1 - w]) / (k * sd) ** 2
        S = np.array([[W.sum() + 1 / 9, (W * mu).sum()], [(W * mu).sum(), (W * mu ** 2).sum() + 1 / .09]])
        sh, k = np.linalg.solve(S, [(W * v[:, None]).sum(), (W * mu * v[:, None]).sum() + 1 / .09])
        k = float(np.clip(k, .4, 2))
        B = H.logit(A, w, prior=B0, prec=prec, b=B, steps=3)
        old = b
        b, h = H.pwe(X, E2, D2, np.r_[w, 1 - w], b, 3)
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


FULL = H.adapt
V = {"joint_min": (False, False), "+level": (True, False), "+covariates": (True, True)}


def job(a):
    """The same world is rebuilt from the same seed for every version, because world() only knows the slot called adapt."""
    seed, n, beta, sc, worlds = a
    d, out = H.load(), []
    for i in range(worlds):
        row = {}
        H.METHODS, H.adapt = ("soft_z", "em_transport", "em_target_mix", "adapt"), FULL
        q, ref, *_ = H.world(np.random.default_rng([seed, i]), d, n, beta, sc)
        row.update(zip(H.METHODS, q))
        H.METHODS = ("adapt",)
        for m, (lv, cv) in V.items():
            H.adapt = lambda *x, lv=lv, cv=cv: joint(*x, lv, cv)
            q, r2, *_ = H.world(np.random.default_rng([seed, i]), d, n, beta, sc)
            assert r2 == ref
            row[m] = q[0]
        out.append([abs(row[m] - ref) for m in M])
    return n, beta, sc, out


if __name__ == "__main__":
    H.load()
    J = [(8_840_000_000 + 1000 * k, n, b, s, 25) for k, (n, b, s) in enumerate((n, b, s) for n in H.NS for b in H.BETAS for s in H.SCEN)]
    with ProcessPoolExecutor(2) as ex:
        R = list(ex.map(job, J))
    A = np.array([r[3] for r in R])
    assert np.isfinite(A).all()
    rng, mean = np.random.default_rng(1), A.mean((0, 1))
    boot = np.array([np.mean([c[rng.integers(0, 25, 25)].mean(0) for c in A], 0) for _ in range(1000)])
    i = M.index("adapt")
    res = {"post_hoc": True, "simulated_survival": True, "worlds_per_cell": 25, "mean_error": dict(zip(M, mean.tolist())),
           "adapt_gain_over": {m: {"gain": float(1 - mean[i] / mean[j]), "ci95": np.percentile(1 - boot[:, i] / boot[:, j], [2.5, 97.5]).tolist()}
                               for j, m in enumerate(M) if m != "adapt"},
           "by_scenario": {s: dict(zip(M, np.mean([np.mean(r[3], 0) for r in R if r[2] == s], 0).round(4).tolist())) for s in H.SCEN},
           "by_size_effect": {f"n{n}_b{b}": dict(zip(M, np.mean([np.mean(r[3], 0) for r in R if r[:2] == (n, b)], 0).round(4).tolist())) for n in H.NS for b in H.BETAS}}
    (H.ROOT / "output" / "integration_rna_novelty_ablation_2026-12-22.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=None))
