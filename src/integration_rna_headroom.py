"""How much better can ANY correction get? SIMULATED survival, practice seeds only (not the spent gate seeds).

Same worlds design as integration_rna_rivals.py. Adds oracles, which use facts no real method has:
  oracle_lab    latent-label EM, but the true lab shift and scale are undone first
  oracle_prob   latent-label EM, with label probabilities fitted on the TRUE target labels (RNA + covariates)
and practice candidates. Error = |method log HR - log HR with all true labels|.
Usage: integration_rna_headroom.py [worlds] [seed base]
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_rivals as R
import numpy as np

H = R.H


def gen_prob(us, ys, zs, v, z, sh, k, B, tail):
    """ours' RNA model as label log odds; a wide 'odd patient' part of weight `tail` in each group limits the pull of extreme RNA"""
    (a1, s1), (a0, s0) = H.lin(zs[ys][:, :0], us[ys]), H.lin(zs[~ys], us[~ys])
    mu = np.column_stack([np.full(len(v), a1[0]), a0[0] + z @ a0[1:]])
    return mu, np.array([s1, s0])


def robust(P, us, ys, zs, v, z, tail=.1, wide=3., disc=False, iters=80):
    """`ours` with a wide second bell curve in each group (weight tail). disc=True: lab shift and scale from the RNA model,
    but label odds from the source logistic model on the realigned RNA, plus the fitted move of the label share."""
    n = len(v)
    mu, sd = gen_prob(us, ys, zs, v, z, 0, 1, None, tail)
    B0 = H.logit(zs, ys.astype(float))
    prec = np.r_[1 / 4, np.full(z.shape[1], 4.)]
    p = H.sig(B0[0] + z @ B0[1:])
    k, sh, B, b, h = 1., float(np.mean(v - p * mu[:, 0] - (1 - p) * mu[:, 1])), B0.copy(), None, None
    C = H.logit(np.column_stack([us, zs]), ys.astype(float))
    S = np.column_stack([sd[0], sd[0] * wide, sd[1], sd[1] * wide])[0]
    lq = np.log([1 - tail, tail, 1 - tail, tail])
    M = mu[:, [0, 0, 1, 1]]
    for _ in range(iters):
        surv = 0 if b is None else P.ratio(b, h)
        q = B[0] + z @ B[1:] + surv
        l = -.5 * ((v[:, None] - sh - k * M) / (k * S)) ** 2 - np.log(S) + lq
        l[:, :2] += q[:, None]
        G = np.exp(l - l.max(1, keepdims=True))
        G /= G.sum(1, keepdims=True)
        w = G[:, 0] + G[:, 1]
        W = G / (k * S) ** 2
        A = np.array([[W.sum() + 1 / 9, (W * M).sum()], [(W * M).sum(), (W * M ** 2).sum() + 1 / .09]])
        sh, k = np.linalg.solve(A, [(W * v[:, None]).sum(), (W * M * v[:, None]).sum() + 1 / .09])
        k = float(np.clip(k, .4, 2))
        B = H.logit(z, w, prior=B0, prec=prec, b=B, steps=3)
        if disc:
            w = H.sig(C[0] + C[1] * (v - sh) / k + z @ C[2:] + (B - B0)[0] + z @ (B - B0)[1:] + surv)
        old = b
        b, h = P.fit(w, b)
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


def contaminated(X, u):
    """bell curve with a wide 'odd patient' part, all learned from the source patients: line, sd, tail weight, tail width"""
    X = np.column_stack([np.ones(len(u)), X])
    c = np.linalg.solve(X.T @ X + 1e-2 * np.eye(X.shape[1]), X.T @ u)
    s, t, w = (u - X @ c).std() * .8, .15, 3.
    for _ in range(200):
        r = u - X @ c
        f1, f0 = t * np.exp(-.5 * (r / (w * s)) ** 2) / w, (1 - t) * np.exp(-.5 * (r / s) ** 2)
        g = f1 / (f0 + f1)
        t = (g.sum() + 2) / (len(u) + 10)
        W = (1 - g) + g / w ** 2
        c = np.linalg.solve((X * W[:, None]).T @ X + 1e-2 * np.eye(X.shape[1]), X.T @ (W * u))
        r = u - X @ c
        s = np.sqrt((W @ r ** 2) / len(u))
        w = float(np.clip(np.sqrt((g @ (r / s) ** 2 + 9 * 2) / (g.sum() + 2)), 1.5, 6))
    return c, s, t, w


def flex(P, us, ys, zs, v, z, learn=False, tail=.2, wide=3., temper=None, iters=80):
    """Robust joint fit. learn: tail weight and width come from the source. temper: power on the RNA evidence ('cal' = learned from the source)."""
    n = len(v)
    if learn:
        par = [contaminated(zs[g][:, :0] if q == 0 else zs[g], us[g]) for q, g in enumerate((ys, ~ys))]
    else:
        par = [(*H.lin(zs[g][:, :0] if q == 0 else zs[g], us[g]), tail, wide) for q, g in enumerate((ys, ~ys))]
    mean = lambda zz: np.column_stack([np.full(len(zz), par[0][0][0]), par[1][0][0] + zz @ par[1][0][1:]])[:, [0, 0, 1, 1]]
    S = np.array([par[0][1], par[0][1] * par[0][3], par[1][1], par[1][1] * par[1][3]])
    lq = np.log([1 - par[0][2], par[0][2], 1 - par[1][2], par[1][2]])
    B0 = H.logit(zs, ys.astype(float))
    prec = np.r_[1 / 4, np.full(z.shape[1], 4.)]
    lse = lambda l: np.logaddexp(l[:, 0], l[:, 1]) - np.logaddexp(l[:, 2], l[:, 3])
    pw = 1. if temper is None else temper
    if temper == "cal":  # how far should the RNA evidence be trusted? slope of the true source label on it, covariates held fixed
        r = lse(-.5 * ((us[:, None] - mean(zs)) / S) ** 2 - np.log(S) + lq)
        c = H.logit(np.column_stack([r, zs]), ys.astype(float), prior=np.r_[0., 1., np.zeros(z.shape[1])], prec=np.r_[1e-4, 4., np.full(z.shape[1], .1)])
        pw = float(np.clip(c[1], .2, 1.2))
    M = mean(z)
    p = H.sig(B0[0] + z @ B0[1:])
    k, sh, B, b, h = 1., float(np.mean(v - p * M[:, 0] - (1 - p) * M[:, 2])), B0.copy(), None, None
    for _ in range(iters):
        q = B[0] + z @ B[1:] + (0 if b is None else P.ratio(b, h))
        l = -.5 * ((v[:, None] - sh - k * M) / (k * S)) ** 2 - np.log(S) + lq
        w = H.sig(q + pw * lse(l))
        a1, a0 = H.sig(l[:, 0] - l[:, 1]), H.sig(l[:, 2] - l[:, 3])
        G = np.column_stack([w * a1, w * (1 - a1), (1 - w) * a0, (1 - w) * (1 - a0)])
        W = G / (k * S) ** 2
        A = np.array([[W.sum() + 1 / 9, (W * M).sum()], [(W * M).sum(), (W * M ** 2).sum() + 1 / .09]])
        sh, k = np.linalg.solve(A, [(W * v[:, None]).sum(), (W * M * v[:, None]).sum() + 1 / .09])
        k = float(np.clip(k, .4, 2))
        B = H.logit(z, w, prior=B0, prec=prec, b=B, steps=3)
        old = b
        b, h = P.fit(w, b)
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


NAMES = ("soft_pool", "em_pool", "em_pool_z", "avg_simple", "ours", "oracle_prob", "tail20", "tail30", "tail40", "learned", "cal", "tail20_cal", "learned_cal", "power50", "power70",
         "avg_tail20_emz", "avg_cal_emz")


def world(rng, data, n, beta, sc):
    d = R.make(rng, data, n, beta, sc)
    s = d["c"] == 0
    E, D = R.strata(d)
    us, ys, zs, v, z = d["v"][s], d["x"][s] == 1, d["z"][s], d["v"][~s], d["z"][~s]
    st = lambda q: (q - q.mean()) / q.std()
    prob = lambda f, g: (lambda B: H.sig(B[0] + np.column_stack([g, z]) @ B[1:]))(H.logit(np.column_stack([f, zs]), ys.astype(float)))
    P, pz, one = R.Pool(d, E, D), prob(st(us), st(v)), np.ones(len(s))
    fit = lambda lab: H.pwe(np.column_stack([lab, d["z"]]), E, D, one)[0][0]
    X = np.column_stack([v, z])
    C = H.logit(X, d["x"][~s])
    F = lambda **a: flex(P, us, ys, zs, v, z, **a)
    q = {"soft_pool": fit(np.r_[d["x"][s], pz]), "em_pool": R.em_pool(P, prob(us, v)), "em_pool_z": R.em_pool(P, pz), "ours": R.ours(P, us, ys, zs, v, z),
         "oracle_prob": R.em_pool(P, H.sig(C[0] + X @ C[1:])), "tail20": F(), "tail30": F(tail=.3), "tail40": F(tail=.4), "learned": F(learn=True),
         "cal": F(tail=1e-6, temper="cal"), "tail20_cal": F(temper="cal"), "learned_cal": F(learn=True, temper="cal"), "power50": F(tail=1e-6, temper=.5), "power70": F(tail=1e-6, temper=.7)}
    q["avg_simple"] = (q["em_pool"] + q["em_pool_z"]) / 2
    q["avg_tail20_emz"], q["avg_cal_emz"] = (q["tail20"] + q["em_pool_z"]) / 2, (q["cal"] + q["em_pool_z"]) / 2
    return [q[m] - fit(d["x"]) for m in NAMES]


def job(a):
    seed, n, beta, sc, worlds = a
    rng, data = np.random.default_rng(seed), H.load()
    return [world(rng, data, n, beta, sc) for _ in range(worlds)]


def main(worlds, base):
    grid = [(n, b, s) for n in H.NS for b in H.BETAS for s in H.SCEN]
    t0 = time.time()
    with ProcessPoolExecutor(3) as ex:
        A = np.array(list(ex.map(job, [(base + 1000 * k, *g, worlds) for k, g in enumerate(grid)])))  # cell, world, method
    err, rng = np.abs(A), np.random.default_rng(1)
    boot = np.array([np.mean([c[rng.integers(0, worlds, worlds)].mean(0) for c in err], 0) for _ in range(1000)])
    m = err.mean((0, 1))
    pick = lambda f: [i for i, g in enumerate(grid) if f(g)]
    cols = [(f"{n}/{b}", pick(lambda g: g[0] == n and g[1] == b)) for n in H.NS for b in H.BETAS] + [(s, pick(lambda g: g[2] == s)) for s in H.SCEN]
    print("seconds", round(time.time() - t0), "worlds per cell", worlds, "seed", base)
    print(f"{'mean error':<14}{'all':>7}  lower than em_pool (95%)     ", *(c.rjust(10) for c, _ in cols))
    out = {}
    for j, name in enumerate(NAMES):
        ci = np.percentile(1 - boot[:, j] / boot[:, 1], [2.5, 97.5])
        out[name] = {"mean_error": float(m[j]), "gain_vs_em_pool": float(1 - m[j] / m[1]), "ci95": ci.tolist(), "groups": {c: float(err[i][..., j].mean()) for c, i in cols},
                     "bias": {c: float(A[i][..., j].mean()) for c, i in cols}}
        print(f"{name:<14}{m[j]:7.4f}  {100 * (1 - m[j] / m[1]):6.1f}% ({100 * ci[0]:.1f} to {100 * ci[1]:.1f})".ljust(52), *(f"{err[i][..., j].mean():10.3f}" for _, i in cols))
        print(f"{'  bias':<52}", *(f"{A[i][..., j].mean():10.3f}" for _, i in cols))
    (H.ROOT / "output" / "integration_rna_headroom_2026-12-22.json").write_text(json.dumps({"simulated_survival": True, "practice_only": True, "worlds": worlds, "seed": base, "methods": out}, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 40, int(sys.argv[2]) if len(sys.argv) > 2 else 8_870_000_000)
