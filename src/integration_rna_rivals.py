"""Real rival software against our correction, SIMULATED survival. All methods also get the source cohort with DNA truth AND its survival.

Rivals run with their authors' own code: VIBP (github luyiyun/VIBPs, commit fcf69e3) and CNVassoc 2.2 (CRAN archive). Their code is kept in
data/external/integration_rival_tools (git-ignored) and is not copied here. Run with that folder's venv python.
Error = |method log HR - log HR when the true labels of ALL patients are known|, same covariates, separate baseline per cohort.
Modes: selftest | dev | gate. Rules: paper/integration_rna_rivals_rules_2026-12-22.md
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import csv
import json
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import integration_rna_survival_hard as H

TOOLS = H.ROOT / "data" / "external" / "integration_rival_tools"
sys.path.insert(0, str(TOOLS / "VIBPs" / "src"))
RSCRIPT = "C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
PY = ("source_only", "naive_pool", "soft_pool", "em_pool", "em_pool_z", "ours", "vibp")
METHODS = PY + ("cnvassoc",)
SOFT = ("vibp", "cnvassoc")  # real software: slow, so it gets the first `slow` worlds of each cell; the others get all worlds


def make(rng, data, n, beta, sc):
    """Same design as the earlier gate, plus survival for the source patients (own baseline)."""
    u, y, z, gbm = data
    share, shift, scale, noise, up = H.SCEN[sc]
    i = rng.permutation(len(u))
    src, tgt = i[::2], i[1::2]
    p = np.where(gbm[tgt], share / gbm[tgt].mean(), (1 - share) / (1 - gbm[tgt].mean())) * np.where(y[tgt], up, 1.)
    j = rng.choice(tgt, n, p=p / p.sum())
    k = np.r_[src, j]
    c = np.r_[np.zeros(len(src)), np.ones(n)]
    x, zz = y[k].astype(float), z[k]
    v = np.r_[u[src], shift + scale * u[j] + noise * rng.standard_normal(n)]
    eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(k)) + .3 * rng.standard_normal() * c
    life = (rng.exponential(1, len(k)) / np.exp(eta - 1.2)) ** (1 / 1.3)
    cens = rng.uniform(.3, 5, len(k))
    return dict(t=np.minimum(life, cens), e=(life <= cens).astype(float), x=x, z=zz, v=v, c=c)


def strata(d):
    """piecewise baseline, separate for source and target"""
    s = d["c"] == 0
    n = len(s)
    E, D = np.zeros((n, 10)), np.zeros((n, 10))
    for g, a in ((s, 0), (~s, 5)):
        E[np.ix_(g, range(a, a + 5))], D[np.ix_(g, range(a, a + 5))] = H.pieces(d["t"][g], d["e"][g])
    return E, D


class Pool:
    """survival part shared by the latent methods: source rows with known label, target rows twice (loss, no loss)"""

    def __init__(self, d, E, D):
        self.s = d["c"] == 0
        zt, g = d["z"][~self.s], self.s
        self.zt, self.Et, self.Dt = zt, E[~g], D[~g]
        self.X = np.vstack([np.column_stack([d["x"][g], d["z"][g]])] + [np.column_stack([np.full(len(zt), q), zt]) for q in (1., 0.)])
        self.E, self.D = np.vstack([E[g], self.Et, self.Et]), np.vstack([D[g], self.Dt, self.Dt])

    def fit(self, w, b):
        return H.pwe(self.X, self.E, self.D, np.r_[np.ones(self.s.sum()), w, 1 - w], b, 3)

    def ratio(self, b, h):
        return H.surv_ratio(b, h, self.zt, self.Et, self.Dt)


def em_pool(P, p, iters=80):
    q = np.log(np.clip(p, 1e-3, 1 - 1e-3))
    q = q - np.log(1 - np.exp(q))
    w, b = H.sig(q), None
    for _ in range(iters):
        old = b
        b, h = P.fit(w, b)
        w = H.sig(q + P.ratio(b, h))
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


def ours(P, us, ys, zs, v, z, iters=80):
    """Lab shift and scale, label model with covariates, RNA model with covariates and survival fitted together. One bell curve per group."""
    n = len(v)
    (a1, s1), (a0, s0) = H.lin(zs[ys][:, :0], us[ys]), H.lin(zs[~ys], us[~ys])
    mu, sd = np.column_stack([np.full(n, a1[0]), a0[0] + z @ a0[1:]]), np.array([s1, s0])
    B0 = H.logit(zs, ys.astype(float))
    prec = np.r_[1 / 4, np.full(z.shape[1], 4.)]
    p = H.sig(B0[0] + z @ B0[1:])
    k, sh, B, b, h = 1., float(np.mean(v - p * mu[:, 0] - (1 - p) * mu[:, 1])), B0.copy(), None, None
    for _ in range(iters):
        q = B[0] + z @ B[1:]
        if b is not None:
            q = q + P.ratio(b, h)
        l = -.5 * ((v[:, None] - sh - k * mu) / (k * sd)) ** 2 - np.log(sd)
        w = H.sig(q + l[:, 0] - l[:, 1])
        W = np.column_stack([w, 1 - w]) / (k * sd) ** 2
        S = np.array([[W.sum() + 1 / 9, (W * mu).sum()], [(W * mu).sum(), (W * mu ** 2).sum() + 1 / .09]])
        sh, k = np.linalg.solve(S, [(W * v[:, None]).sum(), (W * mu * v[:, None]).sum() + 1 / .09])
        k = float(np.clip(k, .4, 2))
        B = H.logit(z, w, prior=B0, prec=prec, b=B, steps=3)
        old = b
        b, h = P.fit(w, b)
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


def vibp(d, kind):
    """Authors' code and priors. RNA put on mean 0, SD 1 over all patients (one common change, so the lab shift stays)."""
    from vibps.vibp import VIBPs
    x = np.where(d["c"] == 0, d["x"], np.nan)
    m = VIBPs(surv_method=kind, ci=False, pbar=False)
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        m.fit(x, d["c"], (d["v"] - d["v"].mean()) / d["v"].std(), d["t"], d["e"], d["z"])
    return float(m.params_["estimate"].iloc[0])


def estimates(d, slow=True):
    s = d["c"] == 0
    E, D = strata(d)
    one = np.ones(len(s))
    fit = lambda lab: H.pwe(np.column_stack([lab, d["z"]]), E, D, one)[0][0]
    us, ys, zs, v, z = d["v"][s], d["x"][s] == 1, d["z"][s], d["v"][~s], d["z"][~s]
    st = lambda q: (q - q.mean()) / q.std()
    both = lambda t: np.r_[d["x"][s], t]
    prob = lambda f, g: (lambda B: H.sig(B[0] + np.column_stack([g, z]) @ B[1:]))(H.logit(np.column_stack([f, zs]), ys.astype(float)))
    pz, P = prob(st(us), st(v)), Pool(d, E, D)
    f = {"source_only": lambda: H.pwe(np.column_stack([d["x"][s], zs]), E[s][:, :5], D[s][:, :5], np.ones(s.sum()))[0][0],
         "naive_pool": lambda: fit(both((st(v) <= H.cut(st(us), ys)) * 1.)), "soft_pool": lambda: fit(both(pz)),
         "em_pool": lambda: em_pool(P, prob(us, v)), "em_pool_z": lambda: em_pool(P, pz),
         "vibp": lambda: vibp(d, "wb_gamma_n") if slow else np.nan,  # default version; the other two gave the same answer when converged
         "ours": lambda: ours(P, us, ys, zs, v, z)}
    out = []
    for m in PY:
        try:
            q = f[m]()
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            q = np.nan
        out.append(q if np.isfinite(q) else np.nan)
    return out, fit(d["x"])


def job(a):
    seed, k, n, beta, sc, worlds, slow, tmp = a
    data, rng, out = H.load(), np.random.default_rng(seed), []
    with open(f"{tmp}/cell_{k:02d}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["w", "t", "e", "x", "v", "c", "z1", "z2", "z3", "z4"])
        for i in range(worlds):
            d = make(rng, data, n, beta, sc)
            out.append(estimates(d, i < slow))
            if i < slow:
                w.writerows(np.column_stack([np.full(len(d["t"]), i), d["t"], d["e"], d["x"], d["v"], d["c"], d["z"]]).tolist())
    return k, n, beta, sc, out


def run_r(tmp, ks):
    subprocess.run([RSCRIPT, str(Path(__file__).with_suffix(".R")), str(TOOLS), str(tmp), *map(str, ks)], check=True, capture_output=True, text=True)


def run(mode, base, worlds, slow):
    H.load()
    tmp = TOOLS / f"tmp_{mode}"
    tmp.mkdir(exist_ok=True)
    grid = [(n, b, s) for n in H.NS[::-1] for b in H.BETAS for s in H.SCEN]
    t0 = time.time()
    with ProcessPoolExecutor(3) as ex:
        R = list(ex.map(job, [(base + 1000 * k, k, *g, worlds, slow, str(tmp)) for k, g in enumerate(grid)]))
    t1 = time.time()
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda q: run_r(tmp, q), [range(q, len(grid), 6) for q in range(6)]))
    cells, A = [], []
    for k, n, b, s, out in R:
        with open(tmp / f"cnv_{k:02d}.csv") as f:
            cn = [float(r["est"]) if r["est"] not in ("NA", "NaN", "Inf", "-Inf") else np.nan for r in csv.DictReader(f)]
        cn += [np.nan] * (worlds - slow)
        Q, ref = np.column_stack([np.array([o[0] for o in out], float), cn]), np.array([o[1] for o in out])
        err = np.abs(Q - ref[:, None])
        bad = np.isnan(err)
        err = np.where(bad, np.nanmax(err, 1, keepdims=True), err)  # a failed fit gets the worst error of that world
        for m in SOFT:
            err[slow:, METHODS.index(m)] = np.nan
            bad[slow:, METHODS.index(m)] = False
        A.append(err)
        cells.append({"n": n, "log_hr": b, "scenario": s, "failed": dict(zip(METHODS, bad.sum(0).tolist())), "mean_error": dict(zip(METHODS, np.nanmean(err, 0).tolist())),
                      "median_error": dict(zip(METHODS, np.nanmedian(err, 0).tolist())), "bias": dict(zip(METHODS, np.nanmean(Q - ref[:, None], 0).tolist()))})
    res = {"simulated_survival": True, "mode": mode, "worlds_per_cell": worlds, "worlds_per_cell_real_software": slow, "seed": base, "seconds": [round(t1 - t0), round(time.time() - t1)],
           **verdict(cells, np.array(A), slow), "cells": cells}
    if mode != "smoke":
        (H.ROOT / "output" / f"integration_rna_rivals_{mode}_2026-12-22.json").write_text(json.dumps(res, indent=1))
    show(res)


def verdict(cells, A, slow):
    rng, i = np.random.default_rng(1), METHODS.index("ours")
    gain = {}
    for j, m in enumerate(METHODS):
        if j != i:
            a = A[:, :slow if m in SOFT else None][..., [i, j]]  # always the same worlds for both methods
            boot = np.array([np.mean([c[rng.integers(0, len(c), len(c))].mean(0) for c in a], 0) for _ in range(1000)])
            mn = a.mean((0, 1))
            gain[m] = {"ours": float(mn[0]), "rival": float(mn[1]), "gain": float(1 - mn[0] / mn[1]), "ci95": np.percentile(1 - boot[:, 0] / boot[:, 1], [2.5, 97.5]).tolist()}
    r = {"mean_error": dict(zip(METHODS, np.nanmean(A, (0, 1)).tolist())), "median_error": dict(zip(METHODS, np.nanmedian(A, (0, 1)).tolist())),
         "ours_against": gain, "null_bias_ours": max(abs(c["bias"]["ours"]) for c in cells if c["log_hr"] == 0)}
    r["rules"] = {"1_10pct_better_than_vibp_and_cnvassoc": all(gain[m]["gain"] >= .10 and gain[m]["ci95"][0] > 0 for m in SOFT),
                  "2_better_than_every_other_rival": all(gain[m]["gain"] > 0 and gain[m]["ci95"][0] > 0 for m in gain if m not in SOFT),
                  "3_no_false_effect": r["null_bias_ours"] <= .10}
    r["PASS"] = all(r["rules"].values())
    return r


def show(res):
    c0 = res["cells"]
    print("seconds", res["seconds"], "failed", {m: sum(c["failed"][m] for c in c0) for m in METHODS})
    print(f"{'mean error':<16}{'all':>7}{'median':>8}", *(f"{n}/{b}".rjust(8) for n in H.NS for b in H.BETAS), " |", *(s.rjust(10) for s in H.SCEN))
    for m in METHODS:
        g = lambda f: np.mean([c["mean_error"][m] for c in c0 if f(c)])
        print(f"{m:<16}{res['mean_error'][m]:7.3f}{res['median_error'][m]:8.3f}", *(f"{g(lambda c: c['n'] == n and c['log_hr'] == b):8.3f}" for n in H.NS for b in H.BETAS), " |",
              *(f"{g(lambda c: c['scenario'] == s):10.3f}" for s in H.SCEN))
    print({k: v for k, v in res.items() if k not in ("cells", "mean_error", "median_error")})


def selftest():
    """1. VIBP recovers a known effect on data of its own kind. 2. With perfect RNA all latent methods equal the full-data fit."""
    from vibps.vibp import VIBPs
    rng = np.random.default_rng(3)
    n = 3000
    s, x = np.repeat([0, 1], n // 2), rng.standard_normal(n)
    w = np.where(s == 0, -1 + .75 * x, 1 + 1.25 * x) + .5 * rng.standard_normal(n)
    t, c = rng.exponential(1, n) / np.exp(.7 * x), rng.uniform(0, 5, n)
    m = VIBPs(ci=False, pbar=False)
    m.fit(np.where((s == 0) | (rng.random(n) < .2), x, np.nan), s, w, np.minimum(t, c), (t <= c) * 1.)
    b = float(m.params_["estimate"].iloc[0])
    print("VIBP on its own kind of data: true 0.70, got", round(b, 3))
    assert abs(b - .7) < .12
    d = make(rng, H.load(), 970, 1.0, "same_lab")
    d["v"] = np.where(d["x"] == 1, 2., 9.) + .3 * rng.standard_normal(len(d["x"]))
    q, ref = estimates(d)
    print("perfect RNA: reference", round(ref, 3), dict(zip(PY, np.round(q, 3).tolist())))
    assert abs(q[PY.index("ours")] - ref) < .02 and abs(q[PY.index("em_pool_z")] - ref) < .05


if __name__ == "__main__":
    {"selftest": selftest, "smoke": lambda: run("smoke", 8_849_000_000, 3, 1), "dev": lambda: run("dev", 8_850_000_000, 30, 4),
     "gate": lambda: run("gate", 8_860_000_000, 80, 20)}[sys.argv[1]]()
