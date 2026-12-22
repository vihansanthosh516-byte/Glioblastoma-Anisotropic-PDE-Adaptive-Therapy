"""Harder simulation (SIMULATED survival) of the RNA-label survival correction, with real covariates and more rivals.

Real parts: CDKN2A RNA, WGS loss, age, grade and IDH of TCGA glioma patients. Survival is made up. No real survival value is used.
One half of the patients is the source (RNA + DNA truth). The target is resampled from the other half (RNA only, other lab).
Error = |method log HR - log HR with the true labels in the same target patients, same covariates|.
Modes: selftest | dev | gate. Rules: paper/integration_rna_hard_sim_rules_2026-12-22.md
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import csv
import json
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data" / "external" / "integration_rna_cov.json"
API = "https://www.cbioportal.org/api/"
NS, BETAS = (119, 970), (0.0, 0.5, 1.0)
# name: (GBM share, shift, scale, added noise sd, loss up-weight inside the same covariates)
SCEN = {"same_lab": (.4, 0, 1, 0, 1), "shift_up": (.4, 1.5, 1, 0, 1), "shift_down": (.4, -1.5, 1, 0, 1), "squeeze": (.4, 1, .7, 0, 1),
        "other_mix": (.7, 1, 1, 0, 1), "more_loss": (.4, -1, 1, 0, 2.5), "noisy": (.4, .5, 1, .7, 1)}
METHODS = ("naive_cut", "naive_cut_z", "rc_cut", "mcsimex", "latent_cut", "soft_z", "em_transport", "em_transport_z", "em_transport_r",
           "em_target_mix", "adapt")


# ---------------------------------------------------------------- data (no survival fields are requested)

def call(path, body=None):
    r = urllib.request.Request(API + path, json.dumps(body).encode() if body else None, {"Content-Type": "application/json", "Accept": "application/json"})
    return json.load(urllib.request.urlopen(r, timeout=60))


def fetch():
    import integration_real_test as T
    out = []
    for t, idh_wt, idh_mut in (("gbm", "GBM_IDHwt", ("GBM_IDHmut-non-codel",)), ("lgg", "LGG_IDHwt", ("LGG_IDHmut-codel", "LGG_IDHmut-non-codel"))):
        s = f"{t}_tcga_pan_can_atlas_2018"
        x = call(f"molecular-profiles/{s}_rna_seq_v2_mrna/molecular-data/fetch", {"entrezGeneIds": [1029], "sampleListId": s + "_all"})
        rna = {i["sampleId"][:12]: float(np.log2(max(float(i["value"]), 0) + 1)) for i in x if i["sampleId"].endswith("-01")}
        c = {a: {r["patientId"]: r["value"] for r in call(f"studies/{s}/clinical-data?clinicalDataType={k}&attributeId={a}&pageSize=100000")}
             for k, a in (("PATIENT", "AGE"), ("PATIENT", "SUBTYPE"), ("SAMPLE", "GRADE"))}
        if t == "gbm":
            with open(ROOT / "output" / "integration_wgs_cdkn2a_2026-12-21.csv") as f:
                lab = {r["pid"]: float(r["c"]) < .5 for r in csv.DictReader(f) if r["c"]}
        else:
            lab = {r[0][:12]: bool(r[1]) for r in T.labels()}
        for p, y in lab.items():
            g = {"G2": 0, "G3": 1}.get(c["GRADE"].get(p)) if t == "lgg" else 2
            sub = c["SUBTYPE"].get(p)
            if p in rna and p in c["AGE"] and g is not None and (sub == idh_wt or sub in idh_mut):
                out.append([rna[p], int(y), float(c["AGE"][p]), g, int(sub == idh_wt), int(t == "gbm")])
    CACHE.write_text(json.dumps(out))


def load():
    if not CACHE.exists():
        fetch()
    a = np.array(json.loads(CACHE.read_text()), float)
    z = np.column_stack([(a[:, 2] - a[:, 2].mean()) / a[:, 2].std(), a[:, 3] == 1, a[:, 3] == 2, a[:, 4]]).astype(float)
    return a[:, 0], a[:, 1] == 1, z, a[:, 5] == 1


# ---------------------------------------------------------------- fits

def pieces(t, e, K=5):
    q = np.r_[0, np.quantile(t[e == 1], np.arange(1, K) / K), t.max() + 1e-9]
    E = np.clip(t[:, None] - q[:-1], 0, np.diff(q))
    return E, np.eye(K)[np.clip(np.searchsorted(q, t, "right") - 1, 0, K - 1)] * e[:, None]


def pwe(X, E, D, w, b=None, steps=12):
    """Weighted piecewise-exponential regression, baseline profiled out. Column 0 is the label. Small ridge, the same for all methods."""
    n, p = X.shape
    pen = np.r_[1 / 9, np.full(p - 1, 1 / 25)]
    b = np.zeros(p) if b is None else b
    d, dk = w * D.sum(1), w @ D
    for _ in range(steps):
        r = w * np.exp(np.clip(X @ b, -15, 15))
        S0 = np.maximum(r @ E, 1e-12)
        h = dk / S0
        m = (E.T @ (r[:, None] * X)) / S0[:, None]
        g = d @ X - dk @ m - pen * b
        H = X.T @ ((r * (E @ h))[:, None] * X) - (m * dk[:, None]).T @ m + np.diag(pen)
        s = np.linalg.solve(H, g)
        b = b + np.clip(s, -1.5, 1.5)
        if abs(s).max() < 1e-6:
            break
    r = w * np.exp(np.clip(X @ b, -15, 15))
    return b, dk / np.maximum(r @ E, 1e-12)


def plain(x, z, E, D):
    return pwe(np.column_stack([x, z]), E, D, np.ones(len(x)))[0][0]


def surv_ratio(b, h, z, E, D):
    """log likelihood of loss minus no loss, from survival"""
    H = np.exp(np.clip(z @ b[1:], -15, 15)) * (E @ h)
    return D.sum(1) * b[0] - (np.exp(b[0]) - 1) * H


def sig(q):
    return 1 / (1 + np.exp(-np.clip(q, -30, 30)))


def latent(p, z, E, D, iters=60):
    """standard latent-label EM with fixed prior label probabilities p"""
    n = len(p)
    q = np.log(np.clip(p, 1e-3, 1 - 1e-3))
    q = q - np.log(1 - np.exp(q))
    X, E2, D2 = np.vstack([np.column_stack([np.full(n, v), z]) for v in (1., 0.)]), np.vstack([E, E]), np.vstack([D, D])
    w, b = sig(q), None
    for _ in range(iters):
        old = b
        b, h = pwe(X, E2, D2, np.r_[w, 1 - w], b, 3)
        w = sig(q + surv_ratio(b, h, z, E, D))
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


def logit(X, y, w=None, prior=None, prec=None, b=None, steps=25):
    X = np.column_stack([np.ones(len(X)), X])
    k = X.shape[1]
    w = np.ones(len(X)) if w is None else w
    prior = np.zeros(k) if prior is None else prior
    prec = np.r_[1e-4, np.full(k - 1, .1)] if prec is None else prec
    b = prior.copy() if b is None else b
    for _ in range(steps):
        p = sig(X @ b)
        s = np.linalg.solve((X * (w * p * (1 - p) + 1e-9)[:, None]).T @ X + np.diag(prec), X.T @ (w * (y - p)) - prec * (b - prior))
        b = b + np.clip(s, -2, 2)
        if abs(s).max() < 1e-6:
            break
    return b


def cut(u, y):
    c = np.unique(u)
    f1 = np.searchsorted(np.sort(u[y]), c, "right") / y.sum()
    f0 = np.searchsorted(np.sort(u[~y]), c, "right") / (~y).sum()
    return c[np.argmax(f1 - f0)]


def lin(z, u, w=None):
    X = np.column_stack([np.ones(len(z)), z])
    w = np.ones(len(z)) if w is None else w
    b = np.linalg.solve((X * w[:, None]).T @ X + 1e-2 * np.eye(X.shape[1]), X.T @ (w * u))
    return b, np.sqrt(w @ (u - X @ b) ** 2 / w.sum())


def mix(u):
    m, s, q = np.percentile(u, [25, 75]), np.full(2, u.std() / 2), .5
    for _ in range(100):
        d = np.exp(-.5 * ((u[:, None] - m) / s) ** 2) / s * [q, 1 - q] + 1e-300
        w = d[:, 0] / d.sum(1)
        q = np.clip(w.mean(), .02, .98)
        for k, v in enumerate((w, 1 - w)):
            m[k] = v @ u / v.sum()
            s[k] = max(np.sqrt(v @ (u - m[k]) ** 2 / v.sum()), .3)
    return w if m[0] <= m[1] else 1 - w


def shape(u, z, ridge):
    """RNA given covariates in one source group: a shared line plus a two-part residual (RNA has a long low tail in intact tumors)."""
    n = len(u)
    X = np.column_stack([np.ones(n), z])
    R = np.diag(np.r_[1e-6, np.full(z.shape[1], ridge)])
    c = np.linalg.solve(X.T @ X + R, X.T @ u)
    r = u - X @ c
    m, s, q = np.array([-1., .3]) * r.std(), np.full(2, r.std()), np.array([.3, .7])
    for _ in range(200):
        d = np.exp(-.5 * ((u - X @ c)[:, None] - m) ** 2 / s ** 2) / s * q + 1e-300
        w = d / d.sum(1, keepdims=True)
        q = (w.sum(0) + 2) / (n + 4)
        W = w / s ** 2
        c = np.linalg.solve((X * W.sum(1)[:, None]).T @ X + R, X.T @ (W * (u[:, None] - m)).sum(1))
        r = (u - X @ c)[:, None]
        m = (w * r).sum(0) / (w.sum(0) + 1)
        s = np.sqrt(((w * (r - m) ** 2).sum(0) + 2 * .25) / (w.sum(0) + 2))
    return c, m, s, q


def adapt(us, ys, zs, v, z, E, D, iters=80):
    """Candidate. The source gives RNA given (label, covariates) and label given covariates. In the target, the lab shift, the lab scale,
    the label model and the survival model are fitted together by EM. No DNA result from the target is used."""
    n = len(v)
    par = [shape(us[g], zs[g], r) for g, r in ((ys, 10.), (~ys, .1))]
    mu = np.column_stack([(c[0] + z @ c[1:])[:, None] + m for c, m, _, _ in par])  # columns: loss part 1, 2, intact part 1, 2
    sd, lq = np.concatenate([q[2] for q in par]), np.log(np.concatenate([q[3] for q in par]))
    B0 = logit(zs, ys.astype(float))
    prec = np.r_[1 / 4, np.full(z.shape[1], 1 / .25)]  # label model may move from the source: sd 2 for the level, 0.5 for the slopes
    X, E2, D2 = np.vstack([np.column_stack([np.full(n, q), z]) for q in (1., 0.)]), np.vstack([E, E]), np.vstack([D, D])
    pz = sig(B0[0] + z @ B0[1:])
    em = pz * (mu[:, :2] @ np.exp(lq[:2])) + (1 - pz) * (mu[:, 2:] @ np.exp(lq[2:]))
    k, sh = 1., float(np.mean(v - em))
    B, b, h = B0.copy(), None, None
    for _ in range(iters):
        q = B[0] + z @ B[1:]
        if b is not None:
            q = q + surv_ratio(b, h, z, E, D)
        l = -.5 * ((v[:, None] - sh - k * mu) / (k * sd)) ** 2 - np.log(sd) + lq
        l[:, :2] += q[:, None]
        l -= l.max(1, keepdims=True)
        G = np.exp(l)
        G /= G.sum(1, keepdims=True)
        w = G[:, 0] + G[:, 1]
        W = G / (k * sd) ** 2
        A = np.array([[W.sum() + 1 / 9, (W * mu).sum()], [(W * mu).sum(), (W * mu ** 2).sum() + 1 / .09]])  # shift sd 3, scale sd 0.3 around 1
        sh, k = np.linalg.solve(A, [(W * v[:, None]).sum(), (W * mu * v[:, None]).sum() + 1 / .09])
        k = float(np.clip(k, .4, 2))
        B = logit(z, w, prior=B0, prec=prec, b=B, steps=3)
        old = b
        b, h = pwe(X, E2, D2, np.r_[w, 1 - w], b, 3)
        if old is not None and abs(b[0] - old[0]) < 1e-4:
            break
    return b[0]


def simex(x, z, E, D, se, sp, rng, sims=10):
    P = np.array([[sp, 1 - se], [1 - sp, se]])
    vals, V = np.linalg.eig(P)
    if vals.min() <= .02:
        return np.nan
    lam, est = [0.], [plain(x, z, E, D)]
    for g in (.5, 1., 1.5, 2.):
        Q = np.clip((V * vals ** g) @ np.linalg.inv(V), 0, 1)
        est.append(np.mean([plain((rng.random(len(x)) < np.where(x == 1, Q[1, 1], Q[1, 0])) * 1., z, E, D) for _ in range(sims)]))
        lam.append(g)
    return np.polyval(np.polyfit(lam, est, 2), -1)


# ---------------------------------------------------------------- one world

def world(rng, data, n, beta, sc):
    u, y, z, gbm = data
    share, shift, scale, noise, up = SCEN[sc]
    i = rng.permutation(len(u))
    src, tgt = i[::2], i[1::2]
    p = np.where(gbm[tgt], share / gbm[tgt].mean(), (1 - share) / (1 - gbm[tgt].mean())) * np.where(y[tgt], up, 1.)
    j = rng.choice(tgt, n, p=p / p.sum())
    x, zt = y[j].astype(float), z[j]
    v = shift + scale * u[j] + noise * rng.standard_normal(n)
    eta = beta * x + zt @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(n)  # last term: unmeasured differences between patients
    life = (rng.exponential(1, n) / np.exp(eta - 1.2)) ** (1 / 1.3)
    cens = rng.uniform(.3, 5, n)
    t, e = np.minimum(life, cens), (life <= cens).astype(float)
    E, D = pieces(t, e)
    ref = plain(x, zt, E, D)
    us, ys, zs = u[src], y[src], z[src]
    st = lambda q, base: (q - base.mean()) / base.std()
    a, _ = lin(zs, us)
    rs, rt = us - a[0] - zs @ a[1:], v - a[0] - zt @ a[1:]
    k = rt.std() / rs.std()
    vr = (v - np.mean(v - k * (a[0] + zt @ a[1:]))) / k  # RNA put back on the source scale after the covariates are removed
    prob = lambda f, g: (lambda B: sig(B[0] + np.column_stack([g, zt]) @ B[1:]))(logit(np.column_stack([f, zs]), ys.astype(float)))
    cz = cut(st(us, us), ys)
    call_t, call_s = (st(v, v) <= cz) * 1., st(us, us) <= cz
    se, sp = call_s[ys].mean(), 1 - call_s[~ys].mean()
    pc, pz = prob(call_s * 1., call_t), prob(st(us, us), st(v, v))
    f = {"naive_cut": lambda: plain((v <= cut(us, ys)) * 1., zt, E, D), "naive_cut_z": lambda: plain(call_t, zt, E, D),
         "rc_cut": lambda: plain(pc, zt, E, D), "mcsimex": lambda: simex(call_t, zt, E, D, se, sp, rng),
         "latent_cut": lambda: latent(pc, zt, E, D), "soft_z": lambda: plain(pz, zt, E, D),
         "em_transport": lambda: latent(prob(us, v), zt, E, D), "em_transport_z": lambda: latent(pz, zt, E, D),
         "em_transport_r": lambda: latent(prob(us, vr), zt, E, D), "em_target_mix": lambda: latent(mix(v), zt, E, D),
         "adapt": lambda: adapt(us, ys, zs, v, zt, E, D)}
    out = []
    for m in METHODS:
        try:
            q = f[m]()
        except np.linalg.LinAlgError:
            q = np.nan
        out.append(q if np.isfinite(q) else np.nan)
    return out, ref, x.mean(), e.sum()


DATA = None


def job(a):
    global DATA
    if DATA is None:
        DATA = load()
    seed, n, beta, sc, worlds = a
    rng = np.random.default_rng(seed)
    return n, beta, sc, [world(rng, DATA, n, beta, sc) for _ in range(worlds)]


# ---------------------------------------------------------------- rules (locked in the rules file before the gate)

def verdict(cells):
    rivals = [m for m in METHODS if m != "adapt"]
    mean = {m: float(np.mean([c["mean_error"][m] for c in cells])) for m in METHODS}
    best = min(rivals, key=mean.get)
    ratio = lambda f: float(np.mean([c["mean_error"]["adapt"] for c in cells if f(c)]) / np.mean([c["mean_error"]["naive_cut_z"] for c in cells if f(c)]))
    groups = {f"n{n}_b{b}": ratio(lambda c: c["n"] == n and c["log_hr"] == b) for n in NS for b in BETAS}
    groups.update({s: ratio(lambda c: c["scenario"] == s) for s in SCEN})
    rng, k = np.random.default_rng(1), [METHODS.index("adapt"), METHODS.index(best)]  # bootstrap over worlds inside each cell
    boot = np.array([np.mean([c["_err"][rng.integers(0, len(c["_err"]), len(c["_err"]))][:, k].mean(0) for c in cells], 0) for _ in range(1000)])
    gain_ci = np.percentile(1 - boot[:, 0] / boot[:, 1], [2.5, 97.5]).tolist()
    strong = [c for c in cells if c["n"] == 119 and c["log_hr"] == 1.0]
    null = [c for c in cells if c["log_hr"] == 0.0]
    r = {"mean_error": mean, "best_rival": best, "gain_over_best_rival": 1 - mean["adapt"] / mean[best],
         "worst_group_vs_naive_z": max(groups.values()), "groups_vs_naive_z": groups,
         "worst_cell_vs_naive_z": max(c["mean_error"]["adapt"] / c["mean_error"]["naive_cut_z"] for c in cells), "gain_ci95": gain_ci,
         "closer_than_naive_z_n119_strong": float(np.mean([c["closer_than_naive_z"]["adapt"] for c in strong])),
         "null_bias_adapt": max(abs(c["bias"]["adapt"]) for c in null), "null_bias_naive_z": max(abs(c["bias"]["naive_cut_z"]) for c in null)}
    r["rules"] = {"1_at_least_10pct_better_than_best_rival": r["gain_over_best_rival"] >= .10, "2_never_10pct_worse_than_naive_z_in_any_group": r["worst_group_vs_naive_z"] <= 1.10,
                  "3_closer_in_75pct_at_n119_strong": r["closer_than_naive_z_n119_strong"] >= .75, "4_no_false_effect": r["null_bias_adapt"] <= .15}
    r["PASS"] = all(r["rules"].values())
    return r


def run(mode, base, worlds, workers=2):
    load()
    jobs = [(base + 1000 * k, n, b, s, worlds) for k, (n, b, s) in enumerate((n, b, s) for n in NS[::-1] for b in BETAS for s in SCEN)]
    t0, cells = time.time(), []
    with ProcessPoolExecutor(workers) as ex:
        for n, b, s, R in ex.map(job, jobs):
            Q, ref = np.array([r[0] for r in R], float), np.array([r[1] for r in R])
            err = np.abs(Q - ref[:, None])
            bad = np.isnan(err)
            err = np.where(bad, np.nanmax(err, 1, keepdims=True), err)  # a failed fit gets the worst error of that world
            cells.append({"_err": err, "n": n, "log_hr": b, "scenario": s, "loss_share": float(np.mean([r[2] for r in R])), "deaths": float(np.mean([r[3] for r in R])),
                          "failed": dict(zip(METHODS, bad.sum(0).tolist())), "mean_error": dict(zip(METHODS, err.mean(0).tolist())),
                          "bias": dict(zip(METHODS, np.nanmean(Q - ref[:, None], 0).tolist())),
                          "closer_than_naive_z": dict(zip(METHODS, (err < err[:, [1]]).mean(0).tolist()))})
    res = {"simulated_survival": True, "mode": mode, "worlds_per_cell": worlds, "seed": base, "seconds": round(time.time() - t0), **verdict(cells), "cells": [{k: v for k, v in c.items() if k != "_err"} for c in cells]}
    if mode == "smoke":
        return show(res)
    (ROOT / "output" / f"integration_rna_hard_sim_{mode}_2026-12-22.json").write_text(json.dumps(res, indent=1))
    show(res)


def show(res):
    c0 = res["cells"]
    print("seconds", res["seconds"], "failed fits", {m: sum(c["failed"][m] for c in c0) for m in METHODS if sum(c["failed"][m] for c in c0)})
    print(f"{'mean error':<16}{'all':>7}", *(f"{n}/{b}" .rjust(8) for n in NS for b in BETAS), " |", *(s.rjust(10) for s in SCEN))
    for m in METHODS:
        g = lambda f: np.mean([c["mean_error"][m] for c in c0 if f(c)])
        print(f"{m:<16}{res['mean_error'][m]:7.3f}", *(f"{g(lambda c: c['n'] == n and c['log_hr'] == b):8.3f}" for n in NS for b in BETAS), " |",
              *(f"{g(lambda c: c['scenario'] == s):10.3f}" for s in SCEN))
    print({k: v for k, v in res.items() if k not in ("cells", "mean_error")})


def selftest():
    d = load()
    print("patients", len(d[0]), "losses", int(d[1].sum()), "GBM", int(d[3].sum()), "IDH wildtype", int(d[2][:, 3].sum()))
    rng = np.random.default_rng(1)
    n = 6000
    z = np.column_stack([rng.standard_normal(n), (rng.random((n, 3)) < .4)])
    x = (rng.random(n) < .4) * 1.
    t = rng.exponential(1, n) / np.exp(1.0 * x + z @ [.35, .5, .8, 1.2])
    c = rng.uniform(.2, 3, n)
    E, D = pieces(np.minimum(t, c), (t <= c) * 1.)
    assert abs(plain(x, z, E, D) - 1) < .1, "plain fit does not recover log HR 1"
    noisy = sig((x - .5) * 4 + rng.standard_normal(n))
    assert abs(E.sum() - np.minimum(t, c).sum()) < 1e-6 and D.sum() == (t <= c).sum()
    u = np.where(x == 1, 4., 7 + .5 * z[:, 3]) + rng.standard_normal(n)
    got = adapt(u[:3000], x[:3000] == 1, z[:3000], 1.2 + .8 * u[3000:], z[3000:], E[3000:], D[3000:])
    ref = plain(x[3000:], z[3000:], E[3000:], D[3000:])
    assert abs(got - ref) < .12, (got, ref)
    assert abs(latent(np.where(x == 1, .999, .001), z, E, D) - plain(x, z, E, D)) < .02, "EM with known labels must equal the plain fit"
    t0 = time.time()
    for m in NS:
        world(rng, d, m, 1.0, "shift_up")
        print("n", m, "seconds per world", round(time.time() - t0, 2))
        t0 = time.time()
    print("selftest ok", round(got, 3), round(ref, 3), noisy.shape)


if __name__ == "__main__":
    {"selftest": selftest, "dev": lambda: run("dev2", 8_811_000_000, 20), "smoke": lambda: run("smoke", 8_819_000_000, 2), "gate": lambda: run("gate", 8_820_000_000, 80)}[sys.argv[1]]()
