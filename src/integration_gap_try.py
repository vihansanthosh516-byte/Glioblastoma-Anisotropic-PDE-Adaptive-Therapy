"""One limited try at the strong-effect gap (paper/integration_gap_try_lock_2026-12-21.md). SIMULATED survival.

Rule "info": check the patient whose true label most reduces the variance of the log HR in the observed information
    I_obs = I_complete - sum over unchecked patients of q(1-q) d d'   (Louis 1982)
q = P(loss | signal, survival, covariates, current fit); d = complete-data score if loss minus score if no loss.
Version 2 also carries the 7 parameters of the signal model (means, spreads, class share), so a check is also worth
what it teaches about the signal. The inverse is updated after each pick (Sherman-Morrison); refit between rounds.
Rivals: random; unsure; impact (Tao, Zeng and Lin 2020, per patient); impact_seq (same rounds); tao (strata of the
signal, equal extreme residual tails, greedy allocation of their expression 3).
Usage: dev | final
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import integration_pavl_gate as G  # sets single-thread BLAS before numpy loads
import numpy as np
from scipy.special import expit

import integration_pavl as M
import integration_qba_harness as H
import integration_qba_learn as L
from integration_qba_correct import _Problem
from integration_target_check import martingale

PLAN = {50: (20, 3), 100: (30, 4)}  # budget: (random pilot, rounds after the pilot)
RULES = ("random", "unsure", "impact", "impact_seq", "tao", "info_v1", "info")
MODE = {"dev": (96, 8_300_000_000), "final": (240, 8_400_000_000)}


def fit(d, val):
    """Signal mixture + latent-label survival fit with the checked labels. Returns the problem, parameters, evidence."""
    f1, f0, w = M.mixture(d.S, val, d.x_true)
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, H.bias_for(0.9, 0.9, 0.0), 6)
    lm = {1: np.log(f1), 0: np.log(f0)}
    prob.log_m = {k: np.where(val, np.where(d.x_true == k, 0.0, -50.0), lm[k]) for k in (0, 1)}
    th = L.fit_penalised(prob, prob.start(), "logF", 2.0)[0]
    return prob, th, w * f1 / (w * f1 + (1 - w) * f0)


def info_parts(prob, th):
    """q, score differences d (n x m) and the expected complete-data information (m x m)."""
    beta, gamma, loglam, alpha = prob.unpack(th)
    lam, zg, a = np.exp(loglam), prob.z @ gamma, prob.zi @ alpha
    cum = prob.expo * lam  # n x K cumulative baseline hazard by piece
    base, ev, n = cum.sum(1), prob.d.astype(float), len(prob.t)
    e1, e0 = np.exp(np.clip(beta + zg, -30, 30)), np.exp(np.clip(zg, -30, 30))
    l1 = a + prob.log_m[1] - e1 * base + ev * beta
    q = expit(l1 - prob.log_m[0] + e0 * base)
    r1, r0 = ev - e1 * base, ev - e0 * base
    diff = np.column_stack([r1, prob.z * (r1 - r0)[:, None], -cum * (e1 - e0)[:, None], prob.zi])
    m, K = len(th), prob.k
    I = np.zeros((m, m))
    for x, wt in ((1.0, q * e1), (0.0, (1 - q) * e0)):
        W = cum * wt[:, None]
        v = np.column_stack([np.full(n, x), prob.z])
        p = v.shape[1]
        I[:p, :p] += (v * W.sum(1)[:, None]).T @ v
        I[:p, p:p + K] += v.T @ W
        I[p:p + K, p:p + K] += np.diag(W.sum(0))
    I = np.triu(I) + np.triu(I, 1).T
    pi = expit(a)
    I[p + K:, p + K:] = (prob.zi * (pi * (1 - pi))[:, None]).T @ prob.zi
    return q, diff, I


def signal_scores(S, m, sd, w):
    """Numerical scores of log f1 and log f0 for the signal parameters (n x 7 each)."""
    ph = np.r_[m, np.log(sd), np.log(w[1] / w[2])]

    def logs(v):
        d = M._norm(S[:, None], v[:3], np.exp(v[3:6]))
        r = expit(v[6])
        return np.log(0.98 * d[:, 0] + M.FLOOR), np.log(0.98 * (d[:, 1] * r + d[:, 2] * (1 - r)) + M.FLOOR)
    s1, s0 = np.empty((len(S), 7)), np.empty((len(S), 7))
    for j in range(7):
        h = np.zeros(7)
        h[j] = 1e-5
        (a1, a0), (b1, b0) = logs(ph + h), logs(ph - h)
        s1[:, j], s0[:, j] = (a1 - b1) / 2e-5, (a0 - b0) / 2e-5
    return s1, s0


def pick_info(prob, th, val, k, sig=None):
    q, D, I = info_parts(prob, th)
    if sig is not None:
        s1, s0 = signal_scores(*sig)
        F = (s1 * q[:, None]).T @ s1 + (s0 * (1 - q)[:, None]).T @ s0 + np.eye(7)  # weak prior on the signal model
        I = np.block([[I, np.zeros((len(I), 7))], [np.zeros((7, len(I))), F]])
        D = np.column_stack([D, s1 - s0])
    w = np.where(val, 0.0, q * (1 - q))
    I = I + 1e-3 * np.eye(len(I))
    I[0, 0] += 0.5  # curvature of the logF(2,2) penalty at 0
    miss = (D * w[:, None]).T @ D
    rho = 1.0
    while np.linalg.eigvalsh(I - rho * miss)[0] < 1e-3 and rho > 0.05:  # keep the information positive definite
        rho *= 0.9
    C, w, out = np.linalg.inv(I - rho * miss), rho * w, []
    for _ in range(k):
        CD = D @ C
        gain = w * CD[:, 0] ** 2 / (1 + w * np.einsum("ij,ij->i", CD, D))
        gain[val] = -1
        gain[out] = -1
        i = int(np.argmax(gain))
        out.append(i)
        c = CD[i]
        C = C - w[i] * np.outer(c, c) / (1 + w[i] * c @ D[i])
    return out


def pick_tao(d, o, val, resid, k):
    """Strata of the signal (5 groups by P(loss | signal)); equal numbers from both residual tails; greedy allocation
    of sum over strata of var(X | stratum) * n * var(residual of the chosen patients)."""
    st = np.digitize(o, [0.02, 0.1, 0.5, 0.9])
    pools, val = {}, val.copy()
    for s in np.unique(st):
        u = np.flatnonzero((st == s) & ~val)
        pools[s] = list(u[np.argsort(resid[u])])
    vx = {s: max(np.mean(o[st == s]) * (1 - np.mean(o[st == s])), 1e-6) for s in pools}
    crit = lambda v: len(v) * np.var(v) if len(v) > 1 else 0.0
    out = []
    while len(out) < k:
        best = None
        for s, u in pools.items():
            if not u:
                continue
            pair = [u[0], u[-1]] if len(u) > 1 and k - len(out) > 1 else [u[-1] if abs(resid[u[-1]]) > abs(resid[u[0]]) else u[0]]
            have = resid[(st == s) & val]
            g = vx[s] * (crit(np.r_[have, resid[pair]]) - crit(have)) / len(pair)
            if best is None or g > best[0]:
                best = (g, s, pair)
        for i in best[2]:
            pools[best[1]].remove(i)
            val[i] = True
            out.append(i)
    return out


def choose(rng, d, rule, B, order):
    pilot, rounds = PLAN[B]
    val = np.zeros(len(d.time), bool)
    if rule == "random":
        val[order[:B]] = True
        return val
    val[order[:pilot]] = True
    left, mg = B - pilot, martingale(d)
    steps = rounds if rule in ("info", "info_v1", "impact_seq") else 1
    sizes = [left // steps + (i < left % steps) for i in range(steps)]
    for k in sizes:
        if rule in ("info", "info_v1"):
            prob, th, _ = fit(d, val)
            sig = (d.S, *M.mixture(d.S, val, d.x_true, want="all")) if rule == "info" else None
            new = pick_info(prob, th, val, k, sig)
        else:
            f1, f0, w = M.mixture(d.S, val, d.x_true)
            o = w * f1 / (w * f1 + (1 - w) * f0)
            if rule == "tao":
                new = pick_tao(d, o, val, mg, k)
            else:
                s = o * (1 - o) * (1.0 if rule == "unsure" else mg ** 2) + 1e-12 * rng.random(len(o))
                s[val] = -1
                new = np.argsort(-s)[:k]
        val[new] = True
    assert val.sum() == B
    return val


def job(a):
    beta, seed, reps = a
    rng, rec, rows = np.random.default_rng(seed), G.records(), []
    for _ in range(reps):
        d = G.draw(rng, rec, beta)
        ref, order, e = M.cox1(d, d.x_true), rng.permutation(len(d.time)), {"naive": M.cox1(d, d.x_obs)}
        for B in PLAN:
            for rule in RULES:
                e[f"{rule}_{B}"] = float(fit(d, choose(rng, d, rule, B, order))[1][0])
        rows.append([abs(float(np.clip(v, -5, 5)) - ref) for v in e.values()])
    return rows


if __name__ == "__main__":
    mode = sys.argv[1]
    reps, seed = MODE[mode]
    out = L.OUTPUT / f"integration_gap_try_{mode}_2026-12-21.json"
    if mode == "final" and out.exists():
        raise SystemExit("the final run was already done")
    ch = 12
    with ProcessPoolExecutor(G.WORKERS) as ex:
        res = list(ex.map(job, [(b, seed + 100 * i + j, reps // ch) for i, b in enumerate(G.BETAS) for j in range(ch)]))
    X = np.array([[r for c in res[i * ch:(i + 1) * ch] for r in c] for i in range(3)])  # beta x run x method
    names = ["naive"] + [f"{r}_{B}" for B in PLAN for r in RULES]
    cell = {b: dict(zip(names, X[i].mean(0).round(4).tolist())) for i, b in enumerate(G.BETAS)}
    # average over the 2 budgets, run by run (paired), then over the 3 effects
    Y = {r: np.mean([X[:, :, names.index(f"{r}_{B}")] for B in PLAN], 0) for r in RULES}
    avg = {r: float(Y[r].mean()) for r in RULES}
    best = min((r for r in RULES if not r.startswith("info")), key=avg.get)
    ci = {}
    for r in RULES[:-1]:
        D = Y["info"] - Y[r]
        se = np.sqrt(np.sum(D.var(1, ddof=1) / D.shape[1])) / 3
        ci[r] = [round(float(D.mean() - 1.96 * se), 4), round(float(D.mean() + 1.96 * se), 4)]
    ok = {"10pct_lower_than_best_rival": bool(avg["info"] <= 0.9 * avg[best]), "paired_CI_excludes_0": bool(ci[best][1] < 0)}
    out.write_text(json.dumps({"mode": mode, "simulated_survival": True, "reps": reps, "seed": seed, "average": avg, "best_rival": best,
                               "info_minus_rival_95CI": ci, "rules": ok, "PASS": all(ok.values()), "failed": int(np.isnan(X).sum()),
                               "cells": cell, "closer_than_naive": dict(zip(names, (X < X[:, :, :1]).mean((0, 1)).round(3).tolist()))}, indent=1))
    print("reps", reps, "failed", int(np.isnan(X).sum()), "best rival", best, ok)
    for r in sorted(avg, key=avg.get):
        print(f"{r:11s} avg {avg[r]:.4f} | " + " | ".join(f"B{B}: " + " ".join(f"{cell[b][f'{r}_{B}']:.4f}" for b in G.BETAS) for B in PLAN), ci.get(r, ""))
