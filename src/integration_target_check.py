"""Which patients should get the costly CDKN2A check? SIMULATED survival, real TCGA-LGG label errors.

Two steps: a random pilot, then the rest of the budget goes to chosen patients. Choice rules:
  random   all random (the design in the test rules)
  unsure   largest o(1-o), o = P(loss | raw signal) (idea of active inference, Zrnic and Candes 2024)
  impact   largest o(1-o) * M^2, M = martingale residual of a Cox model without the label (idea of optimal two-phase
           designs, Tao, Zeng and Lin 2020)
Estimators: signal = signal_val (raw signal + checked labels); call = yes/no call + checked labels; swap = plain Cox with
the checked labels swapped in. NOT a new method; the ideas are published. Usage: dev | gate.
Frozen gate candidate: CAND below.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import integration_pavl_gate as G  # sets single-thread BLAS before numpy loads
import numpy as np

import integration_pavl as M
import integration_qba_harness as H
import integration_qba_learn as L
import integration_qba_rivals as R
import integration_real_test_power as P
from integration_qba_core import cox_fit

BUDGETS = {30: 10, 50: 20, 100: 30}  # budget: random pilot size
MODE = {"dev": (120, 8_100_000_000), "gate": (240, 8_200_000_000)}
CAND = "impact_100_call"  # frozen after the dev run, before the gate run


def martingale(d):
    """Martingale residuals of a Cox model with covariates only (Breslow baseline)."""
    b = cox_fit(d.time, d.event, d.z).beta
    r, o = np.exp(d.z @ b), np.argsort(d.time)
    risk = np.cumsum(r[o][::-1])[::-1]
    H = np.empty(len(o))
    H[o] = np.cumsum(d.event[o] / risk)
    return d.event - H * r


def choose(rng, d, rule, budget, pilot_order):
    val = np.zeros(len(d.time), bool)
    if rule == "random":
        val[pilot_order[:budget]] = True
        return val
    val[pilot_order[:BUDGETS[budget]]] = True
    f1, f0, w = M.mixture(d.S, val, d.x_true)
    o = w * f1 / (w * f1 + (1 - w) * f0)
    s = o * (1 - o) * (martingale(d) ** 2 if rule == "impact" else 1.0) + 1e-12 * rng.random(len(o))
    s[val] = -1
    val[np.argsort(-s)[:budget - BUDGETS[budget]]] = True
    return val


def job(a):
    beta, seed, reps, full = a
    rng, rec, rows = np.random.default_rng(seed), G.records(), []
    for _ in range(reps):
        d = G.draw(rng, rec, beta)
        ref, order = M.cox1(d, d.x_true), rng.permutation(len(d.time))
        e, left = {"naive": M.cox1(d, d.x_obs)}, {}
        for B in BUDGETS:
            for rule in ("random", "unsure", "impact"):
                val = choose(rng, d, rule, B, order)
                se, sp = P.se_sp(d, val)
                f1, f0, _ = M.mixture(d.S, val, d.x_true)
                g1, g0 = np.where(d.x_obs == 1, se, 1 - se), np.where(d.x_obs == 1, 1 - sp, sp)
                sw = np.where(val, d.x_true, d.x_obs)
                k = f"{rule}_{B}_"
                e[k + "signal"], e[k + "call"], e[k + "swap"] = M.latent_fit(d, f1, f0, val), M.latent_fit(d, g1, g0, val), M.cox1(d, sw)
                left[k + "wrong_left"] = int(np.sum(sw != d.x_true))
        if full:  # published label-only corrections, with the standard random 100
            val = choose(rng, d, "random", 100, order)
            se, sp = P.se_sp(d, val)
            one = H.fit_row(d, H.bias_for(se, sp, 0.0), rng)[None, None, :]
            for k in ("logF22", "rc", "mcsimex", "v10_blend"):
                e[k] = float(H.REGISTRY[k](one, np.array([se]), np.array([sp]))[0])
            rk = R.rake(d, P.FixedVal(val))
            e["rake"], e["valonly"] = rk[0], rk[2]
        rows.append(({k: abs(float(np.clip(v, -5, 5)) - ref) for k, v in e.items()}, left))
    return rows


if __name__ == "__main__":
    mode = sys.argv[1]
    reps, seed = MODE[mode]
    out = L.OUTPUT / f"integration_target_check_{mode}_2026-12-21.json"
    if mode == "gate" and out.exists():
        raise SystemExit("the gate was already run")
    ch = 12
    jobs = [(b, seed + 100 * i + j, reps // ch, mode == "gate") for i, b in enumerate(G.BETAS) for j in range(ch)]
    with ProcessPoolExecutor(G.WORKERS) as ex:
        res = list(ex.map(job, jobs))
    names, left, cells = list(res[0][0][0]), list(res[0][0][1]), []
    allr = [r for c in res for r in c]
    for i, b in enumerate(G.BETAS):
        D = np.array([[r[0][k] for k in names] for c in res[i * ch:(i + 1) * ch] for r in c])
        c0 = names.index(CAND)
        cells.append({"beta": b, "failed": int(np.isnan(D).sum()), "mean": dict(zip(names, D.mean(0).round(4).tolist())),
                      "closer_than_naive": dict(zip(names, (D < D[:, :1]).mean(0).round(3).tolist())),
                      "candidate_minus_other_95CI": {k: np.round(np.mean(D[:, c0] - D[:, j]) + np.array([-1.96, 1.96]) *
                       np.std(D[:, c0] - D[:, j]) / np.sqrt(len(D)), 4).tolist() for j, k in enumerate(names) if k != CAND}})
    avg = {k: round(float(np.mean([c["mean"][k] for c in cells])), 4) for k in names}
    wrong = {k: round(float(np.mean([r[1][k] for r in allr])), 2) for k in left}
    outside = {k: v for k, v in avg.items() if not k.startswith("impact_")}
    g = {"1_lowest_average_vs_outside_methods": avg[CAND] < min(outside.values()),
         "2_never_5pct_worse_than_naive": all(c["mean"][CAND] <= 1.05 * c["mean"]["naive"] for c in cells),
         "3_closer_75pct_at_beta1": cells[1]["closer_than_naive"][CAND] >= 0.75}
    strict = min(avg, key=avg.get)
    out.write_text(json.dumps({"mode": mode, "candidate": CAND, "simulated_survival": True, "reps": reps, "seed": seed, "average": avg,
                               "wrong_labels_left": wrong, "lowest_of_all_including_siblings": strict, "gate": g, "GATE_PASS": all(g.values()), "cells": cells}, indent=1))
    print("runs", reps, "candidate", CAND, g, "failed", [c["failed"] for c in cells])
    for k in sorted(avg, key=avg.get):
        print(f"{k:20s} {avg[k]:.4f} " + "  ".join(f"{c['mean'][k]:.4f} {c['closer_than_naive'][k]:.2f}" for c in cells))
    print(wrong)
