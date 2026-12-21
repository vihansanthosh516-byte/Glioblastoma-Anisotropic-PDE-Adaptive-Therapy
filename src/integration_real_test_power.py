"""Can a real-data test tell the label-error methods apart? SIMULATED outcomes only; no real survival is read.

Question per method: how close is its log HR (from the noisy label) to the reference Cox log HR (from the true label) in
the SAME patients? Endpoint is overall survival, so p_fp = 0. Se/Sp come from a random 100-patient validation subset
(Beta(1,1) posterior means), the same subset for every method. "rake" and "valonly" use the true labels of that subset.
Settings: GBM = n 281, prevalence 0.598, Se 0.923, Sp 0.912 (output/integration_wgs_cdkn2a_2026-12-21.json);
LGG = n 421, prevalence 0.107 (WGS files; events 0.245 = 126 of 515, GDC count), Se 0.923 assumed, Sp a grid (assumed).
Writes output/integration_real_test_power_2026-12-21.json.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_harness as H
import integration_qba_learn as L
import integration_qba_rivals as R
from integration_qba_core import cox_fit

REPS, SEED, N_VAL = 80, 7_400_000_000, 100
GBM = dict(n=281, prev=0.598, ev=0.84, se=0.923, sp=0.912)
LGG = dict(n=421, prev=0.107, ev=0.245, se=0.923)
CELLS = [("GBM", b, dict(GBM)) for b in (0.0, 0.3)] + \
        [("LGG", b, dict(LGG, sp=sp)) for sp in (0.912, 0.96, 0.985) for b in (0.5, 1.0, 1.5)]
NAMES = ["naive", "logF22", "rc", "mcsimex", "correction", "v10_blend", "mle", "rake", "valonly"]


class FixedVal:
    """Gives rake() the shared validation subset: random(n) is 0 inside it and 1 outside."""
    def __init__(self, val):
        self.u = np.where(val, 0.0, 1.0)

    def random(self, n):
        return self.u


def draw(rng, c, beta):
    n = c["n"]
    x = (rng.random(n) < c["prev"]).astype(float)
    z = np.column_stack([rng.standard_normal(n), (rng.random(n) < 0.4).astype(float), rng.standard_normal(n)])
    t = rng.exponential(1 / (0.02 * np.exp(beta * x + z @ H.BZ)))
    f = rng.exponential(1.0, n)  # follow-up times, scaled so that the event share is close to ev
    s = np.exp(np.interp(c["ev"], [np.mean(t <= f * np.exp(k)) for k in np.linspace(-2, 9, 60)], np.linspace(-2, 9, 60)))
    e = t <= f * s
    w = np.where(rng.random(n) < np.where(x == 1, 1 - c["se"], 1 - c["sp"]), 1 - x, x)
    return SimpleNamespace(time=np.minimum(t, f * s), event=e, x_obs=w, x_true=x, z=z, mgmt=z[:, 1],
                           false_event=np.zeros(n, bool))


def se_sp(d, val):
    x, w = d.x_true[val], d.x_obs[val]
    se = (1 + np.sum((x == 1) & (w == 1))) / (2 + np.sum(x == 1))
    sp = (1 + np.sum((x == 0) & (w == 0))) / (2 + np.sum(x == 0))
    return (se, sp) if se + sp > 1.02 else (max(se, 0.52), max(sp, 0.52))


def estimates(d, val, rng):
    se, sp = se_sp(d, val)
    row = H.fit_row(d, H.bias_for(se, sp, 0.0), rng)[None, None, :]
    e = [float(H.REGISTRY[k](row, np.array([se]), np.array([sp]))[0]) for k in NAMES[:7]]
    rk = R.rake(d, FixedVal(val))
    return e + [rk[0], rk[2]]


def job(a):
    i, reps, seed = a
    _, beta, c = CELLS[i]
    rng = np.random.default_rng(seed)
    out = np.full((reps, len(NAMES) + 1), np.nan)
    for r in range(reps):
        d = draw(rng, c, beta)
        ref = cox_fit(d.time, d.event, np.column_stack([d.x_true, d.z]))
        val = np.zeros(c["n"], bool)
        val[rng.choice(c["n"], N_VAL, replace=False)] = True
        try:
            out[r] = np.r_[ref.beta[0], estimates(d, val, rng)]
        except Exception:  # a failed fit stays NaN and is counted below
            continue
    return out


if __name__ == "__main__":
    k = 4
    jobs = [(i, REPS // k, SEED + 100 * i + j) for i in range(len(CELLS)) for j in range(k)]
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(job, jobs))
    rows = []
    for i, (g, b, c) in enumerate(CELLS):
        a = np.concatenate(res[i * k:(i + 1) * k])
        D = np.abs(np.clip(a[:, 1:], -5, 5) - a[:, :1])
        dn = D[:, :1]
        rows.append({"group": g, "beta": b, "sp": c["sp"], "failed": int(np.isnan(a[:, 0]).sum()),
                     "mean_distance": dict(zip(NAMES, np.round(np.nanmean(D, 0), 3).tolist())),
                     "p_closer_than_naive": dict(zip(NAMES, np.round(np.nanmean(D < dn, 0), 2).tolist())),
                     "p_closest_of_all": dict(zip(NAMES, np.round(np.mean(np.nan_to_num(D, nan=99).argmin(1)[:, None]
                                                                        == np.arange(len(NAMES)), 0), 2).tolist()))})
        print(g, "beta", b, "sp", c["sp"], "failed", rows[-1]["failed"])
        for q in ("mean_distance", "p_closer_than_naive", "p_closest_of_all"):
            print("   ", q[:12], rows[-1][q])
    (L.OUTPUT / "integration_real_test_power_2026-12-21.json").write_text(
        json.dumps({"simulated_outcomes": True, "reps": REPS, "seed": SEED, "n_val": N_VAL, "cells": rows}, indent=1))
