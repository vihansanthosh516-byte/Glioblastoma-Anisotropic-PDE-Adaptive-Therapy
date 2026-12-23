"""Second locked test, SIMULATED survival: the robust version of our correction (`flex`, tail 0.2, width 3) on NEW seeds.

Same design and rivals as integration_rna_rivals.py, plus the old `ours` and the average of the two latent-label EMs as rivals,
plus an `unseen` part: sizes, effects and lab changes never used in practice. Rules: paper/integration_rna_rivals2_rules_2026-12-22.md
Modes: smoke | gate2 | unseen
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_rivals as R
import numpy as np
from integration_rna_headroom import flex

H = R.H
OLD, _estimates, _verdict = ("source_only", "naive_pool", "soft_pool", "em_pool", "em_pool_z", "ours", "vibp"), R.estimates, R.verdict
NEW = ("source_only", "naive_pool", "soft_pool", "em_pool", "em_pool_z", "avg_simple", "ours_old", "ours", "vibp")
UNSEEN = {"far_up": (.5, 2.5, 1.2, 0, 1), "wide": (.3, -.5, 1.3, .3, 1), "fewer_loss": (.55, .8, .85, .4, .5), "noisy_down": (.2, -2, .9, .9, 1.5)}
UN, UB = (250, 500), (.25, .75, 1.3)


def estimates(d, slow=True):
    R.PY = OLD
    out, ref = _estimates(d, slow)
    R.PY = NEW
    q, s = dict(zip(OLD, out)), d["c"] == 0
    q["ours_old"], q["avg_simple"] = q["ours"], (q["em_pool"] + q["em_pool_z"]) / 2
    E, D = R.strata(d)
    try:
        q["ours"] = flex(R.Pool(d, E, D), d["v"][s], d["x"][s] == 1, d["z"][s], d["v"][~s], d["z"][~s])
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        q["ours"] = np.nan
    return [q[m] if np.isfinite(q[m]) else np.nan for m in NEW], ref


def verdict(cells, A, slow):
    r = _verdict(cells, A, slow)
    simple = [m for m in r["ours_against"] if m not in R.SOFT]
    best = min(simple, key=lambda m: r["ours_against"][m]["rival"])
    grp = lambda m, n, b: np.mean([c["mean_error"][m] for c in cells if c["n"] == n and c["log_hr"] == b])
    r["best_simple_rival"] = best
    r["worst_group_vs_best_simple"] = float(max(grp("ours", n, b) / grp(best, n, b) for n in H.NS for b in H.BETAS))
    r["rules"]["2b_5pct_better_than_best_simple_rival"] = r["ours_against"][best]["gain"] >= .05
    r["rules"]["4_never_10pct_worse_in_any_size_effect_group"] = r["worst_group_vs_best_simple"] <= 1.10
    r["PASS"] = all(r["rules"].values())
    return r


R.PY, R.METHODS, R.estimates, R.verdict = NEW, NEW + ("cnvassoc",), estimates, verdict


def unseen_job(a):
    seed, n, beta, sc, worlds = a
    H.SCEN = UNSEEN
    rng, data, out = np.random.default_rng(seed), H.load(), []
    for _ in range(worlds):
        q, ref = estimates(R.make(rng, data, n, beta, sc), False)
        out.append(np.array(q[:-1]) - ref)
    return out


def unseen(base=8_890_000_000, worlds=80):
    grid = [(n, b, s) for n in UN for b in UB for s in UNSEEN]
    t0 = time.time()
    with ProcessPoolExecutor(2) as ex:
        A = np.array(list(ex.map(unseen_job, [(base + 1000 * k, *g, worlds) for k, g in enumerate(grid)])))
    err, names, rng = np.abs(A), NEW[:-1], np.random.default_rng(1)
    failed = np.isnan(err).sum((0, 1)).tolist()
    err = np.where(np.isnan(err), np.nanmax(err, 2, keepdims=True), err)
    boot = np.array([np.mean([c[rng.integers(0, worlds, worlds)].mean(0) for c in err], 0) for _ in range(1000)])
    m, i = err.mean((0, 1)), names.index("ours")
    g = {n: {"mean_error": float(m[j]), "gain": float(1 - m[i] / m[j]), "ci95": np.percentile(1 - boot[:, i] / boot[:, j], [2.5, 97.5]).tolist()} for j, n in enumerate(names)}
    res = {"simulated_survival": True, "seed": base, "worlds_per_cell": worlds, "seconds": round(time.time() - t0), "failed": dict(zip(names, failed)), "methods": g,
           "rule_5_better_than_every_simple_rival": all(v["ci95"][0] > 0 for n, v in g.items() if n != "ours"),
           "cells": [{"n": c[0], "log_hr": c[1], "scenario": c[2], "mean_error": dict(zip(names, e.mean(0).tolist()))} for c, e in zip(grid, err)]}
    (H.ROOT / "output" / "integration_rna_rivals2_unseen_2026-12-22.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "cells"}, indent=1))


if __name__ == "__main__":
    {"smoke": lambda: R.run("smoke", 8_879_000_000, 2, 1), "gate2": lambda: R.run("gate2", 8_880_000_000, 80, 10), "unseen": unseen}[sys.argv[1]]()
