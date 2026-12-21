"""Simulation for the PAVL candidate. SIMULATED survival only; real label errors.

Each run draws 421 TCGA-LGG tumours with replacement as whole records (WGS label, GISTIC call, array signal, purity,
ploidy), so the error pattern is real. Covariates and survival are simulated (event share 0.245). 100 random patients
are "checked". Distance = |log HR - Cox log HR with the WGS label| in the same patients.
Usage: integration_pavl_gate.py dev|gate. dev: 120 runs per cell, fast rivals. gate: 240 runs per cell, all rivals, new seeds.
"""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace

import integration_real_test_power as P  # sets single-thread BLAS before numpy loads
import numpy as np

import integration_pavl as M
import integration_qba_harness as H
import integration_qba_learn as L
import integration_qba_rivals as R
import integration_wgs_cdkn2a as W

BETAS, WORKERS = (0.5, 1.0, 1.5), 6
CAND = "signal_val"  # frozen before the gate run
MODE = {"dev": (120, 7_800_000_000), "gate": (240, 7_900_000_000)}


def records(project="TCGA-LGG"):
    D = W.ROOT / "data" / "external" / "cbioportal_lgg"
    S = {r["sampleId"]: float(r["value"]) for r in json.loads((D / ("log2cna_raw.json" if project == "TCGA-LGG" else "log2cna_raw_gbm.json")).read_text())}
    G = {r["sampleId"]: r["value"] for r in json.loads((D / "gistic_cdkn2a.json").read_text())}
    pur, out = {}, []
    with W.PUR.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                pur[r["sample"][:16]] = (float(r["purity"]), float(r["ploidy"]))
            except ValueError:
                pass
    for m in json.loads((W.SEG / "manifest.json").read_text())["files"]:
        s = m["sample"]
        if m["project"] == project and s in pur and s[:15] in S:
            lg, (p, q) = W.signal(W.SEG / "seg" / f"{m['id']}.seg.txt")[0], pur[s]
            c = (2 ** lg * (p * q + 2 * (1 - p)) - 2 * (1 - p)) / p
            out.append((c < 0.5, G.get(s[:15]) == -2, S[s[:15]], p, q))
    return np.array(out, float)  # GBM rows: the GISTIC column is not filled


def draw(rng, rec, beta):
    x, w, S, p, q = rec[rng.integers(0, len(rec), len(rec))].T
    n = len(x)
    z = np.column_stack([rng.standard_normal(n), (rng.random(n) < 0.4).astype(float), rng.standard_normal(n)])
    t = rng.exponential(1 / (0.02 * np.exp(beta * x + z @ H.BZ)))
    f, k = rng.exponential(1.0, n), np.linspace(-2, 9, 60)
    c = f * np.exp(np.interp(0.245, [np.mean(t <= f * np.exp(a)) for a in k], k))
    return SimpleNamespace(time=np.minimum(t, c), event=t <= c, x_true=x, x_obs=w, S=S, p=np.minimum(p, 0.99), q=q, z=z,
                           mgmt=z[:, 1], false_event=np.zeros(n, bool))


def job(a):
    beta, seed, reps, full = a
    rng, rec, rows = np.random.default_rng(seed), records(), []
    g = records("TCGA-GBM")
    arr = M.mixture(g[:, 2], np.ones(len(g), bool), g[:, 0], want=True)
    for _ in range(reps):
        d = draw(rng, rec, beta)
        val = np.zeros(len(d.time), bool)
        val[rng.choice(len(val), P.N_VAL, replace=False)] = True
        se, sp = P.se_sp(d, val)
        e = {"naive": M.cox1(d, d.x_obs), **M.signal_methods(d, val, se, sp, arr)}
        if full:
            one = H.fit_row(d, H.bias_for(se, sp, 0.0), rng)[None, None, :]
            for k in ("logF22", "rc", "mcsimex", "v10_blend"):
                e[k] = float(H.REGISTRY[k](one, np.array([se]), np.array([sp]))[0])
            rk = R.rake(d, P.FixedVal(val))
            e["rake"], e["valonly"] = rk[0], rk[2]
        ref = M.cox1(d, d.x_true)
        rows.append({k: abs(float(np.clip(v, -5, 5)) - ref) if np.isfinite(v) else np.nan for k, v in e.items()})
    return rows


if __name__ == "__main__":
    mode = sys.argv[1]
    reps, seed = MODE[mode]
    out = L.OUTPUT / f"integration_pavl_{mode}_2026-12-21.json"
    if mode == "gate" and out.exists():
        raise SystemExit("the gate was already run")
    ch = 12
    jobs = [(b, seed + 100 * i + j, reps // ch, mode == "gate") for i, b in enumerate(BETAS) for j in range(ch)]
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(job, jobs))
    names, cells = list(res[0][0]), []
    for i, b in enumerate(BETAS):
        D = np.array([[r[k] for k in names] for c in res[i * ch:(i + 1) * ch] for r in c])
        bad = np.isnan(D)
        D = np.where(bad, np.maximum(D[:, :1], np.nanmax(D, 0)), D)  # rule: a failed fit counts as its worst distance
        cells.append({"beta": b, "failed": dict(zip(names, bad.sum(0).tolist())), "mean": dict(zip(names, D.mean(0).round(4).tolist())),
                      "closer_than_naive": dict(zip(names, (D < D[:, :1]).mean(0).round(3).tolist())),
                      "candidate_minus_other_95CI": {k: np.round(np.mean(D[:, names.index(CAND)] - D[:, j]) + np.array([-1.96, 1.96]) *
                       np.std(D[:, names.index(CAND)] - D[:, j]) / np.sqrt(len(D)), 4).tolist() for j, k in enumerate(names) if k != CAND}})
    avg = {k: round(float(np.mean([c["mean"][k] for c in cells])), 4) for k in names}
    g = {"1_lowest_average": min(avg, key=avg.get) == CAND,
         "2_never_5pct_worse_than_naive": all(c["mean"][CAND] <= 1.05 * c["mean"]["naive"] for c in cells),
         "3_closer_75pct_at_beta1": cells[1]["closer_than_naive"][CAND] >= 0.75}
    out.write_text(json.dumps({"mode": mode, "candidate": CAND, "simulated_survival": True, "reps": reps, "seed": seed, "average": avg,
                               "gate": g, "GATE_PASS": all(g.values()), "cells": cells}, indent=1))
    print("runs", reps, "gate", g)
    print(f"{'method':20s} avg    " + "  ".join(f"b{b}: mean closer" for b in BETAS))
    for k in sorted(avg, key=avg.get):
        print(f"{k:20s} {avg[k]:.4f} " + "  ".join(f"{c['mean'][k]:.4f} {c['closer_than_naive'][k]:.2f} f{c['failed'][k]}" for c in cells))
