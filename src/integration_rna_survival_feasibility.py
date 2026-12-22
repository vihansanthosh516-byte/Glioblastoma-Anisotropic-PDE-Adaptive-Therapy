"""Feasibility only, SIMULATED survival. Can a correction beat the plain RNA call when the target cohort has no DNA truth?

Real TCGA pairs (CDKN2A RNA, WGS loss) are split in two. The source half gives the cutoff and calibration. The target cohort is
resampled from the other half. A lab shift is added to the target RNA. Survival is exponential with a chosen log HR.
Error = |method log HR - log HR with the true labels in the same patients|. No real survival value is read.
"""
import csv
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import integration_real_test as T

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "output" / "integration_rna_survival_feasibility_2026-12-22.json"
WORLDS, SEED = 400, 8_800_000_000
METHODS = ("naive_cut", "naive_cut_z", "soft_p", "em_transport", "em_transport_z", "em_target_mix")


def rna(study):
    body = {"entrezGeneIds": [1029], "sampleListId": study + "_all"}
    r = urllib.request.Request(f"https://www.cbioportal.org/api/molecular-profiles/{study}_rna_seq_v2_mrna/molecular-data/fetch",
                               json.dumps(body).encode(), {"Content-Type": "application/json", "Accept": "application/json"})
    x = json.load(urllib.request.urlopen(r, timeout=60))
    return {i["sampleId"][:12]: np.log2(max(float(i["value"]), 0) + 1) for i in x if i["sampleId"].endswith("-01")}


def pairs():
    g, l = rna("gbm_tcga_pan_can_atlas_2018"), rna("lgg_tcga_pan_can_atlas_2018")
    with open(ROOT / "output" / "integration_wgs_cdkn2a_2026-12-21.csv") as f:
        P = [(g[r["pid"]], float(r["c"]) < .5) for r in csv.DictReader(f) if r["pid"] in g and r["c"]]
    P += [(l[r[0][:12]], bool(r[1])) for r in T.labels() if r[0][:12] in l]
    return np.array([a for a, _ in P]), np.array([b for _, b in P])


def cut(u, y):
    c = np.unique(u)
    return c[np.argmax([(u[y] <= t).mean() + (u[~y] > t).mean() for t in c])]


def logistic(u, y, w):
    X, b = np.c_[np.ones(len(u)), u], np.zeros(2)
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ b))
        s = np.linalg.solve((X * (w * p * (1 - p))[:, None]).T @ X + 1e-3 * np.eye(2), X.T @ (w * (y - p)) - 1e-3 * b)
        b += s
        if abs(s).max() < 1e-8:
            break
    return b


def hr(w, t, e):  # log rate ratio with a small constant, so an empty group does not give infinity
    r = lambda v: (v @ e + .5) / (v @ t + .5 * t.sum() / e.sum())
    return np.log(r(w) / r(1 - w))


def em(p, t, e):
    p, w = np.clip(p, 1e-3, 1 - 1e-3), p
    for _ in range(300):
        a, b = (w @ e + .5) / (w @ t + .5 * t.sum() / e.sum()), ((1 - w) @ e + .5) / ((1 - w) @ t + .5 * t.sum() / e.sum())
        o = np.log(p / (1 - p)) + e * np.log(a / b) - (a - b) * t
        new = 1 / (1 + np.exp(-np.clip(o, -30, 30)))
        if abs(new - w).max() < 1e-6:
            break
        w = new
    return np.log(a / b)


def mix(u):  # two normal groups fitted to the target RNA alone; the low group is called the loss group
    m, s, q = np.percentile(u, [25, 75]), np.full(2, u.std() / 2), .5
    for _ in range(200):
        d = np.exp(-.5 * ((u[:, None] - m) / s) ** 2) / s * [q, 1 - q]
        w = d[:, 0] / d.sum(1).clip(1e-300)
        q = np.clip(w.mean(), .02, .98)
        for k, v in enumerate((w, 1 - w)):
            m[k] = v @ u / v.sum()
            s[k] = max(np.sqrt(v @ (u - m[k]) ** 2 / v.sum()), .3)
    return w if m[0] <= m[1] else 1 - w


def world(rng, u, y, n, frac, beta, shift):
    i = rng.permutation(len(u))
    a, b = i[: len(i) // 2], i[len(i) // 2:]
    k = rng.binomial(n, frac)
    j = np.r_[rng.choice(b[y[b]], k), rng.choice(b[~y[b]], n - k)]
    x, v = y[j].astype(float), u[j] + shift
    life, cens = rng.exponential(1 / np.exp(beta * x)), rng.exponential(2.0, n)
    t, e = np.minimum(life, cens), (life <= cens).astype(float)
    ref = hr(x, t, e)
    ys, wt = y[a], np.where(y[a], .5 / y[a].mean(), .5 / (1 - y[a].mean()))
    z = lambda q, base: (q - base.mean()) / base.std()
    c, cz = cut(u[a], ys), cut(z(u[a], u[a]), ys)
    B, Bz = logistic(u[a], ys, wt), logistic(z(u[a], u[a]), ys, wt)
    p, pz = (1 / (1 + np.exp(-(q[0] + q[1] * h))) for q, h in ((B, v), (Bz, z(v, v))))
    est = (hr((v <= c) * 1., t, e), hr((z(v, v) <= cz) * 1., t, e), hr(p, t, e), em(p, t, e), em(pz, t, e), em(mix(v), t, e))
    return np.abs(np.array(est) - ref), ref


def main():
    u, y = pairs()
    res = {"simulated_survival": True, "pairs": len(y), "losses": int(y.sum()), "worlds": WORLDS, "cells": []}
    s = 0
    for n in (119, 970):
        for beta in (.3, 1.0):
            for shift in (0., 1., -1.):
                s += 1
                rng = np.random.default_rng(SEED + s)
                R = [world(rng, u, y, n, .34, beta, shift) for _ in range(WORLDS)]
                E = np.array([r[0] for r in R])
                res["cells"].append({"n": n, "log_hr": beta, "rna_shift_log2": shift, "reference_sd": float(np.std([r[1] for r in R])),
                                     "mean_error": dict(zip(METHODS, E.mean(0).round(4).tolist())),
                                     "closer_than_naive_cut": dict(zip(METHODS[1:], (E[:, 1:] < E[:, :1]).mean(0).round(3).tolist()))})
    OUT.write_text(json.dumps(res, indent=1))
    print("pairs", len(y), "losses", int(y.sum()))
    print("n logHR shift refSD |", *METHODS)
    for c in res["cells"]:
        print(c["n"], c["log_hr"], c["rna_shift_log2"], round(c["reference_sd"], 2), "|", *c["mean_error"].values(), "| closer:", *c["closer_than_naive_cut"].values())


if __name__ == "__main__":
    main()
