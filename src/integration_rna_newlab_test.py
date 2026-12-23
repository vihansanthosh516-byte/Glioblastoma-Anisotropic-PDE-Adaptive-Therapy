"""Third locked test of our correction: REAL new labs and patients, SIMULATED survival.

Source: all 504 TCGA patients (RNA, WGS loss, covariates). Target: real RNA, real DNA calls and real covariates of GLASS (no TCGA patients) or CPTAC GBM,
so the lab difference is real and no shift is invented. Only survival is made up (same recipe as before).
`blend` = average of the robust joint fit (`flex`) and the latent-label EM on standardized RNA. Rules: paper/integration_rna_newlab_rules_2026-12-22.md
Modes: check (counts only, no method) | smoke (TCGA stand-in for the new lab) | test
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import integration_rna_rivals as R
import numpy as np
from integration_rna_headroom import flex

H = R.H
FILE = H.ROOT / "data" / "external" / "integration_rna_newlab.json"
SIMPLE = ("source_only", "naive_pool", "soft_pool", "em_pool", "em_pool_z", "avg_simple")
NAMES = SIMPLE + ("ours_old", "flex", "blend")
BETAS, SIZES = (0., .3, .6, 1., 1.3), (0, 500)  # 0 = every patient once; 500 = drawn with replacement


def labs():
    """u (log2 RNA), y (deep deletion), z (same coding and scaling as TCGA), one sample per patient, first by sample name"""
    a = np.array(json.loads(H.CACHE.read_text()), float)
    m, s = a[:, 2].mean(), a[:, 2].std()
    J, out = json.loads(FILE.read_text()), {}
    for lab, d in J.items():
        seen, rows, drop = set(), [], {}
        for k in sorted(set(d["cna"]) & set(d["rna"])):
            p = d["cna"][k][0]
            if p in seen or "TCGA" in p:
                continue
            c = {q: v.get(p, v.get(k)) for q, v in d["clin"].items()}
            age = next((float(c[q]) for q in ("AGE", "AGE_AT_DIAGNOSIS") if c.get(q) not in (None, "", "NA")), None)
            g = 2 if lab.startswith("gbm") else {"II": 0, "2": 0, "G2": 0, "III": 1, "3": 1, "G3": 1, "IV": 2, "4": 2, "G4": 2}.get(str(next((c[q] for q in c if "GRADE" in q and c[q]), None)))
            i = next((str(c[q]) for q in sorted(c) if "IDH" in q and c[q]), None)
            wt = None if i is None else 0. if "mut" in i.lower() else 1. if ("wt" in i.lower() or "wild" in i.lower()) else None
            miss = [n for n, v in (("age", age), ("grade", g), ("idh", wt)) if v is None]
            if miss:
                drop[",".join(miss)] = drop.get(",".join(miss), 0) + 1
                continue
            seen.add(p)
            r = float(d["rna"][k][1])
            rows.append([r, float(d["cna"][k][1]) == -2, (age - m) / s, g == 1, g == 2, wt])
        q = np.array(rows, float)
        if q[:, 0].max() > 25:  # not on a log scale yet
            q[:, 0] = np.log2(np.maximum(q[:, 0], 0) + 1)
        out[lab] = (q[:, 0], q[:, 1] == 1, q[:, 2:], drop)
    return out


def standin():
    """smoke only: TCGA patients play the new lab"""
    u, y, z, _ = H.load()
    j = np.random.default_rng(5).permutation(len(u))[:120]
    return {"standin": (.9 * u[j] + 1, y[j], z[j], {})}


def one(a):
    seed, lab, beta, size, worlds, smoke = a
    rng, (us, ys, zs, _), out = np.random.default_rng(seed), H.load(), []
    U, Y, Z, _ = (standin() if smoke else labs())[lab]
    for _ in range(worlds):
        j = rng.integers(0, len(U), size) if size else np.arange(len(U))
        x, zz, c = np.r_[ys, Y[j]] * 1., np.vstack([zs, Z[j]]), np.r_[np.zeros(len(us)), np.ones(len(j))]
        eta = beta * x + zz @ np.array([.35, .5, .8, 1.2]) + .4 * rng.standard_normal(len(x)) + .3 * rng.standard_normal() * c
        life, cens = (rng.exponential(1, len(x)) / np.exp(eta - 1.2)) ** (1 / 1.3), rng.uniform(.3, 5, len(x))
        d = dict(t=np.minimum(life, cens), e=(life <= cens) * 1., x=x, z=zz, v=np.r_[us, U[j]], c=c)
        q, ref = R.estimates(d, False)
        q = dict(zip(R.PY, q))
        E, D = R.strata(d)
        q["ours_old"], q["avg_simple"] = q["ours"], (q["em_pool"] + q["em_pool_z"]) / 2
        try:
            q["flex"] = flex(R.Pool(d, E, D), us, ys, zs, U[j], Z[j])
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            q["flex"] = np.nan
        q["blend"] = (q["flex"] + q["em_pool_z"]) / 2
        out.append([q[m] - ref for m in NAMES])
    return out


def check():
    for k, (u, y, z, drop) in {"TCGA": (*H.load()[:3], {}), **labs()}.items():
        print(k, "n", len(u), "losses", int(y.sum()), "RNA quartiles", np.percentile(u, [0, 25, 50, 75, 100]).round(2).tolist(), "grade3/grade4/IDHwt", z[:, 1:].sum(0).tolist(), "dropped", drop)


def run(smoke, base, worlds):
    L = standin() if smoke else labs()
    grid = [(lab, b, n) for lab in L for b in BETAS for n in SIZES]
    t0 = time.time()
    with ProcessPoolExecutor(4) as ex:
        A = np.array(list(ex.map(one, [(base + 1000 * k, *g, worlds, smoke) for k, g in enumerate(grid)])))
    err = np.abs(A)
    failed = dict(zip(NAMES, np.isnan(err).sum((0, 1)).tolist()))
    err = np.where(np.isnan(err), np.nanmax(err, 2, keepdims=True), err)
    rng, i, res = np.random.default_rng(1), NAMES.index("blend"), {}

    def compare(cells):
        e = err[cells]
        boot = np.array([np.mean([c[rng.integers(0, worlds, worlds)].mean(0) for c in e], 0) for _ in range(1000)])
        m = e.mean((0, 1))
        return {n: {"mean_error": float(m[j]), "gain": float(1 - m[i] / m[j]), "ci95": np.percentile(1 - boot[:, i] / boot[:, j], [2.5, 97.5]).tolist()} for j, n in enumerate(NAMES)}

    for lab in L:
        res[lab] = compare([k for k, g in enumerate(grid) if g[0] == lab])
    res["all"] = compare(list(range(len(grid))))
    bias = {n: max(abs(float(np.nanmean(A[k, :, j]))) for k, g in enumerate(grid) if g[1] == 0) for j, n in enumerate(NAMES)}
    best = min(SIMPLE, key=lambda n: res["all"][n]["mean_error"])
    rules = {"1_below_every_simple_method_overall": all(res["all"][n]["ci95"][0] > 0 for n in SIMPLE), "2_at_least_5pct_below_best_simple": res["all"][best]["gain"] >= .05,
             "3_not_worse_than_best_simple_in_any_lab": all(res[lab]["blend"]["mean_error"] <= res[lab][best]["mean_error"] for lab in L), "4_no_false_effect": bias["blend"] <= .10}
    out = {"simulated_survival": True, "real_new_labs": not smoke, "seed": base, "worlds_per_cell": worlds, "seconds": round(time.time() - t0), "failed": failed, "best_simple": best,
           "null_bias": bias, "rules": rules, "PASS": all(rules.values()), "results": res,
           "cells": [{"lab": g[0], "log_hr": g[1], "size": g[2] or "all", "mean_error": dict(zip(NAMES, e.mean(0).tolist())), "bias": dict(zip(NAMES, np.nanmean(a, 0).tolist()))} for g, e, a in zip(grid, err, A)]}
    if not smoke:
        (H.ROOT / "output" / "integration_rna_newlab_test_2026-12-22.json").write_text(json.dumps(out, indent=1))
    for lab, r in res.items():
        print(lab)
        for n, v in r.items():
            print(f"  {n:<12}{v['mean_error']:.4f}  blend lower by {100 * v['gain']:.1f}% ({100 * v['ci95'][0]:.1f} to {100 * v['ci95'][1]:.1f})")
    print({k: v for k, v in out.items() if k not in ("results", "cells")})


if __name__ == "__main__":
    {"check": check, "smoke": lambda: run(True, 8_919_000_000, 40), "test": lambda: run(False, 8_920_000_000, 200)}[sys.argv[1]]()
