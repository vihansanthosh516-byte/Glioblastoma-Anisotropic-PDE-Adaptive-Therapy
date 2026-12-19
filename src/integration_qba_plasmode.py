"""Integration v3 real-data check (plasmode). Rules locked in paper/integration_plasmode_lock_2026-12-18.md.
Real TCGA patients, real ASCAT3 (true) vs GISTIC (noisy) labels, real covariates; outcome simulated."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import integration_qba_learn as L
from integration_qba_correct import BiasParams
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE, onset_draw

SEED, REPS = 2_290_000_001, 200
BETAS, PFPS = (0.0, 0.2, 0.4, 0.7), (0.0, 0.10)
RATES = {"observed": (69 / 77, 53 / 63), "wrong": (0.95, 0.95)}
Z = 1.959963984540054
OUT = L.OUTPUT / "integration_plasmode_v3_2026-12-18.json"
REAL = L.OUTPUT / "integration_plasmode_real_inputs.npz"


def real_inputs():
    import trackC_cdkn2a_analysis as A
    import trackC_cdkn2a_cohort as K
    import trackC_cdkn2a_common as C
    from integration_qba_core import cox_fit
    df = A.load_real_frame(C.check_lock())
    d = A.endpoint_frame(df[K.main_cohort_mask(df)], "PFI", None)
    d = d[d[["age", "mgmt", "kps80", "lab_gistic"]].notna().all(axis=1)].reset_index(drop=True)
    t, e = d["time"].to_numpy(float) / 7.0, d["event"].to_numpy(bool)
    age = (d["age"].to_numpy(float) - d["age"].mean()) / d["age"].std()
    z = np.column_stack([age, d["mgmt"].to_numpy(float), d["kps80"].to_numpy(float)])
    bz = cox_fit(t, e, z).beta
    lam0 = e.sum() / t.sum() / np.mean(np.exp(z @ bz))
    np.savez(REAL, x=d["lab_ascat3"].to_numpy(float), w=d["lab_gistic"].to_numpy(float), z=z, bz=bz,
             lam0=lam0, events=int(e.sum()))


def job(a):
    cell, seed = a
    beta, pfp, rk = cell
    se, sp = RATES[rk]
    r = np.load(REAL)
    x, w, z, bz, lam0, nev = r["x"], r["w"], r["z"], r["bz"], float(r["lam0"]), int(r["events"])
    n = len(x)
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=se, sp=sp, p_fp=pfp, onset_shares=BASE.onset_shares)
    rows = []
    for _ in range(REPS):
        tp = rng.exponential(1.0, n) / (lam0 * np.exp(beta * x + z @ bz))
        u = np.where(rng.random(n) < pfp, onset_draw(rng, n, BASE.onset_shares), np.inf)
        ot = np.minimum(tp, u)
        tau = np.sort(ot)[nev - 1]
        d = SimpleNamespace(time=np.minimum(ot, tau), event=ot <= tau, x_obs=w, z=z, mgmt=z[:, 1])
        bm, vm = mcsimex(d, se, sp, rng)
        rows.append(np.r_[L.one(d, bias), bm, vm])
    return np.array(rows)


def score(arr, cells):
    beta = np.array([c[0] for c in cells])
    C, R = arr.shape[:2]
    des = json.loads((L.OUTPUT / "integration_learn_design.json").read_text())
    fl = L.fine_curves(arr[:, :, :20])
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    est = {"v3": np.where(ok, L.point(fz, *des["point"]), np.nan)}
    lo, hi = L.interval(fz, *des["interval"])
    ivl = {"v3": (np.where(ok, lo, np.nan), np.where(ok, hi, np.nan))}
    for k, (bc, vc) in {"rc": (3, 4), "mcsimex": (20, 21), "logF22": (1, 2)}.items():
        b, v = arr[:, :, bc].ravel(), arr[:, :, vc].ravel()
        s = np.sqrt(np.where(v > 0, v, np.nan))
        est[k], ivl[k] = b, (b - Z * s, b + Z * s)
    est["naive"] = arr[:, :, 0].ravel()
    bb = np.repeat(beta, R)
    res = {}
    for k, e in est.items():
        err = (e - bb).reshape(C, R)
        cr = np.sqrt(np.nanmean(err ** 2, axis=1))
        r = {"rmse_cells_mean": float(cr.mean()), "rmse_by_cell": [round(float(v), 4) for v in cr],
             "wild_gt3": int(np.sum(abs(e) > 3)), "failed": int(np.sum(~np.isfinite(e)))}
        if k in ivl:
            l, h = ivl[k]
            cov = ((l <= bb + 0.01) & (bb - 0.01 <= h)).reshape(C, R).mean(axis=1)
            r.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()),
                     cover_by_cell=[round(float(v), 3) for v in cov], width_median=float(np.nanmedian(h - l)))
        res[k] = r
    v = res["v3"]
    rules = {f"1_rmse_3pct_below_{k}": v["rmse_cells_mean"] <= 0.97 * res[k]["rmse_cells_mean"]
             for k in ("naive", "mcsimex", "rc", "logF22")}
    rules["2_cover_mean_0.93_0.97"] = 0.93 <= v["cover_mean"] <= 0.97
    rules["3_cover_min_0.90"] = v["cover_min"] >= 0.90
    rules["4_no_wild"] = v["wild_gt3"] == 0
    return {"label": "PLASMODE: real TCGA labels (ASCAT3 true, GISTIC noisy) and covariates; simulated outcome",
            "cells": [list(c) for c in cells], "reps": R, "rules": rules, "PASS": all(rules.values()), "methods": res}


def main():
    if OUT.exists():
        raise SystemExit("already used")
    real_inputs()
    cells = [(b, p, rk) for rk in RATES for p in PFPS for b in BETAS]
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(c, SEED + i) for i, c in enumerate(cells)])))
    np.savez_compressed(L.OUTPUT / "integration_plasmode_v3.npz", arr=arr)
    res = score(arr, cells)
    r = np.load(REAL)
    res.update(n=int(len(r["x"])), events=int(r["events"]),
               label_crosstab={"x1w1": int(((r["x"] == 1) & (r["w"] == 1)).sum()),
                               "x1w0": int(((r["x"] == 1) & (r["w"] == 0)).sum()),
                               "x0w1": int(((r["x"] == 0) & (r["w"] == 1)).sum()),
                               "x0w0": int(((r["x"] == 0) & (r["w"] == 0)).sum())})
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("rules", "PASS", "n", "events")}, indent=1))


if __name__ == "__main__":
    main()
