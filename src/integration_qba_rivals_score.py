"""Score the rivals test (rules locked in paper/integration_rivals_lock_2026-12-18.md)."""
import json

import numpy as np

import integration_qba_learn as L

Z = 1.959963984540054
path = L.OUTPUT / "integration_rivals_test_v3.json"
if path.exists():
    raise SystemExit("already scored")
z = np.load(L.OUTPUT / "integration_rivals_test_v3.npz")
arr, meta = z["arr"], z["meta"]
beta = meta[:, 0]
C, R = arr.shape[:2]
des = json.loads((L.OUTPUT / "integration_learn_design.json").read_text())
fl = L.fine_curves(arr[:, :, :20])
ok = np.isfinite(fl).all(axis=1)
est = {"v3": np.where(ok, L.point(np.nan_to_num(fl, nan=-1e9), *des["point"]), np.nan)}
lo, hi = L.interval(np.nan_to_num(fl, nan=-1e9), *des["interval"])
ivl = {"v3": (np.where(ok, lo, np.nan), np.where(ok, hi, np.nan))}
for k, (bc, vc) in {"rc": (3, 4), "mcsimex": (20, 21), "rake": (22, 23), "valonly": (24, 25), "logF22": (1, 2)}.items():
    b, v = arr[:, :, bc].ravel(), arr[:, :, vc].ravel()
    est[k] = b
    s = np.sqrt(np.where(v > 0, v, np.nan))
    ivl[k] = (b - Z * s, b + Z * s)
est["naive"] = arr[:, :, 0].ravel()
bb = np.repeat(beta, R)
res = {}
for k, e in est.items():
    err = (e - bb).reshape(C, R)
    r = {"rmse_cells_mean": float(np.nanmean(np.sqrt(np.nanmean(err ** 2, axis=1)))),
         "wild_gt3": int(np.sum(abs(e) > 3)), "failed": int(np.sum(~np.isfinite(e)))}
    for lab, m in (("null", beta == 0), ("small", (beta != 0) & (abs(beta) < 0.4)), ("large", abs(beta) >= 0.4)):
        r[f"rmse_{lab}"] = float(np.nanmean(np.sqrt(np.nanmean(err[m] ** 2, axis=1)))) if m.any() else None
    if k in ivl:
        l, h = ivl[k]
        cov = ((l <= bb + 0.01) & (bb - 0.01 <= h)).reshape(C, R).mean(axis=1)  # NaN interval = miss
        r.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()),
                 width_median=float(np.nanmedian(h - l)))
    res[k] = r
v = res["v3"]
rules = {f"1_rmse_3pct_below_{k}": v["rmse_cells_mean"] <= 0.97 * res[k]["rmse_cells_mean"] for k in ("naive", "mcsimex", "rc", "logF22")}
rules["2_cover_mean_0.93_0.97"] = 0.93 <= v["cover_mean"] <= 0.97
rules["3_cover_min_0.90"] = v["cover_min"] >= 0.90
rules["4_no_wild"] = v["wild_gt3"] == 0
out = {"synthetic": True, "cells": C, "reps": R, "rules": rules, "PASS": all(rules.values()),
       "note": "rake/valonly use a 20% validation subset with TRUE labels and events; report-only, not in rules",
       "methods": res}
path.write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
