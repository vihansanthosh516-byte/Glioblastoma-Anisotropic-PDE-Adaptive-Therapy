"""Score the saved v2 test curves after the crash fix. Same design, same 5 rules, no new data.
Unusable curves count as coverage misses and are reported; they are left out of RMSE."""
import json
import numpy as np
from integration_qba_blend import GRIDS
from integration_qba_learn import OUTPUT, baselines, fine_curves, interval, point, settings, summary
import sys
from integration_qba_learn_test import N_RANDOM, VERSION

STAGE = {"v2": "test", "v3": "test3"}[VERSION]
z = np.load(OUTPUT / f"integration_learn_test_{VERSION}_curves.npz")
arr, beta = z["arr"], z["meta"][:, 0]
ss = settings(STAGE, N_RANDOM) + [s for s in GRIDS["confirm"] if s.hr == 2.5]
if (OUTPUT / f"integration_learn_test_{VERSION}.json").exists():
    sys.exit("already scored once")
des = json.loads((OUTPUT / "integration_learn_design.json").read_text())
shape = arr.shape[:2]
fl = fine_curves(arr)
bad = ~np.isfinite(fl).all(axis=1)
fl_safe = np.where(np.isfinite(fl), fl, -1e9)
est = point(fl_safe, *des["point"]); est[bad] = np.nan
lo, hi = interval(fl_safe, *des["interval"])
b = np.repeat(beta, shape[1])
cov = (((lo <= b + 0.01) & (b - 0.01 <= hi)) & ~bad).reshape(shape).mean(axis=1)
e2 = (est.reshape(shape) - beta[:, None]) ** 2
rmse = np.sqrt(np.nanmean(e2, axis=1))
wid = np.nanmedian(np.where(bad, np.nan, hi - lo).reshape(shape), axis=1)
rnd = np.arange(len(beta)) < N_RANDOM
part = lambda m: summary(rmse[m], cov[m], wid[m], baselines(arr[m], beta[m]), beta[m])
r, o, a = part(rnd), part(~rnd), part(np.ones(len(beta), bool))
rules = {
    "1_rmse_3pct_below_each_rival_random54": all(r["rmse"] <= 0.97 * r[f"rmse_{k}"] for k in ("naive", "logF22", "rc")),
    "2_cover_mean_0.93_0.97_all72": 0.93 <= a["cover_mean"] <= 0.97,
    "3_cover_min_0.90_all72": a["cover_min"] >= 0.90,
    "4_no_wild": int((abs(est[~bad]) > 3).sum()) == 0,
    "5_width_at_most_5pct_more_all72": max(a["width_vs_logF22"], a["width_vs_rc"]) <= 1.05,
}
out = {"version": VERSION, "synthetic": True, "note": "scored after crash fix (non-finite curve points)",
       "unusable_curves": int(bad.sum()), "of": int(bad.size), "rules": rules, "PASS": all(rules.values()),
       "random54": r, "old_failures18": o, "all72": a,
       "cells": [[s.name, float(x), float(c), float(w)] for s, x, c, w in zip(ss, rmse, cov, wid)]}
(OUTPUT / f"integration_learn_test_{VERSION}.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k != "cells"}, indent=1))
print("lowest coverage:", sorted((round(c, 3), n) for n, _, c, _ in out["cells"])[:8])
