"""Fixed test of the learned design. SYNTHETIC data, new seeds. Rules: see the lock note."""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from integration_qba_blend import GRIDS
from integration_qba_learn import (OUTPUT, baselines, fine_curves, interval, job, point, settings, summary)

VERSION = "v3"
SEED = 1_530_000_001
REPS, N_RANDOM = 250, 54


def main():
    path = OUTPUT / f"integration_learn_test_{VERSION}.json"
    if path.exists():
        raise SystemExit("this test was already used; a new version needs a new VERSION and SEED")
    des = json.loads((OUTPUT / "integration_learn_design.json").read_text())
    old = [s for s in GRIDS["confirm"] if s.hr == 2.5]
    ss = settings("test3", N_RANDOM) + old
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(s, SEED + i, REPS) for i, s in enumerate(ss)])))
    np.savez_compressed(OUTPUT / f"integration_learn_test_{VERSION}_curves.npz", arr=arr,
                        meta=np.array([[s.beta, s.se, s.sp, s.events, s.n, s.p_fp, s.prevalence] for s in ss]))
    import integration_qba_learn_rescore  # noqa: F401  scores the saved curves (handles failed curves)
    return
    beta, shape = np.array([s.beta for s in ss]), arr.shape[:2]
    fl, b = fine_curves(arr), np.repeat(np.array([s.beta for s in ss]), REPS)
    est = point(fl, *des["point"])
    lo, hi = interval(fl, *des["interval"])
    rmse = np.sqrt(np.mean((est.reshape(shape) - beta[:, None]) ** 2, axis=1))
    cov = ((lo <= b + 0.01) & (b - 0.01 <= hi)).reshape(shape).mean(axis=1)
    wid = np.median((hi - lo).reshape(shape), axis=1)
    rnd = np.arange(len(ss)) < N_RANDOM
    part = lambda m: summary(rmse[m], cov[m], wid[m], baselines(arr[m], beta[m]), beta[m])
    r, o, a = part(rnd), part(~rnd), part(np.ones(len(ss), bool))
    rules = {
        "1_rmse_3pct_below_each_rival_random54": all(r["rmse"] <= 0.97 * r[f"rmse_{k}"] for k in ("naive", "logF22", "rc")),
        "2_cover_mean_0.93_0.97_all72": 0.93 <= a["cover_mean"] <= 0.97,
        "3_cover_min_0.90_all72": a["cover_min"] >= 0.90,
        "4_no_wild": int((abs(est) > 3).sum()) == 0,
        "5_width_at_most_5pct_more_all72": max(a["width_vs_logF22"], a["width_vs_rc"]) <= 1.05,
    }
    out = {"version": VERSION, "synthetic": True, "design": {k: des[k] for k in ("point", "interval")}, "rules": rules,
           "PASS": all(rules.values()), "random54": r, "old_failures18": o, "all72": a,
           "cells": [[s.name, float(x), float(c), float(w)] for s, x, c, w in zip(ss, rmse, cov, wid)]}
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "cells"}, indent=1))
    print("lowest coverage:", sorted((round(c, 3), n) for n, _, c, _ in out["cells"])[:6])


if __name__ == "__main__":
    main()
