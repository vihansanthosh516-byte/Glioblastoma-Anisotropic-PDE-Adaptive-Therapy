"""v4 design search. Learns from the failed v3 plasmode check (paper/integration_plasmode_lock_2026-12-18.md).
Pool = all spent curve sets. Score = worst ratio to each rival over TWO groups (synthetic, real-label plasmode),
so a design must beat naive on real error patterns, not only on the pooled mean."""
import json
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L

O = L.OUTPUT


def load():
    syn = [np.load(O / f) for f in ("integration_learn_train3_curves.npz", "integration_learn_spent_curves.npz",
                                    "integration_learn_test_v3_curves.npz", "integration_rivals_test_v3.npz")]
    reps = min(x.shape[1] for x in [z["arr"] for z in syn])
    a_syn = np.concatenate([z["arr"][:, :reps, :20] for z in syn])
    b_syn = np.concatenate([z["meta"][:, 0] for z in syn])
    pl = np.load(O / "integration_plasmode_v3.npz")["arr"][:, :, :20]
    b_pl = np.tile(np.array([0.0, 0.2, 0.4, 0.7]), 4)
    return (a_syn, b_syn), (pl, b_pl)


def stats(arr, beta, design_pt):
    fl = L.fine_curves(arr)
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    sh = arr.shape[:2]
    return fz, ok, sh


def main():
    groups = load()
    prep = []
    for arr, beta in groups:
        fz, ok, sh = stats(arr, beta, None)
        base = L.baselines(arr, beta)
        prep.append((fz, ok, sh, beta, base))
    pts = [(s1, s2, w, w0) for s1, s2, w, w0 in product((0.1, 0.15, 0.25, 0.35, 0.5), (0.6, 0.8, 1.0, 1.5, 2.0),
                                                        (0.2, 0.35, 0.5, 0.7, 1.0), (0.0, 0.05, 0.1, 0.2, 0.3))
           if s2 > s1 and not (w == 1.0 and s2 != 0.6)]
    res = []
    for q in pts:
        worst, detail = 0.0, {}
        for gname, (fz, ok, sh, beta, base) in zip(("synthetic", "plasmode"), prep):
            e = np.where(ok, L.point(fz, *q), np.nan).reshape(sh)
            r = np.sqrt(np.nanmean((e - beta[:, None]) ** 2, axis=1))
            for k in base:
                ratio = r.mean() / base[k]["rmse"].mean()
                detail[f"{gname}_vs_{k}"] = ratio
                worst = max(worst, ratio)
        res.append((worst, q, detail))
    res.sort(key=lambda x: x[0])
    ivs = []
    for c, si in product((1.0, 1.05, 1.1, 1.15, 1.2), (1.0, 1.5, 2.0, np.inf)):
        sc, det = 0.0, {}
        for gname, (fz, ok, sh, beta, base) in zip(("synthetic", "plasmode"), prep):
            lo, hi = L.interval(fz, c, si)
            b = np.repeat(beta, sh[1])
            cov = (ok & (lo <= b + 0.01) & (b - 0.01 <= hi)).reshape(sh).mean(axis=1)
            det[gname] = (float(cov.mean()), float(cov.min()))
            sc += np.mean(np.where(cov < .95, 3, 1) * abs(cov - .95)) + 2 * max(0, 0.925 - np.quantile(cov, 0.02))
        ivs.append((sc, (c, si), det))
    ivs.sort(key=lambda x: x[0])
    best_p, best_i = res[0], ivs[0]
    v3 = next(r for r in res if r[1] == (0.1, 0.6, 0.2, 0.3))
    out = {"point": list(best_p[1]), "interval": [best_i[1][0], best_i[1][1]], "worst_ratio": best_p[0],
           "point_detail": best_p[2], "interval_detail": best_i[2], "v3_worst_ratio": v3[0], "v3_detail": v3[2],
           "top5_points": [[r[0], list(r[1])] for r in res[:5]], "designs_tried": len(pts) * len(ivs),
           "note": "in-sample on spent sets; not evidence. Fresh test decides."}
    (O / "integration_v4_design.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
