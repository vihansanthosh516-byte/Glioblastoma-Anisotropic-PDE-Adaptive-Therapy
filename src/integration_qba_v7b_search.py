"""v7 design search: per-study data-weighted blend of naive and corrected (Rosenman-style double shrinkage).
Lesson (paper/integration_failure_map_2026-12-18.md): v3/v4 point shrinks large effects too much; correction
adds variance at ~100 events. v7: e = naive + lam * (corr - naive), lam = D^2 / (D^2 + c * s^2),
D = corr - naive, s = corrected LR half-width / 1.96. Near HR 1 (small D) -> naive; large D -> corrected.
Score (fixed before search): worst ratio over spent groups of (a) mean cell RMSE vs every rival and
(b) large-effect bin (beta >= 0.4) RMSE vs naive. Spent sets only; leave-one-group-out reported."""
import json
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L
from integration_qba_v5_search import groups

O = L.OUTPUT


def prep(arr):
    fl = L.fine_curves(arr)
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    mle = np.where(ok, np.clip(L.FINE[np.argmax(fz, axis=1)], -3, 3), np.nan)
    v4 = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
    lo, hi = L.interval(fz, 1.0, np.inf)
    s = np.clip((hi - lo) / 2 / 1.96, 0.02, 2.0)
    return arr[:, :, 0].ravel(), {"mle": mle, "v4": v4}, s


def blend(nv, corr, s, c, lmin):
    D = corr - nv
    lam = np.clip(D ** 2 / (D ** 2 + c * s ** 2 + 1e-12), lmin, 1.0)
    return np.where(np.isfinite(corr), nv + lam * D, nv)


def rm(e, beta, sh, mask=None):
    cr = np.sqrt(np.nanmean((e.reshape(sh) - beta[:, None]) ** 2, axis=1))
    return cr.mean() if mask is None else cr[mask].mean()


def worst(G, des, names):
    kind, c, lmin = des
    out, det = 0.0, {}
    for n in names:
        nv, corr, s, beta, sh, riv, nv_big = G[n]
        e = blend(nv, corr[kind], s, c, lmin)
        r = rm(e, beta, sh)
        for k, v in riv.items():
            det[f"{n}_vs_{k}"] = round(r / v, 4)
            out = max(out, r / v)
        big = beta >= 0.4
        if big.any():
            rb = rm(e, beta, sh, big) / nv_big
            det[f"{n}_bigbin_vs_naive"] = round(rb, 4)
            out = max(out, rb)
    return out, det


def main():
    G = {}
    for name, (arr, beta, mc) in groups().items():
        sh = arr.shape[:2]
        nv, corr, s = prep(arr)
        riv = {"naive": rm(nv, beta, sh), "logF22": rm(arr[:, :, 1].ravel(), beta, sh),
               "rc": rm(arr[:, :, 3].ravel(), beta, sh)}
        if mc is not None:
            riv["mcsimex"] = rm(mc.ravel(), beta, sh)
        big = beta >= 0.4
        G[name] = (nv, corr, s, beta, sh, riv, rm(nv, beta, sh, big) if big.any() else np.nan)
    grid = list(product(("mle", "v4"), (0.25, 0.5, 1, 2, 4, 8, 16), (0.0, 0.2, 0.4, 0.6)))
    names = list(G)
    full = sorted((worst(G, d, names)[0], d) for d in grid)
    logo = {}
    for hold in names:
        rest = [n for n in names if n != hold]
        db = min(grid, key=lambda d: worst(G, d, rest)[0])
        logo[hold] = {"design": list(db), "held_out_worst": worst(G, db, [hold])[0],
                      "held_out_detail": worst(G, db, [hold])[1]}
    best = full[0][1]
    out = {"design": {"corr": best[0], "c": best[1], "lam_min": best[2]}, "worst_ratio_in_sample": full[0][0],
           "detail": worst(G, best, names)[1], "leave_one_group_out": logo,
           "top5": [[w, list(d)] for w, d in full[:5]], "designs_tried": len(grid),
           "note": "spent sets only; in-sample; not evidence"}
    (O / "integration_v7_design.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
