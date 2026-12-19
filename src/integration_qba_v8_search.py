"""v8 design: multi-caller (no shared term) + v7-style blend with naive-majority and MC-SIMEX-majority.
Learned ONLY on the spent multi test (output/integration_multi_test.npz, parts A and B).
e = (1-a)*(nv + lam*(corr-nv)) + a*mcsimex, lam = D^2/(D^2+c*s^2). Score: worst ratio vs each rival + big-bin vs naive."""
import json, sys
from itertools import product
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import integration_qba_learn as L
from integration_qba_v7b_search import rm
O = L.OUTPUT


def feats(arr):
    C, R = arr.shape[:2]
    cur = np.concatenate([np.zeros((C, R, 5)), arr[:, :, 19:34]], axis=2)  # shared=False curve
    fl = L.fine_curves(cur)
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    corr = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
    lo, hi = L.interval(fz, 1.0, np.inf)
    return arr[:, :, 0].ravel(), corr, np.clip((hi - lo) / 3.92, 0.02, 2), arr[:, :, 1].ravel(), arr[:, :, 3].ravel()


def est(f, d):
    nv, corr, s, mc, _ = f
    c, a = d
    D = corr - nv
    e = np.where(np.isfinite(corr), nv + D ** 2 / (D ** 2 + c * s ** 2 + 1e-12) * D, nv)
    return np.where(np.isfinite(mc), (1 - a) * e + a * np.clip(mc, -3, 3), e)


def worst(G, d, names):
    out, det = 0.0, {}
    for n in names:
        f, beta, sh = G[n]
        riv = {"naive_majority": f[0], "mcsimex_majority": f[3], "larsen_style": f[4]}
        r = rm(est(f, d), beta, sh)
        for k, v in riv.items():
            x = r / rm(v, beta, sh); det[f"{n}_vs_{k}"] = round(x, 4); out = max(out, x)
        big = beta >= 0.4
        x = rm(est(f, d), beta, sh, big) / rm(f[0], beta, sh, big); det[f"{n}_bigbin_vs_naive"] = round(x, 4); out = max(out, x)
    return out, det


def main():
    z = np.load(O / "integration_multi_test.npz")
    G = {"A": (feats(z["arr_a"]), np.tile([0.0, 0.2, 0.4, 0.7], 2), z["arr_a"].shape[:2]),
         "B": (feats(z["arr_b"]), np.tile([0.0, 0.4, 0.7], 2), z["arr_b"].shape[:2])}
    grid = list(product((1e9, 0.05, 0.1, 0.25, 0.5, 1, 2, 4), (0, 0.1, 0.2, 0.3, 0.4, 0.5)))
    full = sorted((worst(G, d, list(G))[0], d) for d in grid)
    logo = {h: {"design": list(db := min(grid, key=lambda d: worst(G, d, [n for n in G if n != h])[0])),
                "held_out": worst(G, db, [h])} for h in G}
    out = {"design": {"c": full[0][1][0], "a": full[0][1][1]}, "worst_in_sample": full[0][0],
           "detail": worst(G, full[0][1], list(G))[1], "leave_one_part_out": logo, "top5": full[:5],
           "note": "spent multi test only; c=1e9 means pure naive+MC-SIMEX mix"}
    (O / "integration_v8_design.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
