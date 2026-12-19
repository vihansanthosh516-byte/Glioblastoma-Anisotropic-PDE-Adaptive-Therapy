"""Integration v4 fresh test. Rules: paper/integration_v4_lock_2026-12-18.md."""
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
from integration_qba_sim import BASE, onset_draw, simulate

REPS, Z = 200, 1.959963984540054
SEED_A, SEED_B = 2_410_000_001, 2_530_000_001
L.SEED0["test5"] = 2_530_000_000
BETAS, PFPS = (0.0, 0.2, 0.4, 0.7), (0.0, 0.10)
OUT = L.OUTPUT / "integration_v4_test_2026-12-18.json"
REAL = L.OUTPUT / "integration_v4_real_inputs.npz"


def real_inputs():
    import trackC_cdkn2a_analysis as A
    import trackC_cdkn2a_cohort as K
    import trackC_cdkn2a_common as C
    from integration_qba_core import cox_fit
    df = A.load_real_frame(C.check_lock())
    d = A.endpoint_frame(df[K.main_cohort_mask(df)], "PFI", None)
    d = d[d[["age", "mgmt", "kps80", "lab_absolute"]].notna().all(axis=1)].reset_index(drop=True)
    t, e = d["time"].to_numpy(float) / 7.0, d["event"].to_numpy(bool)
    age = (d["age"].to_numpy(float) - d["age"].mean()) / d["age"].std()
    z = np.column_stack([age, d["mgmt"].to_numpy(float), d["kps80"].to_numpy(float)])
    bz = cox_fit(t, e, z).beta
    x, w = d["lab_ascat3"].to_numpy(float), d["lab_absolute"].to_numpy(float)
    se, sp = w[x == 1].mean(), 1 - w[x == 0].mean()
    np.savez(REAL, x=x, w=w, z=z, bz=bz, lam0=e.sum() / t.sum() / np.mean(np.exp(z @ bz)), events=int(e.sum()),
             se=se, sp=sp)


def job_a(a):
    (beta, pfp, rk), seed = a
    r = np.load(REAL)
    se, sp = (float(r["se"]), float(r["sp"])) if rk == "observed" else (0.95, 0.95)
    se = min(se, 0.995)  # se=1 makes the MC-SIMEX matrix and label model degenerate; recorded in output
    x, w, z, bz, lam0, nev = r["x"], r["w"], r["z"], r["bz"], float(r["lam0"]), int(r["events"])
    n, rng = len(x), np.random.default_rng(seed)
    bias = BiasParams(se=se, sp=sp, p_fp=pfp, onset_shares=BASE.onset_shares)
    rows = []
    for _ in range(REPS):
        tp = rng.exponential(1.0, n) / (lam0 * np.exp(beta * x + z @ bz))
        u = np.where(rng.random(n) < pfp, onset_draw(rng, n, BASE.onset_shares), np.inf)
        ot = np.minimum(tp, u)
        tau = np.sort(ot)[nev - 1]
        d = SimpleNamespace(time=np.minimum(ot, tau), event=ot <= tau, x_obs=w, z=z, mgmt=z[:, 1])
        rows.append(np.r_[L.one(d, bias), mcsimex(d, se, sp, rng)])
    return np.array(rows)


def job_b(a):
    s, seed = a
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, onset_shares=s.onset_shares)
    rows = []
    for _ in range(REPS):
        d = simulate(s, rng)
        rows.append(np.r_[L.one(d, bias), mcsimex(d, s.se, s.sp, rng)])
    return np.array(rows)


def score(arr, beta, des):
    C, R = arr.shape[:2]
    fl = L.fine_curves(arr[:, :, :20])
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    est = {"v4": np.where(ok, L.point(fz, *des["point"]), np.nan)}
    lo, hi = L.interval(fz, *des["interval"])
    ivl = {"v4": (np.where(ok, lo, np.nan), np.where(ok, hi, np.nan))}
    for k, (bc, vc) in {"rc": (3, 4), "mcsimex": (20, 21), "logF22": (1, 2)}.items():
        b, v = arr[:, :, bc].ravel(), arr[:, :, vc].ravel()
        s = np.sqrt(np.where(v > 0, v, np.nan))
        est[k], ivl[k] = b, (b - Z * s, b + Z * s)
    est["naive"] = arr[:, :, 0].ravel()
    bb = np.repeat(beta, R)
    res = {}
    for k, e in est.items():
        cr = np.sqrt(np.nanmean(((e - bb).reshape(C, R)) ** 2, axis=1))
        r = {"rmse_cells_mean": float(cr.mean()), "rmse_by_cell": [round(float(v), 4) for v in cr],
             "wild_gt3": int(np.sum(abs(e) > 3)), "failed": int(np.sum(~np.isfinite(e)))}
        if k in ivl:
            l, h = ivl[k]
            cov = ((l <= bb + 0.01) & (bb - 0.01 <= h)).reshape(C, R).mean(axis=1)
            r.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()), width_median=float(np.nanmedian(h - l)))
        res[k] = r
    v = res["v4"]
    rules = {f"1_rmse_3pct_below_{k}": v["rmse_cells_mean"] <= 0.97 * res[k]["rmse_cells_mean"]
             for k in ("naive", "mcsimex", "rc", "logF22")}
    rules["2_cover_mean_0.93_0.97"] = 0.93 <= v["cover_mean"] <= 0.97
    rules["3_cover_min_0.90"] = v["cover_min"] >= 0.90
    rules["4_no_wild"] = v["wild_gt3"] == 0
    return {"rules": rules, "PASS": all(rules.values()), "methods": res}


def main():
    if OUT.exists():
        raise SystemExit("already used")
    des = json.loads((L.OUTPUT / "integration_v4_design.json").read_text())
    real_inputs()
    cells_a = [(b, p, rk) for rk in ("observed", "wrong") for p in PFPS for b in BETAS]
    ss = L.settings("test5", 27)
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr_a = np.array(list(ex.map(job_a, [(c, SEED_A + i) for i, c in enumerate(cells_a)])))
        arr_b = np.array(list(ex.map(job_b, [(s, SEED_B + i) for i, s in enumerate(ss)])))
    meta_b = np.array([[s.beta, s.se, s.sp, s.events, s.n, s.p_fp, s.prevalence] for s in ss])
    np.savez_compressed(L.OUTPUT / "integration_v4_test.npz", arr_a=arr_a, arr_b=arr_b, meta_b=meta_b)
    r = np.load(REAL)
    A = score(arr_a, np.array([c[0] for c in cells_a]), des)
    A.update(cells=[list(c) for c in cells_a], n=int(len(r["x"])), events=int(r["events"]),
             observed_se=float(r["se"]), observed_sp=float(r["sp"]), se_capped_at=0.995)
    B = score(arr_b, meta_b[:, 0], des)
    out = {"label": "v4 fresh test. Part A plasmode (real ASCAT3 vs ABSOLUTE labels, simulated outcome); Part B synthetic",
           "design": des["point"] + des["interval"], "PASS": A["PASS"] and B["PASS"], "part_A_plasmode": A, "part_B_synthetic": B}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({"PASS": out["PASS"], "A": A["rules"], "B": B["rules"]}, indent=1))


if __name__ == "__main__":
    main()
