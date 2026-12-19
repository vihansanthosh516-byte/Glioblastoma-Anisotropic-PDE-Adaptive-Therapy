"""Fresh test of the multi-caller method. Rules: paper/integration_multi_lock_2026-12-18.md."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy import optimize

import integration_qba_learn as L
from integration_qba_core import cox_fit
from integration_qba_multi import MultiProblem
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE, onset_draw

REPS, Z = 200, 1.959963984540054
SEED_A, SEED_B = 2_650_000_001, 2_770_000_001
OUT = L.OUTPUT / "integration_multi_test_2026-12-18.json"
REAL = L.OUTPUT / "integration_multi_real_inputs.npz"
CALLERS = ("lab_absolute", "lab_gistic", "lab_ascat2")
SESP = ((0.90, 0.85), (0.85, 0.90), (0.95, 0.80))


def real_inputs():
    import trackC_cdkn2a_analysis as A
    import trackC_cdkn2a_cohort as K
    import trackC_cdkn2a_common as C
    df = A.load_real_frame(C.check_lock())
    d = A.endpoint_frame(df[K.main_cohort_mask(df)], "PFI", None)
    d = d[d[["age", "mgmt", "kps80", *CALLERS]].notna().all(axis=1)].reset_index(drop=True)
    t, e = d["time"].to_numpy(float) / 7.0, d["event"].to_numpy(bool)
    age = (d["age"].to_numpy(float) - d["age"].mean()) / d["age"].std()
    z = np.column_stack([age, d["mgmt"].to_numpy(float), d["kps80"].to_numpy(float)])
    bz = cox_fit(t, e, z).beta
    np.savez(REAL, x=d["lab_ascat3"].to_numpy(float), W=d[list(CALLERS)].to_numpy(float), z=z, bz=bz,
             lam0=e.sum() / t.sum() / np.mean(np.exp(z @ bz)), events=int(e.sum()))


def mle_beta(P):
    st = P.start()
    r = optimize.minimize(P.nll_grad, st, jac=True, method="L-BFGS-B", options={"maxiter": 500})
    return float(r.x[0]) if np.isfinite(r.fun) else np.nan


def methods(time, event, W, z, pfp, rng):
    maj = (W.mean(axis=1) > 0.5).astype(float)
    nv = cox_fit(time, event, np.column_stack([maj, z])).beta[0]
    d = SimpleNamespace(time=time, event=event, x_obs=maj, z=z, mgmt=z[:, 1])
    bm, vm = mcsimex(d, 0.95, 0.90, rng)
    lar = mle_beta(MultiProblem(time, event, W, z, z[:, 1], 0.0, BASE.onset_shares, shared=False))
    out = [nv, bm, vm, lar]
    for sh in (True, False):
        P = MultiProblem(time, event, W, z, z[:, 1], pfp, BASE.onset_shares, shared=sh)
        out += list(L.profile_curve(P, P.start()))
    return np.array(out)  # 4 + 15 (ours) + 15 (ci ablation)


def outcome(rng, x, z, bz, lam0, beta, pfp, nev):
    n = len(x)
    tp = rng.exponential(1.0, n) / (lam0 * np.exp(beta * x + z @ bz))
    u = np.where(rng.random(n) < pfp, onset_draw(rng, n, BASE.onset_shares), np.inf)
    ot = np.minimum(tp, u)
    tau = np.sort(ot)[nev - 1]
    return np.minimum(ot, tau), ot <= tau


def job_a(a):
    (beta, pfp), seed = a
    r = np.load(REAL)
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(REPS):
        t, e = outcome(rng, r["x"], r["z"], r["bz"], float(r["lam0"]), beta, pfp, int(r["events"]))
        rows.append(methods(t, e, r["W"], r["z"], pfp, rng))
    return np.array(rows)


def job_b(a):
    (beta, rho), seed = a
    rng = np.random.default_rng(seed)
    n, nev, pfp = 150, 110, 0.15
    rows = []
    for _ in range(REPS):
        x = (rng.random(n) < 0.5).astype(float)
        z = np.column_stack([rng.standard_normal(n), (rng.random(n) < 0.4).astype(float), rng.standard_normal(n)])
        t, e = outcome(rng, x, z, np.array([0.2, -0.4, -0.2]), 0.02, beta, pfp, nev)
        W = np.column_stack([np.where(rng.random(n) < np.where(x == 1, 1 - se, 1 - sp), 1 - x, x) for se, sp in SESP])
        art = rng.random(n) < rho
        W[art] = (1 - x[art])[:, None]
        rows.append(methods(t, e, W, z, pfp, rng))
    return np.array(rows)


def score(arr, beta):
    C, R = arr.shape[:2]
    bb = np.repeat(beta, R)
    est = {"naive_majority": arr[:, :, 0].ravel(), "larsen_style": arr[:, :, 3].ravel()}
    est["mcsimex_majority"] = arr[:, :, 1].ravel()
    s = np.sqrt(np.where(arr[:, :, 2].ravel() > 0, arr[:, :, 2].ravel(), np.nan))
    ivl = {"mcsimex_majority": (est["mcsimex_majority"] - Z * s, est["mcsimex_majority"] + Z * s)}
    for name, j in (("ours", 4), ("multi_ci_ablation", 19)):
        cur = np.concatenate([np.zeros((C, R, 5)), arr[:, :, j:j + 15]], axis=2)
        fl = L.fine_curves(cur)
        ok = np.isfinite(fl).all(axis=1)
        fz = np.nan_to_num(fl, nan=-1e9)
        est[name] = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
        lo, hi = L.interval(fz, 1.05, 1.0)
        ivl[name] = (np.where(ok, lo, np.nan), np.where(ok, hi, np.nan))
    res = {}
    for k, e in est.items():
        cr = np.sqrt(np.nanmean(((e - bb).reshape(C, R)) ** 2, axis=1))
        r = {"rmse_cells_mean": float(cr.mean()), "rmse_by_cell": [round(float(v), 4) for v in cr],
             "wild_gt3": int(np.sum(abs(e) > 3)), "failed": int(np.sum(~np.isfinite(e)))}
        if k in ivl:
            lo, hi = ivl[k]
            cov = ((lo <= bb + 0.01) & (bb - 0.01 <= hi)).reshape(C, R).mean(axis=1)
            r.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()),
                     cover_by_cell=[round(float(v), 3) for v in cov], width_median=float(np.nanmedian(hi - lo)))
        res[k] = r
    v = res["ours"]
    rules = {f"1_rmse_3pct_below_{k}": v["rmse_cells_mean"] <= 0.97 * res[k]["rmse_cells_mean"]
             for k in ("naive_majority", "mcsimex_majority", "larsen_style")}
    rules["2_cover_mean_0.93_0.97"] = 0.93 <= v["cover_mean"] <= 0.97
    rules["3_cover_min_0.90"] = v["cover_min"] >= 0.90
    rules["4_no_wild"] = v["wild_gt3"] == 0
    return {"rules": rules, "PASS": all(rules.values()), "methods": res}


def main():
    if OUT.exists():
        raise SystemExit("already used")
    real_inputs()
    ca = [(b, p) for p in (0.0, 0.10) for b in (0.0, 0.2, 0.4, 0.7)]
    cb = [(b, rho) for rho in (0.0, 0.08) for b in (0.0, 0.4, 0.7)]
    with ProcessPoolExecutor(max_workers=7) as ex:
        fa = [ex.submit(job_a, (c, SEED_A + i)) for i, c in enumerate(ca)]
        fb = [ex.submit(job_b, (c, SEED_B + i)) for i, c in enumerate(cb)]
        arr_a, arr_b = np.array([f.result() for f in fa]), np.array([f.result() for f in fb])
    np.savez_compressed(L.OUTPUT / "integration_multi_test.npz", arr_a=arr_a, arr_b=arr_b)
    r = np.load(REAL)
    A = score(arr_a, np.array([c[0] for c in ca]))
    A.update(cells=[list(c) for c in ca], n=int(len(r["x"])), events=int(r["events"]))
    B = score(arr_b, np.array([c[0] for c in cb]))
    B["cells"] = [list(c) for c in cb]
    out = {"label": "multi-caller latent-class QBA fresh test; A plasmode (real labels), B synthetic",
           "PASS": A["PASS"] and B["PASS"], "part_A_plasmode": A, "part_B_synthetic": B}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({"PASS": out["PASS"], "A": A["rules"], "B": B["rules"]}, indent=1))


if __name__ == "__main__":
    main()
