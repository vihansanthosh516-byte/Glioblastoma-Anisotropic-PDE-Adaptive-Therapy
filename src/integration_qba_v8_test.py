"""v8 fresh test. Rules: paper/integration_v8_lock_2026-12-19.md. Reads labels + age only; outcome simulated."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L
from integration_qba_core import cox_fit
from integration_qba_multi import MultiProblem
from integration_qba_multi_test import mle_beta, outcome
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE
from integration_qba_v8_search import est as v8est

REPS, SEED_A = 200, 3_010_000_001
OUT = L.OUTPUT / "integration_v8_test_2026-12-19.json"
REAL = L.OUTPUT / "integration_v8_real_inputs.npz"
CALLERS = ("lab_absolute", "lab_gistic", "lab_ascat2")


def real_inputs():
    import trackC_cdkn2a_analysis as A
    import trackC_cdkn2a_cohort as K
    import trackC_cdkn2a_common as C
    df = A.load_real_frame(C.check_lock())
    d = df[~K.main_cohort_mask(df)]
    d = d[d[["age", "lab_ascat3", *CALLERS]].notna().all(axis=1)].reset_index(drop=True)
    age = (d["age"].to_numpy(float) - d["age"].mean()) / d["age"].std()
    np.savez(REAL, x=d["lab_ascat3"].to_numpy(float), W=d[list(CALLERS)].to_numpy(float), z=age[:, None],
             bz=np.array([0.2]), lam0=0.02, events=int(0.75 * len(d)))


def methods(time, event, W, z, pfp, rng):
    mg = np.zeros(len(time))
    maj = (W.mean(axis=1) > 0.5).astype(float)
    nv = cox_fit(time, event, np.column_stack([maj, z])).beta[0]
    bm, vm = mcsimex(SimpleNamespace(time=time, event=event, x_obs=maj, z=z, mgmt=mg), 0.95, 0.90, rng)
    lar = mle_beta(MultiProblem(time, event, W, z, mg, 0.0, BASE.onset_shares, shared=False))
    P = MultiProblem(time, event, W, z, mg, pfp, BASE.onset_shares, shared=False)
    return np.r_[nv, bm, vm, lar, L.profile_curve(P, P.start())]


def job_a(a):
    (beta, pfp), seed = a
    r = np.load(REAL)
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(REPS):
        t, e = outcome(rng, r["x"], r["z"], r["bz"], float(r["lam0"]), beta, pfp, int(r["events"]))
        rows.append(methods(t, e, r["W"], r["z"], pfp, rng))
    return np.array(rows)


def score(arr, beta):
    C, R = arr.shape[:2]
    bb = np.repeat(beta, R)
    cur = np.concatenate([np.zeros((C, R, 5)), arr[:, :, 4:19]], axis=2)
    fl = L.fine_curves(cur)
    ok = np.isfinite(fl).all(axis=1)
    fz = np.nan_to_num(fl, nan=-1e9)
    corr = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
    lo0, hi0 = L.interval(fz, 1.0, np.inf)
    s = np.clip((hi0 - lo0) / 3.92, 0.02, 2)
    nv, mc = arr[:, :, 0].ravel(), arr[:, :, 1].ravel()
    est = {"v8": v8est((nv, corr, s, mc, None), (0.25, 0.2)), "naive_majority": nv,
           "mcsimex_majority": mc, "larsen_style": arr[:, :, 3].ravel()}
    big = beta >= 0.4
    res = {}
    for k, e in est.items():
        cr = np.sqrt(np.nanmean(((e - bb).reshape(C, R)) ** 2, axis=1))
        res[k] = {"rmse_cells_mean": float(cr.mean()), "rmse_big_bin": float(cr[big].mean()),
                  "rmse_by_cell": [round(float(v), 4) for v in cr], "wild_gt3": int(np.sum(abs(e) > 3)),
                  "failed": int(np.sum(~np.isfinite(e)))}
    lo, hi = L.interval(fz, 1.05, 1.0)
    lo, hi = np.where(ok, lo, np.nan), np.where(ok, hi, np.nan)
    cov = ((lo <= bb + 0.01) & (bb - 0.01 <= hi)).reshape(C, R).mean(axis=1)
    v = res["v8"]
    v.update(cover_mean=float(cov.mean()), cover_min=float(cov.min()), cover_by_cell=[round(float(x), 3) for x in cov])
    rules = {f"1_rmse_3pct_below_{k}": v["rmse_cells_mean"] <= 0.97 * res[k]["rmse_cells_mean"]
             for k in ("naive_majority", "mcsimex_majority", "larsen_style")}
    rules["2_bigbin_le_naive"] = v["rmse_big_bin"] <= res["naive_majority"]["rmse_big_bin"]
    rules["3a_cover_mean_0.93_0.97"] = 0.93 <= v["cover_mean"] <= 0.97
    rules["3b_cover_min_0.90"] = v["cover_min"] >= 0.90
    rules["4_no_wild"] = v["wild_gt3"] == 0
    return {"rules": rules, "PASS": all(rules.values()), "methods": res}


def main():
    if OUT.exists():
        raise SystemExit("already used")
    real_inputs()
    ca = [(b, p) for p in (0.0, 0.10) for b in (0.0, 0.2, 0.4, 0.7)]
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job_a, [(c, SEED_A + i) for i, c in enumerate(ca)])))
    np.savez_compressed(L.OUTPUT / "integration_v8_test.npz", arr_a=arr)
    r = np.load(REAL)
    A = score(arr, np.array([c[0] for c in ca]))
    A.update(cells=[list(c) for c in ca], n=int(len(r["x"])), events=int(r["events"]))
    out = {"label": "v8 fresh plasmode: unused non-main TCGA patients, real labels + age, simulated outcome",
           "PASS": A["PASS"], "plasmode_new_patients": A}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({"PASS": out["PASS"], "rules": A["rules"], "n": A["n"],
                      "rmse": {k: round(v["rmse_cells_mean"], 4) for k, v in A["methods"].items()}}, indent=1))


if __name__ == "__main__":
    main()
