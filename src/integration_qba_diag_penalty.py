"""EXPLORATORY diagnosis of the failed integration bias gate. SYNTHETIC data only.

Not a gate re-run and not locked. Compares, on identical simulated datasets: uncorrected Cox,
plain corrected MLE, the registered one-step bias-reduced MLE, and log-F(m, m) penalised fits.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy import optimize
from scipy.special import expit

from integration_qba_core import cox_fit
from integration_qba_correct import BiasParams, _Problem, fit_corrected
from integration_qba_sim import core_mechanisms, simulate

OUT = Path(__file__).resolve().parent.parent / "output" / "integration_qba_diag_penalty_2026-12-16.json"
NAMES = ["sesp_0.81_0.68", "sesp_0.97_0.75", "pfp0.30", "events80", "hr1.0", "hr2.0"]
CHUNKS, REPS = 8, 125


def pen_fit(prob, m):
    """Mode and Wald SE with a log-F(m, m) penalty on the log HR only."""
    def f(th):
        v, g = prob.nll_grad(th)
        g = g.copy()
        g[0] -= m / 2 - m * expit(th[0])
        return v - (m / 2 * th[0] - m * np.logaddexp(0, th[0])), g
    r = optimize.minimize(f, prob.start(), jac=True, method="L-BFGS-B",
                          options={"maxiter": 1000, "gtol": 1e-7, "ftol": 1e-12})
    k = len(r.x)
    h = np.empty((k, k))
    for j in range(k):
        e = np.zeros(k)
        e[j] = 1e-5 * max(1, abs(r.x[j]))
        h[:, j] = (f(r.x + e)[1] - f(r.x - e)[1]) / (2 * e[j])
    try:
        v = np.linalg.inv((h + h.T) / 2)[0, 0]
    except np.linalg.LinAlgError:
        v = np.nan
    return r.x[0], (np.sqrt(v) if v > 0 else np.nan)


def job(a):
    name, seed, reps = a
    s = {m.name: m for m in core_mechanisms()}[name]
    rng = np.random.default_rng(seed)
    bp = BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, fp_rr_mgmt=s.fp_rr_mgmt, onset_shares=s.onset_shares)
    out = []
    for _ in range(reps):
        d = simulate(s, rng)
        nv = cox_fit(d.time, d.event, np.column_stack([d.x_obs, d.z]))
        c = fit_corrected(d.time, d.event, d.x_obs, d.z, d.mgmt, bp)
        p = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, bp, 6)
        out.append([nv.beta[0], np.nan, c.beta_mle, c.se, c.beta, c.se, *pen_fit(p, 1.0), *pen_fit(p, 2.0),
                    float(c.converged)])
    return name, s.beta, out


def summarise(v, se, b):
    g = np.isfinite(v)
    v, se = v[g], se[g]
    r = {"n": int(g.sum()), "bias": v.mean() - b, "mcse": v.std(ddof=1) / len(v) ** .5,
         "median_error": np.median(v) - b, "rmse": np.mean((v - b) ** 2) ** .5,
         "min": v.min(), "max": v.max(), "n_abs_over_3": int((abs(v) > 3).sum())}
    if np.isfinite(se).any():
        r["coverage"] = np.mean(np.abs(v - b) <= 1.96 * se)
    return {k: float(x) for k, x in r.items()}


if __name__ == "__main__":
    jobs = [(n, 777000 + 100 * i + k, REPS) for i, n in enumerate(NAMES) for k in range(CHUNKS)]
    res, beta = {}, {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for n, b, o in ex.map(job, jobs):
            res.setdefault(n, []).extend(o)
            beta[n] = b
    rep = {"status": "EXPLORATORY synthetic diagnosis, not locked", "reps": CHUNKS * REPS, "mechanisms": {}}
    for n in NAMES:
        a, b = np.array(res[n]), beta[n]
        ok = a[:, 10] == 1
        ms = {}
        for j, lab in enumerate(["uncorrected", "mle", "one_step_registered", "logF11", "logF22"]):
            sel = ok if lab in ("mle", "one_step_registered") else np.ones(len(a), bool)
            ms[lab] = summarise(a[sel, 2 * j], a[sel, 2 * j + 1], b)
        bad = ok & (abs(a[:, 4]) > 3)
        rep["mechanisms"][n] = {"true_log_hr": b, "converged": int(ok.sum()), "methods": ms,
                                "exploded_mle_onestep_se": a[bad][:, [2, 4, 3]].tolist()}
        print(f"\n== {n} true={b:.3f} converged={ok.sum()}/{len(a)}")
        for lab, r in ms.items():
            print(f"{lab:20s}", " ".join(f"{k}={x:.3f}" for k, x in r.items()))
        print("exploded [mle, one-step, se]:", np.round(a[bad][:8][:, [2, 4, 3]], 2).tolist())
    OUT.write_text(json.dumps(rep, indent=1))
