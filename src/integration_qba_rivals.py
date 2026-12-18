"""Fresh locked test: v3 learned design vs published rivals. SYNTHETIC data only.

Rivals (all on the same fake studies):
  naive    Cox on the observed (error-prone) label and events.
  mcsimex  MC-SIMEX (Kuchenhoff, Mwalili, Lesaffre 2006) for the misclassified label with the known
           matrix; quadratic extrapolation; variance by the Stefanski-Cook SIMEX formula. It corrects
           the label only (no published SIMEX for false early progression events).
  rc       our regression-calibration adaptation (already a rival in v3).
  rake     generalized raking (Oh et al. 2021; Boe et al. 2021): a 20% random validation subset with the
           TRUE label and TRUE events (false events censored), weights calibrated to the full-cohort
           naive Cox influence function, weighted Cox. Uses truth data v3 does not get.
  valonly  weighted Cox on the 20% validation subset alone (no calibration).
Rules (locked before the run): see paper/integration_rivals_lock_2026-12-18.md.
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

import integration_qba_learn as L
from integration_qba_correct import BiasParams
from integration_qba_sim import simulate

L.SEED0["test4"] = 2_170_000_000
SEED, REPS, N_CELLS, VAL_FRAC = 2_170_000_001, 200, 54, 0.20
LAMS, B_SIMEX = np.array([0.5, 1.0, 1.5, 2.0]), 40
Z = 1.959963984540054


def wcox(t, d, X, w, b0=None):
    """Weighted Breslow Cox by Newton. Returns beta, inverse information, score residuals (n x p)."""
    n, p = X.shape
    o = np.argsort(-t, kind="mergesort")
    t, d, X, w = t[o], d[o].astype(bool), X[o], w[o]
    last = np.r_[np.nonzero(np.diff(t))[0], n - 1]
    ge = np.repeat(last, np.diff(np.r_[-1, last]))
    b = np.zeros(p) if b0 is None else b0.copy()

    def parts(b):
        r = w * np.exp(np.clip(X @ b, -30, 30))
        s0 = np.cumsum(r)[ge]
        s1 = np.cumsum(r[:, None] * X, axis=0)[ge]
        s2 = np.cumsum(r[:, None, None] * X[:, :, None] * X[:, None, :], axis=0)[ge]
        return r, s0, s1, s2
    ll_old = -np.inf
    for _ in range(60):
        r, s0, s1, s2 = parts(b)
        xb = s1 / s0[:, None]
        wd = w * d
        ll = np.sum(wd * (X @ b - np.log(s0)))
        g = (wd[:, None] * (X - xb)).sum(0)
        info = (wd[:, None, None] * (s2 / s0[:, None, None] - xb[:, :, None] * xb[:, None, :])).sum(0)
        try:
            step = np.linalg.solve(info, g)
        except np.linalg.LinAlgError:
            return np.full(p, np.nan), np.full((p, p), np.nan), None
        if ll < ll_old - 1e-9:
            step *= 0.5
        b, ll_old = b + step, ll
        if np.max(abs(step)) < 1e-9:
            break
    r, s0, s1, s2 = parts(b)
    xb = s1 / s0[:, None]
    # score residuals: d_i (x_i - xbar(t_i)) - sum_{event j, t_j <= t_i} w_j r_i / s0_j (x_i - xbar(t_j))
    # Weighted score = sum_i w_i res_i, with res_i = d_i (x_i - xbar_i)
    #   - exp(eta_i) * sum_{event j: t_j <= t_i} (w_j / s0_j) (x_i - xbar_j)
    ev = np.nonzero(d)[0]
    H = (t[:, None] >= t[ev][None, :]) * (w[ev] / s0[ev])[None, :]  # i at risk at event time j
    e = np.exp(np.clip(X @ b, -30, 30))
    res = d[:, None] * (X - xb) - e[:, None] * (H.sum(1)[:, None] * X - H @ xb[ev])
    inv = np.linalg.pinv(info)
    out = np.empty_like(res)
    out[o] = res
    return b, inv, out


def mcsimex(d, se, sp, rng):
    """MC-SIMEX for the label. Returns beta and variance (Stefanski-Cook)."""
    pi = np.array([[sp, 1 - se], [1 - sp, se]])  # column = true class, row = observed class
    ev, vec = np.linalg.eig(pi)
    X0 = np.column_stack([d.x_obs, d.z])
    b0, i0, _ = wcox(d.time, d.event, X0, np.ones(len(d.time)))
    bs, taus, ss = [b0[0]], [i0[0, 0]], [0.0]
    for lam in LAMS:
        pl = np.real(vec @ np.diag(ev ** lam) @ np.linalg.inv(vec))
        pl = np.clip(pl, 0, 1)
        flip_p = np.where(d.x_obs == 1, pl[0, 1], pl[1, 0])  # chance to move to the other class
        est, var = [], []
        for _ in range(B_SIMEX):
            xs = np.where(rng.random(len(flip_p)) < flip_p, 1 - d.x_obs, d.x_obs)
            b, i, _ = wcox(d.time, d.event, np.column_stack([xs, d.z]), np.ones(len(xs)), b0)
            est.append(b[0]), var.append(i[0, 0])
        bs.append(np.mean(est)), taus.append(np.mean(var)), ss.append(np.var(est, ddof=1))
    lam = np.r_[0.0, LAMS]
    q = lambda y: np.polyval(np.polyfit(lam, y, 2), -1.0)
    return q(np.array(bs)), max(q(np.array(taus)) - q(np.array(ss)), 1e-6)


def rake(d, rng):
    """Generalized raking with a VAL_FRAC validation subset (true label, true events)."""
    n = len(d.time)
    val = rng.random(n) < VAL_FRAC
    if val.sum() < 20:
        return (np.nan,) * 4
    X1 = np.column_stack([d.x_obs, d.z])
    _, inv1, sr = wcox(d.time, d.event, X1, np.ones(n))
    A = np.column_stack([np.ones(n), sr @ inv1[:, 0]])  # auxiliary: naive influence for the label effect
    w0 = np.where(val, n / val.sum(), 0.0)
    tot = A.sum(0)

    def f(g):
        w = w0 * np.exp(A @ g)
        return 0.5 * np.sum((A.T @ w - tot) ** 2)
    g = optimize.minimize(f, np.zeros(2), method="BFGS").x
    wr = w0 * np.exp(A @ g)
    tv, ev = d.time[val], (d.event & ~d.false_event)[val]
    Xv = np.column_stack([d.x_true, d.z])[val]
    out = []
    for w in (wr[val], w0[val]):
        b, inv, res = wcox(tv, ev, Xv, w)
        if res is None or not np.isfinite(b[0]):
            out += [np.nan, np.nan]
            continue
        u = (w[:, None] * res) @ inv  # robust sandwich, phase-2 sampling ignored -> mild over/under
        out += [b[0], float(np.sum(u[:, 0] ** 2))]
    return tuple(out)


def job(a):
    s, seed, reps = a
    rng = np.random.default_rng(seed)
    bias = BiasParams(se=s.se, sp=s.sp, p_fp=s.p_fp, onset_shares=s.onset_shares)
    rows = []
    for _ in range(reps):
        d = simulate(s, rng)
        base = L.one(d, bias)
        bm, vm = mcsimex(d, s.se, s.sp, rng)
        rows.append(np.r_[base, bm, vm, rake(d, rng)])
    return np.array(rows)


def main():
    out = L.OUTPUT / "integration_rivals_test_v3.json"
    if out.exists():
        raise SystemExit("already used")
    ss = L.settings("test4", N_CELLS)
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(s, SEED + i, REPS) for i, s in enumerate(ss)])))
    meta = np.array([[s.beta, s.se, s.sp, s.events, s.n, s.p_fp, s.prevalence] for s in ss])
    np.savez_compressed(L.OUTPUT / "integration_rivals_test_v3.npz", arr=arr, meta=meta)
    import integration_qba_rivals_score  # noqa: F401


if __name__ == "__main__":
    main()
