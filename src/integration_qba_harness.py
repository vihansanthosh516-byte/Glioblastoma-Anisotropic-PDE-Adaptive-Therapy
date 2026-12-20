"""One harness for the label-error QBA tests (fix plan Phase 2, paper/FIX_PLAN_2026-12-20.md).

- bias_for: the ONE place that builds BiasParams (all fields, validated).
- gen_single: single-caller data generator (same model as v10; Phase 3 makes it harder).
- fit_row: every method gets the SAME Se/Sp from one BiasParams (fixes bug N1).
- REGISTRY: point estimators on saved rows; v10_blend is a FROZEN copy (no imports from search scripts, P-3).
- exact_interval / coverage: profile-LR interval with interpolated roots and no slack (I-5).
  Only the full correction has an interval; the v10 blend is point-only (I-4).
- write_hash: SHA-256 of an output into paper/integration_output_hashes.md (P-4).
"""
import hashlib
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import integration_qba_learn as L
from integration_qba_correct import BiasParams
from integration_qba_multi_test import outcome
from integration_qba_rivals import mcsimex
from integration_qba_sim import BASE

ROOT = Path(__file__).resolve().parent.parent
HASHES = ROOT / "paper" / "integration_output_hashes.md"
Z = 1.959963984540054
BZ = np.array([0.2, -0.4, -0.2])
V10_CELLS = [(b, p) for p in (0.0, 0.10) for b in (0.0, 0.2, 0.4, 0.7)]
V10_DESIGN = (0.25, 0.5, 0.2, 1)  # frozen v7d constants c, h, a, k with kind "v4"
COL_NAIVE, COL_LOGF, COL_RC, COL_MC, N_ONE = 0, 1, 3, 20, 20


def bias_for(se, sp, p_fp, fp_diff_x=1.0, fp_rr_mgmt=1.0, onset_shares=None) -> BiasParams:
    b = BiasParams(se=se, sp=sp, p_fp=p_fp, fp_diff_x=fp_diff_x, fp_rr_mgmt=fp_rr_mgmt,
                   onset_shares=tuple(onset_shares or BASE.onset_shares))
    return b.validate()


def gen_single(rng, n, nev, beta, pfp, se, sp, lam0=0.02):
    x = (rng.random(n) < 0.5).astype(float)
    z = np.column_stack([rng.standard_normal(n), (rng.random(n) < 0.4).astype(float), rng.standard_normal(n)])
    t, e = outcome(rng, x, z, BZ, lam0, beta, pfp, nev)
    w = np.where(rng.random(n) < np.where(x == 1, 1 - se, 1 - sp), 1 - x, x)
    return SimpleNamespace(time=t, event=e, x_obs=w, x_true=x, z=z, mgmt=z[:, 1])


def fit_row(d, bias: BiasParams, rng) -> np.ndarray:
    """Columns: L.one (20) then MC-SIMEX beta, var. Both use bias.se / bias.sp."""
    return np.r_[L.one(d, bias), mcsimex(d, bias.se, bias.sp, rng)]


# --------------------------------------------------------------------------- estimators

def _curves(arr):
    fl = L.fine_curves(arr[:, :, :N_ONE])
    ok = np.isfinite(fl).all(axis=1)
    return np.nan_to_num(fl, nan=-1e9), ok


def correction(arr):
    fz, ok = _curves(arr)
    return np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)


def v10_blend(arr, se, sp):
    """Frozen copy of the locked v10 estimator (v7b prep + v7d est, design V10_DESIGN)."""
    c, h, a, k = V10_DESIGN
    fz, ok = _curves(arr)
    nv = arr[:, :, COL_NAIVE].ravel()
    corr = np.where(ok, L.point(fz, 0.35, 0.6, 1.0, 0.0), np.nan)
    lo, hi = L.interval(fz, 1.0, np.inf)
    s = np.clip((hi - lo) / 2 / 1.96, 0.02, 2.0)
    q = np.clip(2 - se - sp, 0.02, 1)
    D = corr - nv
    lam = D ** 2 / (D ** 2 + c * (0.2 / q) ** h * s ** 2 + 1e-12)
    e = np.where(np.isfinite(corr), nv + lam * D, nv)
    mc = arr[:, :, COL_MC].ravel()
    ai = np.clip(a * (q / 0.2) ** k, 0, 0.8)
    return np.where(np.isfinite(mc), (1 - ai) * e + ai * np.clip(mc, -3, 3), e)


REGISTRY = {
    "naive": lambda arr, se, sp: arr[:, :, COL_NAIVE].ravel(),
    "logF22": lambda arr, se, sp: arr[:, :, COL_LOGF].ravel(),
    "rc": lambda arr, se, sp: arr[:, :, COL_RC].ravel(),
    "mcsimex": lambda arr, se, sp: arr[:, :, COL_MC].ravel(),
    "correction": lambda arr, se, sp: correction(arr),
    "v10_blend": v10_blend,
}
HAS_INTERVAL = {"correction"}


# --------------------------------------------------------------------------- intervals and scores

def exact_interval(fl, c=1.05, si=1.0):
    """Profile-LR interval; roots linearly interpolated between FINE grid points."""
    fl = np.atleast_2d(fl)
    g = fl - 0.5 * (L.FINE / si) ** 2 if np.isfinite(si) else fl
    dev = 2 * (g.max(axis=1, keepdims=True) - g) - c * 3.8415  # <= 0 inside
    lo, hi = np.full(len(g), np.nan), np.full(len(g), np.nan)
    for i, r in enumerate(dev):
        inside = np.flatnonzero(r <= 0)
        if not len(inside):
            continue
        a, b = inside[0], inside[-1]
        lo[i] = L.FINE[a] if a == 0 else np.interp(0, [r[a], r[a - 1]], [L.FINE[a], L.FINE[a - 1]])
        hi[i] = L.FINE[b] if b == len(r) - 1 else np.interp(0, [r[b], r[b + 1]], [L.FINE[b], L.FINE[b + 1]])
    return lo, hi


def coverage(lo, hi, beta):
    """No slack. A NaN interval counts as a miss."""
    return ((lo <= beta) & (beta <= hi)).astype(float)


def rmse_by_cell(est, beta_cells, reps):
    bb = np.repeat(beta_cells, reps)
    return np.sqrt(np.nanmean(((est - bb).reshape(len(beta_cells), reps)) ** 2, axis=1))


def write_hash(path: Path, note: str = "") -> str:
    h = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    if not HASHES.exists():
        HASHES.write_text("# Output hashes (SHA-256), written right after each locked run\n\n")
    with HASHES.open("a") as f:
        f.write(f"- {date.today().isoformat()} `{Path(path).relative_to(ROOT).as_posix()}` {h} {note}\n")
    return h


def mle(arr):
    """Unshrunk profile MLE (argmax of the fine curve), clipped to [-3, 3]. Bug doc N7."""
    fz, ok = _curves(arr)
    return np.where(ok, np.clip(L.FINE[np.argmax(fz, axis=1)], -3, 3), np.nan)


REGISTRY["mle"] = lambda arr, se, sp: mle(arr)
