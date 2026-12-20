"""Phase 3: fair, harder generator for the label-error QBA (paper/FIX_PLAN_2026-12-20.md).

Truth can differ from the analysis model (bug doc I-1, I-6..I-9):
- weibull_k != 1: non-exponential baseline. beta_late: beta changes after T_SWITCH weeks (non-PH).
- onset_true: true PsP onset shares differ from the assumed BASE shares. pfp_true != pfp_assumed.
- confound: true label depends on age and MGMT (logistic, real TCGA label/covariate coefficients).
- purity_diff: caller Se falls with low tumour purity; purity also lowers hazard and is NOT given to methods.
- cens: random dropout fraction, before the stop at the nev-th event.
Methods never see truth Se/Sp: they get a posterior from a simulated validation sample (I-2).
Time unit: weeks after the end of radiotherapy.
"""
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import expit, logsumexp

import integration_qba_learn as L
from integration_qba_harness import BZ, bias_for, fit_row
from integration_qba_core import cox_fit
from integration_qba_sim import BASE, onset_draw

T_SWITCH, PSP_WINDOW, LAM0 = 26.0, 12.0, 0.02
COEF_FILE = L.OUTPUT / "integration_gen3_coefs.json"


@dataclass(frozen=True)
class Cell:
    beta: float
    pfp_true: float
    pfp_assumed: float
    se: float = 0.92
    sp: float = 0.83
    weibull_k: float = 1.0
    beta_late: float | None = None
    onset_true: tuple | None = None
    confound: bool = False
    purity_diff: bool = False
    cens: float = 0.2
    n: int = 300
    nev: int = 220
    n_val: int = 100


def load_coefs():
    return json.loads(COEF_FILE.read_text())


def _h0_inv(h, k):
    return h ** (1.0 / k) / LAM0


def gen(rng, c: Cell, coefs):
    n = c.n
    age = rng.standard_normal(n)
    mg = (rng.random(n) < 0.4).astype(float)
    z3 = rng.standard_normal(n)
    z = np.column_stack([age, mg, z3])
    p1 = expit(coefs["a0"] + coefs["a_age"] * age + coefs["a_mgmt"] * mg) if c.confound else np.full(n, 0.5)
    x = (rng.random(n) < p1).astype(float)
    purity = rng.beta(6, 2, n)  # mean 0.75
    zb = z @ BZ + (-1.0 * (purity - 0.75) if c.purity_diff else 0.0)
    k = c.weibull_k
    E = rng.exponential(1.0, n)
    r1 = np.exp(c.beta * x + zb)
    if c.beta_late is None:
        tp = _h0_inv(E / r1, k)
    else:
        r2 = np.exp(c.beta_late * x + zb)
        hs = (LAM0 * T_SWITCH) ** k
        tp = np.where(E <= r1 * hs, _h0_inv(E / r1, k), _h0_inv(hs + (E - r1 * hs) / r2, k))
    shares = c.onset_true or BASE.onset_shares
    u = np.where(rng.random(n) < c.pfp_true, onset_draw(rng, n, shares), np.inf)
    ot = np.minimum(tp, u)
    drop = rng.random(n) < c.cens
    ct = np.where(drop, rng.random(n) * ot, np.inf)
    t = np.minimum(ot, ct)
    e = ot <= ct
    if e.sum() > c.nev:
        tau = np.sort(t[e])[c.nev - 1]
        e = e & (t <= tau)
        t = np.minimum(t, tau)
    se_i = np.clip(c.se + 0.6 * (purity - 0.75), 0.5, 1.0) if c.purity_diff else np.full(n, c.se)
    w = np.where(rng.random(n) < np.where(x == 1, 1 - se_i, 1 - c.sp), 1 - x, x)
    return SimpleNamespace(time=t, event=e.astype(bool), x_obs=w, x_true=x, z=z, mgmt=mg, purity=purity)


def validation(rng, se, sp, n_val=100):
    """Gold-standard validation sample. Beta(1,1) priors. Posterior means returned with Beta params."""
    x = (rng.random(n_val) < 0.5).astype(float)
    w = np.where(rng.random(n_val) < np.where(x == 1, 1 - se, 1 - sp), 1 - x, x)
    a_se, b_se = 1 + np.sum((x == 1) & (w == 1)), 1 + np.sum((x == 1) & (w == 0))
    a_sp, b_sp = 1 + np.sum((x == 0) & (w == 0)), 1 + np.sum((x == 0) & (w == 1))
    se_hat, sp_hat = a_se / (a_se + b_se), a_sp / (a_sp + b_sp)
    if se_hat + sp_hat <= 1.02:  # keep identified; rare at n_val 100
        se_hat, sp_hat = max(se_hat, 0.52), max(sp_hat, 0.52)
    return SimpleNamespace(se_hat=se_hat, sp_hat=sp_hat, a_se=a_se, b_se=b_se, a_sp=a_sp, b_sp=b_sp)


def psp_censor(t, e, window=PSP_WINDOW):
    """Clinical PsP rule: an event inside the window is not counted (censored at that time)."""
    e = np.asarray(e).astype(int)
    return np.asarray(t), np.where(np.asarray(t) <= window, 0, e)


def psp_naive(d):
    t, e = psp_censor(d.time, d.event)
    r = cox_fit(t, e.astype(bool), np.column_stack([d.x_obs, d.z]))
    return r.beta[0] if r.converged else np.nan


def fit_cell_row(d, v, pfp_assumed, rng):
    """Row = harness fit_row (22 cols, all methods get posterior-mean Se/Sp) + PsP-aware naive."""
    row = fit_row(d, bias_for(v.se_hat, v.sp_hat, pfp_assumed), rng)
    return np.r_[row, psp_naive(d)]


def pba_fine(coarse_curves):
    """Marginal profile log-lik over K Se/Sp draws: log mean exp of the K curves, then max set to 0."""
    f = []
    for row in coarse_curves:
        ok = np.isfinite(row)
        if ok.sum() < 5:
            continue
        f.append(PchipInterpolator(L.COARSE[ok], row[ok])(L.FINE))
    if not f:
        return np.full(len(L.FINE), np.nan)
    m = logsumexp(np.array(f), axis=0) - np.log(len(f))
    return m - m.max()


def pba_curves(d, v, pfp_assumed, K, rng):
    """Profile curves at K posterior Se/Sp draws (for pba_fine). Cost: K correction fits."""
    out = []
    for _ in range(K):
        se, sp = rng.beta(v.a_se, v.b_se), rng.beta(v.a_sp, v.b_sp)
        if se + sp <= 1.02:
            continue
        out.append(L.one(d, bias_for(se, sp, pfp_assumed))[5:])
    return out
