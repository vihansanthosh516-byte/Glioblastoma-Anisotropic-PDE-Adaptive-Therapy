"""Signal-plus-validation latent-label survival models (2026-12-21). FROZEN GATE CANDIDATE: signal_val (no purity).

PAVL, the purity-aware version below, was tried first and dropped: it lost to signal_val in development.

Idea: the CDKN2A label X (homozygous loss) is latent. Three sources enter one likelihood:
1. The raw array log2 signal S, through a tumour copy-number model that uses purity p and ploidy q:
   S | copies k ~ Normal(a + b*log2((p*k + 2(1-p)) / (p*q + 2(1-p))), sd), k = 0 -> X = 1, k in {1, 2, 3} -> X = 0,
   plus a 2% flat outlier part, with values at the data floor treated as censored. Fitted on all patients; validated patients have a known X.
2. The true label of a small validated subset (known X, not only Se/Sp).
3. Survival, through the latent-label proportional hazards likelihood with a logF(2,2) penalty on beta.
The emission step does not see survival. Prior art for the parts: CNVassoc (Subirana 2011, raw signal mixtures with
censored outcomes), two-phase likelihood (Tao 2021; sleev), purity models (ABSOLUTE, ASCAT). The combination is ours;
its novelty is NOT established.
Also here: rivals that need the signal or the validated labels.
"""
import numpy as np
from scipy import optimize
from scipy.special import ndtr

import integration_qba_harness as H
import integration_qba_learn as L
from integration_qba_core import cox_fit
from integration_qba_correct import _Problem

FLOOR = 0.02 / 5.0  # 2% flat outlier density over 5 log2 units


def _norm(s, m, sd):
    return np.exp(-0.5 * ((s - m) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))


def emission(S, p, q, val=None, x=None, lam=1.0, array=None, want=False):
    """Maximum likelihood for the purity-aware signal model. Returns f1, f0 (S given X = 1, 0) and the prevalence.

    The cBioPortal log2 values stop at a floor (about -1.29). A value at the floor is treated as censored: it adds
    P(signal <= floor), not a density. Patients without a checked label get weight lam.
    array: (a, b, log sd0, log sd1, log sd2) learned in another cohort; then only the class shares are fitted here. The floor is read from the data (the minimum, if at least 3 samples share it).
    """
    ratio = np.column_stack([(p * k + 2 * (1 - p)) / (p * q + 2 * (1 - p)) for k in range(4)])
    pred = np.log2(np.maximum(ratio, 0.02))
    lo = S.min()
    cens = S <= lo + 0.005
    cens = cens if cens.sum() >= 3 else np.zeros(len(S), bool)
    known = np.zeros(len(S), bool) if val is None else val

    def parts(th):
        sd = np.exp(th[[2, 3, 7, 7]])  # own noise for 0, 1 and 2+ copies (one-copy tumours vary most)
        m = th[0] + th[1] * pred
        d = np.where(cens[:, None], ndtr((lo - m) / sd), _norm(S[:, None], m, sd))
        w = np.exp(np.r_[th[4:7], 0.0])
        w = w / w.sum()
        f0 = 0.98 * d[:, 1:] @ (w[1:] / w[1:].sum()) + FLOOR
        return 0.98 * d[:, 0] + FLOOR, f0, w[0]

    def nll(th):
        f1, f0, w = parts(th)
        ll = np.where(known, np.where(x == 1, np.log(w * f1), np.log((1 - w) * f0)) if known.any() else 0.0,
                      np.log(w * f1 + (1 - w) * f0))
        # weak priors keep the fit stable with few losses
        return -(np.where(known, 1.0, lam) * ll).sum() + 0.5 * ((th[1] - 0.8) / 0.3) ** 2 + 0.5 * np.sum(((th[[2, 3, 7]] - np.log([0.2, 0.2, 0.05])) / 0.7) ** 2)

    th0 = np.r_[0.0, 0.8, np.log(0.2), np.log(0.2), np.log([0.12, 0.3, 1.0]) - np.log(0.1), np.log(0.05)]
    bounds = [(-0.4, 0.4), (0.3, 1.3), (-3, -0.4), (-3, -0.4), (-6, 6), (-6, 6), (-6, 6), (-4.5, -0.4)]
    if array is not None:
        for i, v in zip((0, 1, 2, 3, 7), array):
            th0[i], bounds[i] = v, (v, v)
    r = optimize.minimize(nll, th0, method="L-BFGS-B", options={"maxiter": 150}, bounds=bounds)
    return r.x[[0, 1, 2, 3, 7]] if want else parts(r.x)


def mixture(S, val=None, x=None, iters=300, lam=1.0, array=None, want=False):
    """Purity-blind 3-class normal mixture (CNVassoc idea). Lowest class = loss."""
    m, sd, w = np.array([-1.3, -0.5, 0.0]), np.array([0.2, 0.2, 0.1]), np.array([0.1, 0.25, 0.65])
    if array is not None:
        m, sd = array
    known = np.zeros(len(S), bool) if val is None else val
    for _ in range(iters):
        r = w * _norm(S[:, None], m, sd) + 1e-12
        if known.any():
            r[known & (x == 1), 1:] = 0
            r[known & (x == 0), 0] = 0
        g = r / r.sum(1, keepdims=True)
        g = g * np.where(known, 1.0, lam)[:, None]
        old, n = np.r_[m, sd, w], g.sum(0) + 1e-9
        if array is None:
            m = (g * S[:, None]).sum(0) / n
            sd = np.clip(np.sqrt((g * (S[:, None] - m) ** 2).sum(0) / n), 0.05, 0.6)
        w = n / n.sum()
        if np.max(np.abs(np.r_[m, sd, w] - old)) < 1e-6:
            break
    if want == "all":
        return m, sd, w
    if want:
        return m, sd
    d = _norm(S[:, None], m, sd)
    return 0.98 * d[:, 0] + FLOOR, 0.98 * (d[:, 1:] @ (w[1:] / w[1:].sum())) + FLOOR, w[0]


def latent_fit(d, f1, f0, val=None):
    """Latent-label PH likelihood with per-patient label evidence f1, f0; known labels where val is True."""
    prob = _Problem(d.time, d.event, d.x_obs, d.z, d.mgmt, H.bias_for(0.9, 0.9, 0.0), 6)
    lm = {1: np.log(f1), 0: np.log(f0)}
    if val is not None:
        lm = {k: np.where(val, np.where(d.x_true == k, 0.0, -50.0), lm[k]) for k in (0, 1)}
    prob.log_m = lm
    return float(L.fit_penalised(prob, prob.start(), "logF", 2.0)[0][0])


def cox1(d, label):
    return float(cox_fit(d.time, d.event, np.column_stack([label, d.z])).beta[0])


def pavl(d, val):
    f1, f0, _ = emission(d.S, d.p, d.q, val, d.x_true)
    return latent_fit(d, f1, f0, val)


def signal_methods(d, val, se, sp, gbm_array):
    """PAVL and the rivals that use the signal or the validated labels. d.x_true is read only where val is True."""
    f1, f0, w = emission(d.S, d.p, d.q, val, d.x_true)
    m1, m0, _ = mixture(d.S)
    v1, v0, _ = mixture(d.S, val, d.x_true)
    a1, a0, _ = mixture(d.S, val, d.x_true, lam=0.0)
    t1, t0, _ = mixture(d.S, val, d.x_true, lam=0.0, array=gbm_array)
    g1, g0 = np.where(d.x_obs == 1, se, 1 - se), np.where(d.x_obs == 1, 1 - sp, sp)
    post = np.where(val, d.x_true, w * f1 / (w * f1 + (1 - w) * f0))
    return {"PAVL": latent_fit(d, f1, f0, val),
            "cnvassoc_like": latent_fit(d, m1, m0),            # raw signal, no purity, no validation
            "signal_val": latent_fit(d, v1, v0, val),           # raw signal + checked labels, no purity
            "signal_val_checked": latent_fit(d, a1, a0, val),   # same, signal model from checked patients only
            "signal_val_gbm": latent_fit(d, t1, t0, val),       # same, signal model learned in TCGA-GBM
            "call_val_lik": latent_fit(d, g1, g0, val),         # two-phase likelihood with the yes/no call
            "naive_val_swap": cox1(d, np.where(val, d.x_true, d.x_obs)),  # naive, checked labels replaced
            "hard_call": cox1(d, (post > 0.5).astype(float)),   # Cox on PAVL's best-guess label
            "soft_call": cox1(d, post)}                         # Cox on the probability (regression calibration)
