"""Correction of a CDKN2A log HR for exposure-label error and false early progression calls.

Plan sections 6.3, 6.4 and 0b-D6 (paper/integration_plan_loop5_2026-12-14.md).

Estimator (record level). The true label X is latent. Given bias parameters (Se, Sp, p_FP,
its MGMT and X multipliers, the onset distribution), the observed-data likelihood is

    L_i = sum_x pi_x(z_i) P(X*_i | x) S_T(t_i | x, z_i) [h_T S_U + p g(t_i)]^d_i S_U(t_i)^(1-d_i)

where T is the true PFS time (piecewise-exponential baseline, K pieces cut at observed-event
quantiles, log HR beta for X, gamma for Z), U is the PsP-call time (probability p_i(x), onset
density g, CDF G, S_U = 1 - p G) and pi_x(z) is a logistic model for X given Z. Maximising L
over (beta, gamma, log lambda, alpha) gives a corrected conditional log HR with a
model-based SE from the observed information (numerical Hessian of the analytic gradient).
False events are handled as an independent competing process, which is exactly the
multiple-imputation "event shift" of plan v11 integrated analytically instead of imputed.

PBA (plan section 6.3): per draw, sample the bias parameters from their priors, refit, add a
normal draw with the sampling SE; the 2.5/97.5 percentiles form the interval.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np
from scipy import optimize
from scipy.special import expit, log_expit

from integration_qba_core import IntegrationValueError, cox_fit
from integration_qba_sim import ONSET_EDGES_WEEKS

_EPS = 1e-12


@dataclass(frozen=True)
class BiasParams:
    se: float
    sp: float
    p_fp: float = 0.0
    fp_diff_x: float = 1.0
    fp_rr_mgmt: float = 1.0
    onset_shares: tuple[float, float, float] = (0.5, 0.3, 0.2)
    onset_edges: tuple[float, float, float, float] = ONSET_EDGES_WEEKS

    def validate(self) -> "BiasParams":
        if not (0 <= self.se <= 1 and 0 <= self.sp <= 1) or self.se + self.sp <= 1:
            raise IntegrationValueError(f"unidentified Se/Sp ({self.se}, {self.sp})")
        if not 0 <= self.p_fp <= 1:
            raise IntegrationValueError(f"p_fp={self.p_fp} outside [0, 1]")
        if not math.isclose(sum(self.onset_shares), 1.0):
            raise IntegrationValueError("onset shares must sum to 1")
        return self


def _onset_pdf_cdf(t: np.ndarray, shares, edges) -> tuple[np.ndarray, np.ndarray]:
    edges = np.asarray(edges, dtype=float)
    shares = np.asarray(shares, dtype=float)
    widths = np.diff(edges)
    dens = shares / widths
    g = np.zeros_like(t)
    big_g = np.zeros_like(t)
    for j in range(len(shares)):
        inside = (t > edges[j]) & (t <= edges[j + 1])
        g = np.where(inside, dens[j], g)
        covered = np.clip(t - edges[j], 0.0, widths[j])
        big_g = big_g + dens[j] * covered
    return g, np.clip(big_g, 0.0, 1.0)


@dataclass(frozen=True)
class CorrectedFit:
    beta: float
    se: float
    converged: bool
    loglik: float
    n_pieces: int
    message: str
    beta_mle: float = float("nan")


class _Problem:
    """Pre-computed design for the latent-label piecewise-exponential likelihood."""

    def __init__(self, time, event, x_obs, z, mgmt, bias: BiasParams, n_pieces: int):
        self.t = np.asarray(time, dtype=float)
        self.d = np.asarray(event, dtype=bool)
        self.xs = np.asarray(x_obs, dtype=float)
        z = np.asarray(z, dtype=float)
        self.z = z.reshape(len(self.t), -1) if z.size else np.zeros((len(self.t), 0))
        self.mgmt = np.asarray(mgmt, dtype=float)
        n = len(self.t)
        if not (len(self.d) == len(self.xs) == len(self.mgmt) == len(self.z) == n):
            raise IntegrationValueError("inputs must have equal length")
        if self.d.sum() < n_pieces:
            raise IntegrationValueError("fewer events than baseline pieces")
        if not np.all(np.isin(self.xs, (0.0, 1.0))):
            raise IntegrationValueError("x_obs must be 0/1")
        self.q = self.z.shape[1]
        ev_t = np.sort(self.t[self.d])
        inner = np.quantile(ev_t, np.arange(1, n_pieces) / n_pieces)
        cuts = np.r_[0.0, np.unique(inner), np.inf]
        self.k = len(cuts) - 1
        lo, hi = cuts[:-1], cuts[1:]
        self.expo = np.clip(self.t[:, None] - lo[None, :], 0.0, (hi - lo)[None, :])
        self.piece = np.clip(np.searchsorted(cuts, self.t, side="left") - 1, 0, self.k - 1)
        self.onehot = np.zeros((n, self.k))
        self.onehot[np.arange(n), self.piece] = 1.0

        bias.validate()
        g, big_g = _onset_pdf_cdf(self.t, bias.onset_shares, bias.onset_edges)
        self.p = {}
        self.s_u = {}
        self.pg = {}
        for x in (0, 1):
            p = np.clip(bias.p_fp * bias.fp_diff_x**x * bias.fp_rr_mgmt**self.mgmt, 0.0, 0.95)
            self.p[x] = p
            self.s_u[x] = 1.0 - p * big_g
            self.pg[x] = p * g
        # log P(X* | x): x = 1 -> Se / 1 - Se; x = 0 -> 1 - Sp / Sp
        self.log_m = {
            1: np.log(np.clip(np.where(self.xs == 1, bias.se, 1 - bias.se), _EPS, 1.0)),
            0: np.log(np.clip(np.where(self.xs == 1, 1 - bias.sp, bias.sp), _EPS, 1.0)),
        }
        self.zi = np.column_stack([np.ones(n), self.z])
        self.n_par = 1 + self.q + self.k + 1 + self.q

    def unpack(self, th):
        q, k = self.q, self.k
        beta = th[0]
        gamma = th[1:1 + q]
        loglam = th[1 + q:1 + q + k]
        alpha = th[1 + q + k:]
        return beta, gamma, loglam, alpha

    def nll_grad(self, th, per_subject: bool = False):
        beta, gamma, loglam, alpha = self.unpack(th)
        lam = np.exp(loglam)
        zg = self.z @ gamma if self.q else np.zeros(len(self.t))
        base = self.expo @ lam
        lam_i = lam[self.piece]
        a_lin = self.zi @ alpha
        log_pi = {1: log_expit(a_lin), 0: log_expit(-a_lin)}
        log_a, h_cum, r = {}, {}, {}
        for x in (0, 1):
            e = np.exp(beta * x + zg)
            hc = e * base
            h = e * lam_i
            term = h * self.s_u[x] + self.pg[x]
            ll_x = -hc + np.where(self.d, np.log(np.maximum(term, 1e-300)),
                                  np.log(np.maximum(self.s_u[x], 1e-300)))
            r[x] = np.where(self.d, h * self.s_u[x] / np.maximum(term, 1e-300), 0.0)
            h_cum[x] = hc
            log_a[x] = log_pi[x] + self.log_m[x] + ll_x
        ll = np.logaddexp(log_a[0], log_a[1])
        w1 = np.exp(log_a[1] - ll)
        w = {0: 1.0 - w1, 1: w1}
        common = {x: -h_cum[x] + r[x] for x in (0, 1)}  # r already zero where d == 0
        neg_e_sum = -(w[0] * np.exp(zg) + w[1] * np.exp(beta + zg))
        if not per_subject:
            g_beta = np.sum(w[1] * common[1])
            g_gamma = self.z.T @ (w[0] * common[0] + w[1] * common[1]) if self.q else np.zeros(0)
            g_loglam = lam * (self.expo.T @ neg_e_sum) + self.onehot.T @ (w[0] * r[0] + w[1] * r[1])
            g_alpha = self.zi.T @ (w1 - expit(a_lin))
            grad = np.r_[g_beta, g_gamma, g_loglam, g_alpha]
            return -float(ll.sum()), -grad
        # per-patient score contributions u_i (rows), positive log-likelihood scale
        u = np.column_stack([
            w[1] * common[1],
            self.z * (w[0] * common[0] + w[1] * common[1])[:, None],
            self.expo * lam[None, :] * neg_e_sum[:, None] + self.onehot * (w[0] * r[0] + w[1] * r[1])[:, None],
            self.zi * (w1 - expit(a_lin))[:, None],
        ])
        return ll, u

    def subject_scores(self, th) -> tuple[np.ndarray, np.ndarray]:
        """Per-patient log-likelihood (n,) and score contributions (n, n_par)."""
        return self.nll_grad(th, per_subject=True)

    def start(self) -> np.ndarray:
        cov = np.column_stack([self.xs, self.z]) if self.q else self.xs[:, None]
        naive = cox_fit(self.t, self.d, cov)
        b = naive.beta if naive.converged else np.zeros(cov.shape[1])
        zg = self.z @ b[1:] if self.q else 0.0
        e = np.exp(b[0] * self.xs + zg)
        ev = self.onehot.T @ self.d.astype(float)
        risk = self.expo.T @ e
        loglam = np.log(np.maximum(ev, 0.5) / np.maximum(risk, 1e-12))
        pbar = np.clip(self.xs.mean(), 0.02, 0.98)
        alpha = np.r_[math.log(pbar / (1 - pbar)), np.zeros(self.q)]
        return np.r_[b, loglam, alpha]


def bias_reduction_step(u: np.ndarray, h_i: np.ndarray) -> np.ndarray:
    """One-step bias-reducing adjustment I^-1 A (plan loop 5, section 0b-D6).

    A_r = 1/2 tr{I^-1 (P_r + Q_r)} (Kosmidis and Firth 2009), with per-patient estimates
    P_r = sum_i u_i u_i' u_ir and Q_r = sum_i H_i u_ir (K-F: Q_r = -E[j U_r], j = -H), I = sum_i (-H_i).
    u: (n, m) score contributions; h_i: (n, m, m) per-patient Hessians (log-likelihood scale).
    Returns the vector added to the MLE.
    """
    info = -h_i.sum(axis=0)
    info_inv = np.linalg.inv(0.5 * (info + info.T))
    p = np.einsum("ia,ib,ir->rab", u, u, u)
    q = np.einsum("iab,ir->rab", h_i, u)
    a = 0.5 * np.einsum("ab,rba->r", info_inv, p + q)
    return info_inv @ a


def fit_corrected(time, event, x_obs, z, mgmt, bias: BiasParams, n_pieces: int = 6,
                  bias_reduction: bool = True) -> CorrectedFit:
    """Corrected conditional log HR for X (see module docstring).

    With bias_reduction (plan loop 5 0b-D6, the registered estimator) `beta` is the one-step
    bias-reduced MLE and `beta_mle` the plain MLE; SE is the observed-information SE at the MLE.
    """
    prob = _Problem(time, event, x_obs, z, mgmt, bias, n_pieces)
    th0 = prob.start()
    res = optimize.minimize(prob.nll_grad, th0, jac=True, method="L-BFGS-B",
                            options={"maxiter": 1000, "gtol": 1e-7, "ftol": 1e-12})
    th = res.x
    ok = bool(res.success) and bool(np.all(np.isfinite(th)))
    # Per-patient Hessians: central differences of the analytic per-patient scores.
    m = prob.n_par
    n = len(prob.t)
    h_i = np.empty((n, m, m))
    for j in range(m):
        step = 1e-5 * max(1.0, abs(th[j]))
        e = np.zeros(m)
        e[j] = step
        h_i[:, :, j] = (prob.subject_scores(th + e)[1] - prob.subject_scores(th - e)[1]) / (2 * step)
    h_i = 0.5 * (h_i + h_i.transpose(0, 2, 1))
    hess = -h_i.sum(axis=0)  # observed information (Hessian of the negative log-likelihood)
    beta_br = float("nan")
    try:
        cov = np.linalg.inv(hess)
        var = cov[0, 0]
        if not np.isfinite(var) or var <= 0:
            raise np.linalg.LinAlgError("non-positive variance")
        se = float(math.sqrt(var))
        if bias_reduction:
            u = prob.subject_scores(th)[1]
            step_vec = bias_reduction_step(u, h_i)
            if not np.all(np.isfinite(step_vec)):
                raise np.linalg.LinAlgError("non-finite bias-reduction step")
            beta_br = float(th[0] + step_vec[0])
    except np.linalg.LinAlgError:
        se, ok = float("nan"), False
    beta = beta_br if bias_reduction else float(th[0])
    return CorrectedFit(beta=beta, se=se, converged=ok, loglik=-float(res.fun),
                        n_pieces=prob.k, message=str(res.message), beta_mle=float(th[0]))


# --------------------------------------------------------------------------- priors and PBA

@dataclass(frozen=True)
class Prior:
    """Beta(a, b) prior, or a fixed value when b == 0 (a is then the value)."""
    a: float
    b: float = 0.0

    @staticmethod
    def fixed(value: float) -> "Prior":
        return Prior(float(value), 0.0)

    @staticmethod
    def beta_mean_ess(mean: float, ess: float) -> "Prior":
        if not 0 < mean < 1 or ess <= 0:
            raise IntegrationValueError("Beta prior needs 0 < mean < 1 and ess > 0")
        return Prior(mean * ess, (1 - mean) * ess)

    @staticmethod
    def from_counts(successes: int, trials: int) -> "Prior":
        """Beta(successes + 1, failures + 1) from a 2 x 2 cell (uniform base prior)."""
        if not 0 <= successes <= trials:
            raise IntegrationValueError("need 0 <= successes <= trials")
        return Prior(successes + 1.0, trials - successes + 1.0)

    @property
    def is_fixed(self) -> bool:
        return self.b == 0.0

    def mean(self) -> float:
        return self.a if self.is_fixed else self.a / (self.a + self.b)

    def draw(self, rng: np.random.Generator) -> float:
        return self.a if self.is_fixed else float(rng.beta(self.a, self.b))

    def shifted(self, delta: float) -> "Prior":
        """Same concentration, mean moved by delta (misspecified-prior arm)."""
        if self.is_fixed:
            return Prior.fixed(float(np.clip(self.a + delta, 0.0, 1.0)))
        ess = self.a + self.b
        return Prior.beta_mean_ess(float(np.clip(self.mean() + delta, 1e-4, 1 - 1e-4)), ess)


@dataclass(frozen=True)
class BiasPrior:
    se: Prior
    sp: Prior
    p_fp: Prior
    fp_diff_x: float = 1.0
    fp_rr_mgmt: float = 1.0
    onset_shares: tuple[float, float, float] = (0.5, 0.3, 0.2)

    def draw(self, rng: np.random.Generator, max_tries: int = 100) -> tuple[BiasParams, int]:
        """Draw identified parameters; returns (params, rejected draws with Se + Sp <= 1)."""
        for tries in range(max_tries):
            se, sp = self.se.draw(rng), self.sp.draw(rng)
            if se + sp > 1.0:
                return BiasParams(se=se, sp=sp, p_fp=self.p_fp.draw(rng), fp_diff_x=self.fp_diff_x,
                                  fp_rr_mgmt=self.fp_rr_mgmt, onset_shares=self.onset_shares), tries
        raise IntegrationValueError("prior puts almost no mass on Se + Sp > 1")

    def misspecified(self, delta: float = -0.05) -> "BiasPrior":
        """Plan section 6.3 misspecified arm: Se and Sp priors centred 0.05 lower."""
        return replace(self, se=self.se.shifted(delta), sp=self.sp.shifted(delta))

    def centre(self) -> BiasParams:
        return BiasParams(se=self.se.mean(), sp=self.sp.mean(), p_fp=self.p_fp.mean(),
                          fp_diff_x=self.fp_diff_x, fp_rr_mgmt=self.fp_rr_mgmt,
                          onset_shares=self.onset_shares)


@dataclass(frozen=True)
class PBAResult:
    median: float
    lo: float
    hi: float
    n_draws: int
    n_failed: int
    n_rejected: int


def pba_interval(time, event, x_obs, z, mgmt, prior: BiasPrior, n_draws: int,
                 rng: np.random.Generator, level: float = 0.95, n_pieces: int = 6) -> PBAResult:
    """Probabilistic bias analysis: bias draw -> corrected fit -> + N(0, SE^2); percentiles."""
    if n_draws < 1:
        raise IntegrationValueError("n_draws must be >= 1")
    samples = []
    failed = rejected = 0
    for _ in range(n_draws):
        params, rej = prior.draw(rng)
        rejected += rej
        try:
            f = fit_corrected(time, event, x_obs, z, mgmt, params, n_pieces=n_pieces)
        except IntegrationValueError:
            failed += 1
            continue
        if not f.converged:
            failed += 1
            continue
        samples.append(f.beta + rng.standard_normal() * f.se)
    if not samples:
        nan = float("nan")
        return PBAResult(nan, nan, nan, n_draws, failed, rejected)
    s = np.asarray(samples)
    tail = (1.0 - level) / 2.0
    return PBAResult(median=float(np.median(s)), lo=float(np.quantile(s, tail)),
                     hi=float(np.quantile(s, 1.0 - tail)), n_draws=n_draws, n_failed=failed,
                     n_rejected=rejected)
