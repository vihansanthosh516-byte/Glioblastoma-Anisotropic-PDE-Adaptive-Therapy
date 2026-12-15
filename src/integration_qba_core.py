"""Closed-form pieces of the loop-4 integration plan.

Plan: paper/integration_plan_loop5_2026-12-14.md (loop 4 + section 0b). Sections implemented here:

* section 2   misclassified patients per 100 screened (enrolment table arithmetic)
* section 5.1 DerSimonian-Laird between-study tau for the PsP transport rows
* section 6.2 Schoenfeld events, with the attenuated log HR under exposure misclassification
* section 6.5 the exact large-sample limit of a naive (unadjusted) Cox fit under
  non-differential exposure misclassification; this is the "known attenuation" that the
  exposure-only validation gate compares the simulator against
* a Newton-Raphson Cox fitter (Breslow ties) used by the simulator; it is checked against
  lifelines in tests/test_integration_qba_core.py

No function here reads any data file.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import integrate, optimize, stats


class IntegrationValueError(ValueError):
    """An input is outside the domain where a formula is defined."""


def _require_prob(name: str, value: float, *, open_interval: bool = False) -> None:
    if not np.isfinite(value):
        raise IntegrationValueError(f"{name} must be finite, got {value!r}")
    if open_interval and not 0.0 < value < 1.0:
        raise IntegrationValueError(f"{name} must be in (0, 1), got {value!r}")
    if not open_interval and not 0.0 <= value <= 1.0:
        raise IntegrationValueError(f"{name} must be in [0, 1], got {value!r}")


def _require_identified(se: float, sp: float) -> None:
    _require_prob("sensitivity", se)
    _require_prob("specificity", sp)
    if se + sp <= 1.0:
        raise IntegrationValueError(
            f"Se + Sp must exceed 1 for the label to carry information (Se={se}, Sp={sp})"
        )


# --------------------------------------------------------------------------- section 2

def misclassified_per_100(prevalence: float, se: float, sp: float) -> float:
    """Expected misclassified patients per 100 screened: 100 * (p(1-Se) + (1-p)(1-Sp))."""
    _require_prob("prevalence", prevalence)
    _require_prob("sensitivity", se)
    _require_prob("specificity", sp)
    return 100.0 * (prevalence * (1.0 - se) + (1.0 - prevalence) * (1.0 - sp))


# --------------------------------------------------------------------------- section 6.2

def schoenfeld_events(
    hr_low: float, hr_high: float, prevalence: float, alpha: float = 0.05, power: float = 0.80
) -> float:
    """Events to separate hr_low from hr_high (two-sided alpha, given power), Schoenfeld 1983.

    D = (z_{1-alpha/2} + z_{power})^2 / (p (1 - p) (ln hr_high - ln hr_low)^2).
    """
    if hr_low <= 0 or hr_high <= 0:
        raise IntegrationValueError("hazard ratios must be positive")
    if math.isclose(hr_low, hr_high):
        raise IntegrationValueError("hr_low and hr_high must differ")
    _require_prob("prevalence", prevalence, open_interval=True)
    _require_prob("alpha", alpha, open_interval=True)
    _require_prob("power", power, open_interval=True)
    z_sum = stats.norm.ppf(1.0 - alpha / 2.0) + stats.norm.ppf(power)
    delta = math.log(hr_high) - math.log(hr_low)
    return float(z_sum**2 / (prevalence * (1.0 - prevalence) * delta**2))


def observed_prevalence(prevalence: float, se: float, sp: float) -> float:
    """Share labelled positive: p Se + (1 - p)(1 - Sp)."""
    _require_prob("prevalence", prevalence)
    _require_identified(se, sp)
    return prevalence * se + (1.0 - prevalence) * (1.0 - sp)


def predictive_values(prevalence: float, se: float, sp: float) -> tuple[float, float]:
    """(PPV, NPV) of the label."""
    _require_prob("prevalence", prevalence, open_interval=True)
    _require_identified(se, sp)
    p_star = observed_prevalence(prevalence, se, sp)
    if not 0.0 < p_star < 1.0:
        raise IntegrationValueError("label is constant; predictive values undefined")
    ppv = prevalence * se / p_star
    npv = (1.0 - prevalence) * sp / (1.0 - p_star)
    return ppv, npv


def attenuated_hr_mixture(hr: float, prevalence: float, se: float, sp: float) -> float:
    """Hazard ratio between label groups at t = 0 under non-differential misclassification.

    Each label group is a mixture of the true groups, so at t = 0
    HR* = (PPV HR + 1 - PPV) / ((1 - NPV) HR + NPV).
    This depends only on Se, Sp and prevalence (plan section 6.2 wording). It is exact at
    t = 0 and an approximation afterwards, because a mixture of proportional-hazards groups
    is not proportional; `cox_limit_misclassified` gives the exact large-sample Cox limit
    for a stated follow-up, and the pipeline reports both.
    """
    if hr <= 0:
        raise IntegrationValueError("hazard ratio must be positive")
    ppv, npv = predictive_values(prevalence, se, sp)
    return (ppv * hr + 1.0 - ppv) / ((1.0 - npv) * hr + npv)


@dataclass(frozen=True)
class Q3ClosedForm:
    hr_low: float
    hr_high: float
    prevalence: float
    se: float
    sp: float
    observed_prevalence: float
    hr_low_attenuated: float
    hr_high_attenuated: float
    events: float


def q3_closed_form(
    hr_low: float, hr_high: float, prevalence: float, se: float, sp: float,
    alpha: float = 0.05, power: float = 0.80,
) -> Q3ClosedForm:
    """Plan section 6.2: Schoenfeld events on the attenuated scale with the observed prevalence."""
    p_star = observed_prevalence(prevalence, se, sp)
    lo = attenuated_hr_mixture(hr_low, prevalence, se, sp)
    hi = attenuated_hr_mixture(hr_high, prevalence, se, sp)
    events = schoenfeld_events(lo, hi, p_star, alpha=alpha, power=power)
    return Q3ClosedForm(hr_low, hr_high, prevalence, se, sp, p_star, lo, hi, events)


# --------------------------------------------------------------------------- section 5.1

@dataclass(frozen=True)
class DerSimonianLaird:
    logits: tuple[float, ...]
    variances: tuple[float, ...]
    weights: tuple[float, ...]
    pooled_logit: float
    q: float
    c: float
    tau2: float
    tau: float
    k: int


def dersimonian_laird(events: list[int], totals: list[int]) -> DerSimonianLaird:
    """DerSimonian-Laird random-effects pooling of logit proportions.

    y_i = ln(a_i / b_i), v_i = 1/a_i + 1/b_i with b_i = total_i - a_i; no continuity
    correction (the plan uses none), so zero cells raise.
    """
    a = np.asarray(events, dtype=float)
    n = np.asarray(totals, dtype=float)
    if a.shape != n.shape or a.ndim != 1 or a.size < 2:
        raise IntegrationValueError("need >= 2 studies with matching events/totals")
    b = n - a
    if np.any(a <= 0) or np.any(b <= 0):
        raise IntegrationValueError("zero cell: logit undefined without continuity correction")
    y = np.log(a / b)
    v = 1.0 / a + 1.0 / b
    w = 1.0 / v
    pooled_fixed = float(np.sum(w * y) / np.sum(w))
    q = float(np.sum(w * (y - pooled_fixed) ** 2))
    c = float(np.sum(w) - np.sum(w**2) / np.sum(w))
    k = int(a.size)
    tau2 = max(0.0, (q - (k - 1)) / c)
    return DerSimonianLaird(
        logits=tuple(float(x) for x in y),
        variances=tuple(float(x) for x in v),
        weights=tuple(float(x) for x in w),
        pooled_logit=pooled_fixed,
        q=q, c=c, tau2=float(tau2), tau=float(math.sqrt(tau2)), k=k,
    )


# --------------------------------------------------------------------------- Cox fitter

@dataclass(frozen=True)
class CoxResult:
    beta: np.ndarray
    se: np.ndarray
    cov: np.ndarray
    loglik: float
    converged: bool
    n_iter: int


def cox_fit(
    time: np.ndarray, event: np.ndarray, covariates: np.ndarray,
    max_iter: int = 50, tol: float = 1e-9,
) -> CoxResult:
    """Cox partial-likelihood fit by Newton-Raphson with step halving; Breslow ties.

    Returns converged=False (and NaN SEs) instead of raising when the information matrix is
    singular or the iteration limit is hit, so the simulator can count failures.
    """
    t = np.asarray(time, dtype=float)
    d = np.asarray(event, dtype=bool)
    x = np.asarray(covariates, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    n, p = x.shape
    if t.shape != (n,) or d.shape != (n,):
        raise IntegrationValueError("time, event and covariates must have the same length")
    if not np.all(np.isfinite(t)) or not np.all(np.isfinite(x)):
        raise IntegrationValueError("non-finite time or covariate")

    order = np.argsort(-t, kind="mergesort")  # descending time: cumsum gives risk-set sums
    t, d, x = t[order], d[order], x[order]
    # Breslow ties: every member of a tie group sees the risk set that includes the whole group.
    last_of_group = np.r_[np.nonzero(np.diff(t))[0], n - 1]
    group_end = np.repeat(last_of_group, np.diff(np.r_[-1, last_of_group]))

    def pieces(beta: np.ndarray):
        eta = x @ beta
        eta_max = eta.max()
        r = np.exp(eta - eta_max)
        s0 = np.cumsum(r)[group_end]
        s1 = np.cumsum(r[:, None] * x, axis=0)[group_end]
        s2 = np.cumsum(r[:, None, None] * x[:, :, None] * x[:, None, :], axis=0)[group_end]
        ll = float(np.sum(eta[d] - eta_max - np.log(s0[d])))
        xbar = s1[d] / s0[d, None]
        grad = np.sum(x[d] - xbar, axis=0)
        info = np.sum(s2[d] / s0[d, None, None], axis=0) - xbar.T @ xbar
        return ll, grad, info

    beta = np.zeros(p)
    ll, grad, info = pieces(beta)
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        try:
            step = np.linalg.solve(info, grad)
        except np.linalg.LinAlgError:
            break
        scale = 1.0
        while scale > 1e-6:
            cand = beta + scale * step
            ll_c, grad_c, info_c = pieces(cand)
            if np.isfinite(ll_c) and ll_c >= ll - 1e-12:
                break
            scale /= 2.0
        else:
            break
        delta = ll_c - ll
        beta, ll, grad, info = cand, ll_c, grad_c, info_c
        if abs(delta) < tol and np.max(np.abs(scale * step)) < 1e-6:
            converged = True
            break
    try:
        cov = np.linalg.inv(info)
        se = np.sqrt(np.diag(cov))
        if not np.all(np.isfinite(se)):
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        cov = np.full((p, p), np.nan)
        se = np.full(p, np.nan)
        converged = False
    return CoxResult(beta=beta, se=se, cov=cov, loglik=ll, converged=converged, n_iter=it)


# --------------------------------------------------------------------------- exact Cox limit

def cox_limit_misclassified(
    hr: float, prevalence: float, se: float, sp: float, event_fraction: float,
    baseline_rate: float = 1.0,
) -> float:
    """Large-sample limit of the naive unadjusted Cox log HR on the misclassified label.

    Model: exponential event times with hazard baseline_rate * hr**X, administrative
    censoring at tau chosen so that P(T <= tau) = event_fraction, no other error.
    The limit b* solves the population score equation of the misspecified Cox model
    (Struthers and Kalbfleisch 1986):
        sum_g m_g int_0^tau f_g(t) [a_g - S1(t; b) / S0(t; b)] dt = 0,
    over the four (label a, truth x) groups g with mass m_g.
    """
    if hr <= 0:
        raise IntegrationValueError("hazard ratio must be positive")
    _require_prob("event_fraction", event_fraction, open_interval=True)
    _require_prob("prevalence", prevalence, open_interval=True)
    _require_identified(se, sp)
    rates = {0: baseline_rate, 1: baseline_rate * hr}
    groups = []  # (label a, rate, mass)
    for x, px in ((1, prevalence), (0, 1.0 - prevalence)):
        p_label1 = se if x == 1 else 1.0 - sp
        for a, pa in ((1, p_label1), (0, 1.0 - p_label1)):
            if px * pa > 0:
                groups.append((a, rates[x], px * pa))

    def frac(tau: float) -> float:
        return sum(m * (1.0 - math.exp(-lam * tau)) for _, lam, m in groups) - event_fraction

    hi = 1.0
    while frac(hi) < 0:
        hi *= 2.0
        if hi > 1e8:
            raise IntegrationValueError("could not reach the requested event fraction")
    tau = optimize.brentq(frac, 0.0, hi, xtol=1e-12)

    def score(b: float) -> float:
        def integrand(t: float) -> float:
            surv = [(a, lam, m, math.exp(-lam * t)) for a, lam, m in groups]
            s0 = sum(m * s * math.exp(b * a) for a, _, m, s in surv)
            s1 = sum(m * s * math.exp(b) for a, _, m, s in surv if a == 1)
            ratio = s1 / s0
            return sum(m * lam * s * (a - ratio) for a, lam, m, s in surv)
        val, _ = integrate.quad(integrand, 0.0, tau, epsabs=1e-12, epsrel=1e-10, limit=200)
        return val

    return float(optimize.brentq(score, -10.0, 10.0, xtol=1e-12))
