"""Statistics for Track C loop 4: Firth-penalised Cox, Xu-O'Quigley weighted Cox (average HR),
Grambsch-Therneau global PH test, Nelson-Aalen, chained-equation imputation, cluster bootstrap,
bootstrap test-inversion p-values, Holm and TOST, and the plan's decision rules.

R (mice, coxphf, coxphw) is not installed on this machine, so the plan's named R software is replaced
by these numpy implementations. Each is unit-tested against a known answer (tests/test_trackC_cdkn2a_*.py);
equality with the R packages is NOT verified. This substitution must be stated in the lock file.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.stats import chi2

# ============================================================================================
# Cox partial likelihood pieces (Breslow ties)
# ============================================================================================


@dataclass
class CoxFit:
    beta: np.ndarray
    cov: np.ndarray
    loglik: float
    converged: bool
    n_iter: int
    n: int
    n_events: int
    method: str
    notes: list = field(default_factory=list)

    @property
    def se(self) -> np.ndarray:
        return np.sqrt(np.clip(np.diag(self.cov), 0, None))


def _prep(time, event, X, weights=None):
    time = np.asarray(time, float)
    event = np.asarray(event, bool)
    X = np.atleast_2d(np.asarray(X, float))
    if X.shape[0] != time.shape[0]:
        X = X.T
    if X.shape[0] != time.shape[0]:
        raise ValueError("X rows must match time length")
    if not (np.all(np.isfinite(time)) and np.all(np.isfinite(X))):
        raise ValueError("time and X must be finite (impute before fitting)")
    order = np.argsort(time, kind="mergesort")
    t, e, Xs = time[order], event[order], X[order]
    # unique event times; risk set at t_j = {i : t_i >= t_j}; first index of each tied block
    uniq, first = np.unique(t, return_index=True)
    ev_times = np.unique(t[e])
    blk_first = first[np.searchsorted(uniq, ev_times)]
    d = np.array([int(np.sum(e & (t == u))) for u in ev_times])
    sx = np.array([Xs[e & (t == u)].sum(0) for u in ev_times]).reshape(len(ev_times), Xs.shape[1])
    w_ev = np.ones(len(ev_times)) if weights is None else np.asarray(weights, float)
    if w_ev.shape[0] != len(ev_times):
        raise ValueError("event-time weights must have one entry per unique event time")
    return t, e, Xs, ev_times, blk_first, d, sx, w_ev


def _rev_cumsum(a):
    return np.flip(np.cumsum(np.flip(a, 0), 0), 0)


def _risk_sums(Xs, beta, blk_first, third=False):
    eta = Xs @ beta
    eta -= eta.max()                         # scale-free: cancels in every ratio below
    w = np.exp(eta)
    S0 = _rev_cumsum(w)[blk_first]
    S1 = _rev_cumsum(w[:, None] * Xs)[blk_first]
    xx = Xs[:, :, None] * Xs[:, None, :]
    S2 = _rev_cumsum(w[:, None, None] * xx)[blk_first]
    S3 = None
    if third:
        xxx = xx[:, :, :, None] * Xs[:, None, None, :]
        S3 = _rev_cumsum(w[:, None, None, None] * xxx)[blk_first]
    return eta, S0, S1, S2, S3


def _cox_terms(Xs, e, beta, blk_first, d, sx, wv, third=False):
    eta, S0, S1, S2, S3 = _risk_sums(Xs, beta, blk_first, third)
    ll = float(np.sum(wv * ((sx @ beta) - d * (np.log(S0) + (Xs @ beta).max()))))
    m1 = S1 / S0[:, None]
    U = np.sum(wv[:, None] * (sx - d[:, None] * m1), 0)
    V = S2 / S0[:, None, None] - m1[:, :, None] * m1[:, None, :]
    I = np.sum((wv * d)[:, None, None] * V, 0)
    dI = None
    if third:
        p = Xs.shape[1]
        dI = np.zeros((p, p, p))
        coef = wv * d
        for r in range(p):
            s1r = S1[:, r] / S0
            term = (S3[:, :, :, r] / S0[:, None, None]
                    - S2 / S0[:, None, None] * s1r[:, None, None]
                    - (S2[:, :, r][:, :, None] * S1[:, None, :] + S1[:, :, None] * S2[:, r, :][:, None, :])
                    / (S0 ** 2)[:, None, None]
                    + 2 * m1[:, :, None] * m1[:, None, :] * s1r[:, None, None])
            dI[r] = np.sum(coef[:, None, None] * term, 0)
    return ll, U, I, dI


def _slogdet(I):
    sign, ld = np.linalg.slogdet(I)
    return ld if sign > 0 else -np.inf


def cox_fit(time, event, X, firth=True, event_time_weights=None, max_iter=100, tol=1e-9) -> CoxFit:
    """Newton-Raphson Cox fit with Breslow ties.

    firth=True: Firth (1993) / Heinze & Schemper (2001) penalised partial likelihood
      l*(b) = l(b) + 0.5 log|I(b)|, score U*_r = U_r + 0.5 tr(I^-1 dI/db_r); finite even under
      monotone likelihood (zero events in a group). Covariance = I(b_hat)^-1 (as coxphf reports).
    event_time_weights: per unique event time (for the weighted average-HR fit); firth must be False.
    Step halving on the (penalised) log-likelihood guarantees monotone ascent."""
    t, e, Xs, ev_times, blk_first, d, sx, wv = _prep(time, event, X, event_time_weights)
    if firth and event_time_weights is not None:
        raise ValueError("Firth penalty is not combined with event-time weights")
    p = Xs.shape[1]
    n_ev = int(e.sum())
    if n_ev == 0:
        raise ValueError("no events")
    beta = np.zeros(p)

    def objective(b):
        ll, U, I, dI = _cox_terms(Xs, e, b, blk_first, d, sx, wv, third=firth)
        if firth:
            ld = _slogdet(I)
            pen = ll + 0.5 * ld
            try:
                Iinv = np.linalg.inv(I)
            except np.linalg.LinAlgError:
                return -np.inf, U, I
            Ustar = U + 0.5 * np.array([np.trace(Iinv @ dI[r]) for r in range(p)])
            return pen, Ustar, I
        return ll, U, I

    obj, U, I = objective(beta)
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        try:
            step = np.linalg.solve(I, U)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(I, U, rcond=None)[0]
        step = np.clip(step, -5, 5)          # guard against wild first steps; does not bind at optimum
        lam = 1.0
        for _ in range(40):
            nb = beta + lam * step
            nobj, nU, nI = objective(nb)
            if np.isfinite(nobj) and nobj >= obj - 1e-12:
                break
            lam /= 2
        else:
            break
        beta, obj, U, I = nb, nobj, nU, nI
        if np.max(np.abs(lam * step)) < tol or np.max(np.abs(U)) < tol:
            converged = True
            break
    notes = []
    try:
        cov = np.linalg.inv(I)
    except np.linalg.LinAlgError:
        cov = np.full((p, p), np.nan)
        notes.append("singular information")
    if not firth and np.any(np.abs(beta) > 15):
        converged = False
        notes.append("monotone likelihood suspected (|beta| > 15)")
    ll_unpen = _cox_terms(Xs, e, beta, blk_first, d, sx, wv)[0]
    return CoxFit(beta, cov, ll_unpen, converged, it, len(t), n_ev,
                  "firth" if firth else ("weighted" if event_time_weights is not None else "cox"), notes)


# ============================================================================================
# Kaplan-Meier, Nelson-Aalen, average-HR weights, PH test
# ============================================================================================


def km_left_continuous(time, event):
    """Returns (unique event times, S(t-) at each, Y(t) at each, d(t))."""
    time = np.asarray(time, float)
    event = np.asarray(event, bool)
    ev = np.unique(time[event])
    Y = np.array([np.sum(time >= u) for u in ev], float)
    d = np.array([np.sum((time == u) & event) for u in ev], float)
    S_after = np.cumprod(1 - d / Y)
    S_before = np.r_[1.0, S_after[:-1]]
    return ev, S_before, Y, d


def nelson_aalen_at(time, event):
    """Cumulative hazard H(t_i) at each subject's own time (for the imputation model)."""
    time = np.asarray(time, float)
    event = np.asarray(event, bool)
    ev, _, Y, d = km_left_continuous(time, event)
    H = np.cumsum(d / Y)
    idx = np.searchsorted(ev, time, side="right") - 1
    return np.where(idx >= 0, H[np.clip(idx, 0, None)], 0.0)


def xu_oquigley_weights(time, event):
    """Event-time weights w(t_j) = S_hat(t_j-) * n / Y(t_j) (pooled KM).

    Since S(t-) * dN/Y = dF(t), each event time then counts in proportion to dF(t) rather than to how many
    subjects happen to be at risk, which removes the censoring dependence of the Cox estimand under non-PH
    (Xu & O'Quigley 2000). Without censoring S(t-) = Y/n and all weights equal 1 (ordinary Cox).
    Implementation chosen from the published principle; agreement with R coxphw is NOT verified."""
    ev, S_before, Y, _ = km_left_continuous(time, event)
    n = len(np.asarray(time))
    return S_before * n / Y


def average_hr_fit(time, event, X) -> CoxFit:
    return cox_fit(time, event, X, firth=False, event_time_weights=xu_oquigley_weights(time, event))


def schoenfeld_global_test(time, event, X, beta, cov) -> dict:
    """Grambsch & Therneau (1994) global PH test with the KM time transform (cox.zph default 'km'):
    T = (sum_k g~_k r_k)' V (sum_k g~_k r_k) * D / sum_k g~_k^2, chi-square with p df, where r_k are
    Schoenfeld residuals at the D event times, g~ the centred transform and V = cov(beta)."""
    time = np.asarray(time, float)
    event = np.asarray(event, bool)
    X = np.atleast_2d(np.asarray(X, float))
    if X.shape[0] != len(time):
        X = X.T
    order = np.argsort(time, kind="mergesort")
    t, e, Xs = time[order], event[order], X[order]
    w = np.exp(Xs @ beta - (Xs @ beta).max())
    S0 = _rev_cumsum(w)
    S1 = _rev_cumsum(w[:, None] * Xs)
    uniq, first = np.unique(t, return_index=True)
    blk = first[np.searchsorted(uniq, t)]           # risk set start for each subject's time
    ev_idx = np.where(e)[0]
    xbar = S1[blk[ev_idx]] / S0[blk[ev_idx]][:, None]
    r = Xs[ev_idx] - xbar                            # Schoenfeld residuals, one row per event
    km_t, S_before, Y, d = km_left_continuous(time, event)
    S_after = np.cumprod(1 - d / Y)
    g = 1 - S_after[np.searchsorted(km_t, t[ev_idx])]
    gc = g - g.mean()
    D = len(ev_idx)
    u = gc @ r
    denom = np.sum(gc ** 2)
    if denom <= 0 or not np.all(np.isfinite(cov)):
        return {"stat": math.nan, "df": Xs.shape[1], "p": math.nan}
    stat = float(u @ cov @ u * D / denom)
    return {"stat": stat, "df": int(Xs.shape[1]), "p": float(chi2.sf(stat, Xs.shape[1]))}


# ============================================================================================
# Chained-equation imputation (MICE-style, approximate Bayesian draws)
# ============================================================================================


def _logistic_fit(Z, y, ridge):
    """IRLS logistic regression with an L2 penalty on non-intercept terms. Returns (b, cov)."""
    n, k = Z.shape
    b = np.zeros(k)
    P = np.eye(k) * ridge
    P[0, 0] = 0.0
    for _ in range(50):
        mu = 1 / (1 + np.exp(-np.clip(Z @ b, -30, 30)))
        W = mu * (1 - mu)
        H = Z.T @ (W[:, None] * Z) + P
        g = Z.T @ (y - mu) - P @ b
        step = np.linalg.solve(H, g)
        b = b + step
        if np.max(np.abs(step)) < 1e-8:
            break
    mu = 1 / (1 + np.exp(-np.clip(Z @ b, -30, 30)))
    H = Z.T @ ((mu * (1 - mu))[:, None] * Z) + P
    return b, np.linalg.inv(H)


def _linear_fit(Z, y, ridge):
    k = Z.shape[1]
    P = np.eye(k) * ridge
    P[0, 0] = 0.0
    H = Z.T @ Z + P
    b = np.linalg.solve(H, Z.T @ y)
    resid = y - Z @ b
    dfree = max(len(y) - k, 1)
    s2 = float(resid @ resid) / dfree
    return b, np.linalg.inv(H), s2, dfree


def _standardise(A):
    A = np.asarray(A, float)
    mu = np.nanmean(A, 0)
    sd = np.nanstd(A, 0)
    sd[~np.isfinite(sd) | (sd == 0)] = 1.0
    return (A - mu) / sd


def mice_impute(data: dict, impute_vars: dict, aux: np.ndarray, m: int, rng: np.random.Generator,
                cycles: int = 10, ridge: float = 1.0, mgmt_delta: float = 0.0,
                delta_var: str = "mgmt") -> list:
    """Chained equations.

    data: name -> 1-D float array with NaN for missing (variables to be imputed and also used as predictors)
    impute_vars: name -> 'binary' | 'continuous'
    aux: fully observed auxiliary predictors (n x q): caller labels (+ missing indicators), TSS dummies,
         event indicator, Nelson-Aalen H(t).
    Each imputation draws regression coefficients from their approximate normal posterior (and sigma^2 from
    its scaled inverse-chi-square for continuous variables) before drawing missing values, so between-
    imputation variance reflects parameter uncertainty (Rubin 1987; van Buuren 2018, ch. 3).
    mgmt_delta: added to the linear predictor of `delta_var` when drawing (tipping-point analysis).
    ridge: L2 penalty on standardised predictors (separation guard; mice uses a tiny ridge, ours is larger
    because TSS dummies make separation likely at n ~ 140)."""
    names = list(impute_vars)
    n = len(next(iter(data.values())))
    miss = {k: np.isnan(np.asarray(data[k], float)) for k in names}
    out = []
    aux_s = _standardise(aux) if aux.size else np.zeros((n, 0))
    for _ in range(m):
        cur = {k: np.asarray(data[k], float).copy() for k in names}
        for k in names:                                    # start: random draws from observed values
            obs = cur[k][~miss[k]]
            if miss[k].any():
                if obs.size == 0:
                    raise ValueError(f"variable {k} entirely missing")
                cur[k][miss[k]] = rng.choice(obs, miss[k].sum())
        for _c in range(cycles if any(miss[k].any() for k in names) else 0):
            for k in names:
                if not miss[k].any():
                    continue
                others = [cur[j] for j in names if j != k]
                pred = np.column_stack([aux_s] + ([_standardise(np.column_stack(others))] if others else []))
                Z = np.column_stack([np.ones(n), pred])
                obs = ~miss[k]
                if impute_vars[k] == "binary":
                    b, V = _logistic_fit(Z[obs], cur[k][obs], ridge)
                    bd = rng.multivariate_normal(b, (V + V.T) / 2)
                    lp = Z[miss[k]] @ bd + (mgmt_delta if k == delta_var else 0.0)
                    pr = 1 / (1 + np.exp(-np.clip(lp, -30, 30)))
                    cur[k][miss[k]] = (rng.random(miss[k].sum()) < pr).astype(float)
                else:
                    b, V, s2, dfree = _linear_fit(Z[obs], cur[k][obs], ridge)
                    s2d = s2 * dfree / rng.chisquare(dfree)
                    bd = rng.multivariate_normal(b, (V + V.T) / 2 * s2d)
                    cur[k][miss[k]] = Z[miss[k]] @ bd + rng.normal(0, math.sqrt(s2d), miss[k].sum())
        out.append(cur)
    return out


def rubin_pool(estimates, variances) -> dict:
    q = np.asarray(estimates, float)
    u = np.asarray(variances, float)
    m = len(q)
    qbar = q.mean()
    ubar = u.mean()
    b = q.var(ddof=1) if m > 1 else 0.0
    T = ubar + (1 + 1 / m) * b
    if b > 0:
        r = (1 + 1 / m) * b / ubar
        df = (m - 1) * (1 + 1 / r) ** 2
    else:
        df = math.inf
    from scipy.stats import t as tdist
    tq = tdist.ppf(0.975, df) if np.isfinite(df) else 1.959963984540054
    se = math.sqrt(T)
    return {"est": float(qbar), "se": se, "df": float(df), "ci95": [qbar - tq * se, qbar + tq * se]}


# ============================================================================================
# Resampling and inference
# ============================================================================================


def cluster_bootstrap_indices(clusters, rng: np.random.Generator, unit: str) -> np.ndarray:
    """Row indices of one bootstrap resample. unit='cluster' resamples whole clusters with replacement;
    unit='patient' resamples rows."""
    clusters = np.asarray(clusters)
    n = len(clusters)
    if unit == "patient":
        return rng.integers(0, n, n)
    if unit != "cluster":
        raise ValueError(unit)
    labels = np.unique(clusters)
    pick = rng.choice(labels, len(labels), replace=True)
    members = {c: np.where(clusters == c)[0] for c in labels}
    return np.concatenate([members[c] for c in pick])


def bootstrap_p_two_sided(draws, null=0.0) -> float:
    """Smallest alpha at which the two-sided percentile interval excludes `null`
    (test inversion): p = min(1, 2 * min(P*(D <= null), P*(D >= null))), with the (k+1)/(B+1) correction."""
    d = np.asarray(draws, float)
    d = d[np.isfinite(d)]
    B = len(d)
    if B == 0:
        return math.nan
    lo = (np.sum(d <= null) + 1) / (B + 1)
    hi = (np.sum(d >= null) + 1) / (B + 1)
    return float(min(1.0, 2 * min(lo, hi)))


def bootstrap_tost_p(draws, margin) -> float:
    """TOST p = max of the two one-sided percentile p-values against -margin and +margin."""
    d = np.asarray(draws, float)
    d = d[np.isfinite(d)]
    B = len(d)
    if B == 0:
        return math.nan
    p_low = (np.sum(d <= -margin) + 1) / (B + 1)     # H0: delta <= -margin
    p_high = (np.sum(d >= margin) + 1) / (B + 1)     # H0: delta >= +margin
    return float(max(p_low, p_high))


def holm(pvals) -> dict:
    """Holm step-down. Returns adjusted p-values, rank (1 = smallest p) and the per-rank CI level
    1 - alpha/(k - j + 1) used for the simultaneous interval of the rank-j hypothesis."""
    p = np.asarray(pvals, float)
    k = len(p)
    order = np.argsort(p, kind="mergesort")
    adj = np.empty(k)
    running = 0.0
    for j, i in enumerate(order):
        running = max(running, min(1.0, (k - j) * p[i]))
        adj[i] = running
    rank = np.empty(k, int)
    rank[order] = np.arange(1, k + 1)
    return {"adjusted": adj, "rank": rank, "ci_alpha": np.array([ALPHA_DEFAULT / (k - r + 1) for r in rank])}


ALPHA_DEFAULT = 0.05


def percentile_ci(draws, alpha) -> list:
    d = np.asarray(draws, float)
    d = d[np.isfinite(d)]
    if d.size == 0:
        return [math.nan, math.nan]
    return [float(np.quantile(d, alpha / 2)), float(np.quantile(d, 1 - alpha / 2))]


# ============================================================================================
# Decision rules
# ============================================================================================


def c1_decision(estimable: bool, holm_p: float, point: float, holm_tost_p: float,
                margin: float, alpha: float = 0.05) -> str:
    """Plan s7, exhaustive and in order."""
    if not estimable:
        return "not_estimable"
    sig = np.isfinite(holm_p) and holm_p < alpha
    if sig and abs(point) > margin:
        return "material"
    if sig:
        return "detectable_but_small"
    if np.isfinite(holm_tost_p) and holm_tost_p < alpha:
        return "equivalent"
    return "imprecise"


def c2_label(ci_hr, published_hr: float = 1.57) -> str:
    """Plan s8 / loop-3 table: L = lower > 1.0; U = upper < published."""
    lo, hi = ci_hr
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "not_estimable"
    L = lo > 1.0
    U = hi < published_hr
    if L and not U:
        return "harmful_consistent"
    if L and U:
        return "harmful_smaller"
    if U and not L:
        return "excludes_published_protective" if hi < 1.0 else "excludes_published"
    return "inconclusive"


def tipping_point(deltas, labels) -> dict:
    """Smallest |delta| on each side at which the C2 label differs from the delta = 0 label."""
    deltas = list(deltas)
    if 0.0 not in deltas:
        raise ValueError("delta grid must contain 0")
    base = labels[deltas.index(0.0)]
    neg = [d for d, l in zip(deltas, labels) if d < 0 and l != base]
    pos = [d for d, l in zip(deltas, labels) if d > 0 and l != base]
    return {"label_at_0": base, "tipping_delta_negative": max(neg) if neg else None,
            "tipping_delta_positive": min(pos) if pos else None}
