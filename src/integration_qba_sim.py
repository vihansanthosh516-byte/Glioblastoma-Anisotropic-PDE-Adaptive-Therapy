"""Data-generating model of the loop-4 integration plan (section 6.1) and the ADEMP design (6.5).

Every default below that is not quoted from the plan is a SYNTHETIC placeholder and is named
as such in `SYNTHETIC_DEFAULTS`. Real runs replace the covariate structure with Track C's
covariate-only export (see integration_qba_io.scenario_from_track_c).

Model (time unit: weeks after the end of radiotherapy):
* True CDKN2A deletion X ~ Bernoulli(prevalence).
* Covariates Z = (age_sd, MGMT methylated, KPS_sd). MGMT | X logistic with log odds ratio
  `mgmt_logor_x`; age and KPS normal with mean shifts by X. `correlation_scale` multiplies
  every X-covariate association (plan: TCGA value, half, zero).
* PFS = first of progression or death, exponential with hazard
  lambda0 * exp(beta X + gamma' Z). Death is a share `death_share` of PFS events, independent
  of X (cause-specific hazards proportional), so the TTP sensitivity endpoint has the same HR.
* A false early progression (PsP) call happens with probability
  p_fp * fp_diff_x**X * fp_rr_mgmt**MGMT at an onset time from a 3-bin piecewise-uniform
  distribution (plan section 5.3). The observed PFS event is the earlier of the two.
* Fixed-event (type II) censoring at the `events`-th observed event, so every replicate has
  exactly the planned number of observed events.
* Observed label X* by Se/Sp. Differential exposure error multiplies (1 - Se) and (1 - Sp) by
  `exp_err_diff` in subjects whose true PFS event falls before `diff_horizon_weeks`
  (fixed-horizon definition, plan section 6.1).
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field, replace

import numpy as np

from integration_qba_core import IntegrationValueError

PLAN_ONSET_SCENARIOS: dict[str, tuple[float, float, float]] = {
    "early_heavy": (0.70, 0.20, 0.10),
    "base": (0.50, 0.30, 0.20),
    "late": (0.20, 0.30, 0.50),
}
# Plan section 5.3 bins are <= 12 w, 12-26 w, > 26 w. The last bin needs an upper edge for a
# piecewise-uniform onset; 52 w is an implementation choice, not a plan value.
ONSET_EDGES_WEEKS: tuple[float, float, float, float] = (0.0, 12.0, 26.0, 52.0)

SYNTHETIC_DEFAULTS = (
    "mgmt_prev_x0", "mgmt_logor_x", "age_shift_x", "kps_shift_x",
    "beta_age", "beta_mgmt", "beta_kps", "baseline_median_weeks", "death_share",
    "diff_horizon_weeks",
)


@dataclass(frozen=True)
class Scenario:
    name: str = "base"
    n: int = 150
    events: int = 110
    prevalence: float = 0.57
    hr: float = 1.5
    se: float = 0.95
    sp: float = 0.95
    exp_err_diff: float = 1.0
    diff_horizon_weeks: float = 52.0
    p_fp: float = 0.11
    fp_diff_x: float = 1.0
    fp_rr_mgmt: float = 1.0
    onset_shares: tuple[float, float, float] = PLAN_ONSET_SCENARIOS["base"]
    death_share: float = 0.15
    correlation_scale: float = 1.0
    mgmt_prev_x0: float = 0.45
    mgmt_logor_x: float = -0.4
    age_shift_x: float = 0.3
    kps_shift_x: float = -0.1
    beta_age: float = 0.25
    beta_mgmt: float = -0.5
    beta_kps: float = -0.3
    baseline_median_weeks: float = 30.0
    endpoint: str = "pfs"            # "pfs" (headline) or "ttp" (death censored; sensitivity)
    adjusted: bool = True            # analysis model includes (age, MGMT, KPS)
    analysis_onset_shares: tuple[float, float, float] | None = None  # None: correctly specified
    tags: tuple[str, ...] = field(default_factory=tuple)

    def validate(self) -> "Scenario":
        if self.n < 2 or self.events < 1 or self.events > self.n:
            raise IntegrationValueError(
                f"{self.name}: need 1 <= events <= n (events={self.events}, n={self.n})"
            )
        for nm in ("prevalence", "se", "sp", "p_fp", "death_share", "mgmt_prev_x0"):
            v = getattr(self, nm)
            if not 0.0 <= v <= 1.0:
                raise IntegrationValueError(f"{self.name}: {nm}={v} outside [0, 1]")
        if self.se + self.sp <= 1.0:
            raise IntegrationValueError(f"{self.name}: Se + Sp <= 1")
        if self.hr <= 0:
            raise IntegrationValueError(f"{self.name}: hr must be positive")
        for shares in (self.onset_shares, self.analysis_onset_shares):
            if shares is not None and (len(shares) != 3 or not math.isclose(sum(shares), 1.0)):
                raise IntegrationValueError(f"{self.name}: onset shares must be 3 values summing to 1")
        if self.endpoint not in ("pfs", "ttp"):
            raise IntegrationValueError(f"{self.name}: endpoint must be 'pfs' or 'ttp'")
        if self.exp_err_diff < 0 or self.fp_diff_x < 0 or self.fp_rr_mgmt < 0:
            raise IntegrationValueError(f"{self.name}: multipliers must be >= 0")
        return self

    @property
    def beta(self) -> float:
        return math.log(self.hr)

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class SimData:
    time: np.ndarray
    event: np.ndarray          # observed event for the analysis endpoint
    x_true: np.ndarray
    x_obs: np.ndarray
    z: np.ndarray              # columns: age_sd, mgmt, kps_sd
    mgmt: np.ndarray
    false_event: np.ndarray    # observed event was a PsP call
    death: np.ndarray          # observed event was a death


def onset_draw(rng: np.random.Generator, size: int, shares, edges=ONSET_EDGES_WEEKS) -> np.ndarray:
    bins = rng.choice(3, size=size, p=np.asarray(shares, dtype=float))
    lo = np.asarray(edges[:-1])[bins]
    hi = np.asarray(edges[1:])[bins]
    return lo + (hi - lo) * rng.random(size)


def simulate(s: Scenario, rng: np.random.Generator) -> SimData:
    s.validate()
    n = s.n
    x = (rng.random(n) < s.prevalence).astype(float)

    c = s.correlation_scale
    logit_m0 = math.log(s.mgmt_prev_x0 / (1.0 - s.mgmt_prev_x0))
    p_m = 1.0 / (1.0 + np.exp(-(logit_m0 + c * s.mgmt_logor_x * x)))
    mgmt = (rng.random(n) < p_m).astype(float)
    age = rng.standard_normal(n) + c * s.age_shift_x * x
    kps = rng.standard_normal(n) + c * s.kps_shift_x * x
    z = np.column_stack([age, mgmt, kps])

    lam0 = math.log(2.0) / s.baseline_median_weeks
    eta = s.beta * x + s.beta_age * age + s.beta_mgmt * mgmt + s.beta_kps * kps
    t_pfs = rng.exponential(1.0, n) / (lam0 * np.exp(eta))
    is_death = rng.random(n) < s.death_share

    p_i = np.clip(s.p_fp * s.fp_diff_x**x * s.fp_rr_mgmt**mgmt, 0.0, 0.95)
    has_psp = rng.random(n) < p_i
    u = np.where(has_psp, onset_draw(rng, n, s.onset_shares), np.inf)

    obs_time = np.minimum(t_pfs, u)
    false_ev = u < t_pfs
    tau = np.sort(obs_time)[s.events - 1]
    time = np.minimum(obs_time, tau)
    observed = obs_time <= tau
    death_obs = observed & ~false_ev & is_death
    if s.endpoint == "pfs":
        event = observed
    else:
        event = observed & ~death_obs

    err1 = np.full(n, 1.0 - s.se)
    err0 = np.full(n, 1.0 - s.sp)
    early = t_pfs <= s.diff_horizon_weeks
    err1 = np.where(early, np.clip(err1 * s.exp_err_diff, 0.0, 1.0), err1)
    err0 = np.where(early, np.clip(err0 * s.exp_err_diff, 0.0, 1.0), err0)
    flip = rng.random(n) < np.where(x == 1, err1, err0)
    x_obs = np.where(flip, 1.0 - x, x)

    return SimData(time=time, event=event, x_true=x, x_obs=x_obs, z=z, mgmt=mgmt,
                   false_event=observed & false_ev, death=death_obs)


# --------------------------------------------------------------------------- ADEMP design

BASE = Scenario()


def core_mechanisms(base: Scenario = BASE) -> list[Scenario]:
    """The 25 one-at-a-time core mechanisms (loop 3 section 6.4, carried into loop 4 section 6.5).

    Plan defect handled here, not silently: the plan varies events to 250 at the base n = 150,
    which is impossible (events cannot exceed n). The events-250 mechanism therefore uses
    n = 370 (the plan's other n level) and is tagged 'deviation:events250_uses_n370'.
    """
    m: list[Scenario] = [replace(base, name="base")]
    m.append(replace(base, name="n370", n=370))
    m.append(replace(base, name="events80", events=80))
    m.append(replace(base, name="events250", events=250, n=370,
                     tags=("deviation:events250_uses_n370",)))
    m += [replace(base, name=f"prev{p:.2f}", prevalence=p) for p in (0.40, 0.65)]
    m.append(replace(base, name="sesp_0.97_0.75", se=0.97, sp=0.75))
    m.append(replace(base, name="sesp_0.81_0.68", se=0.81, sp=0.68))
    m += [replace(base, name=f"pfp{p:.2f}", p_fp=p) for p in (0.0, 0.30)]
    m.append(replace(base, name="fpdiff+50", fp_diff_x=1.5, tags=("misspecified:differential",)))
    m.append(replace(base, name="fpdiff-50", fp_diff_x=0.5, tags=("misspecified:differential",)))
    m.append(replace(base, name="experrdiff+50", exp_err_diff=1.5, tags=("misspecified:differential",)))
    m.append(replace(base, name="experrdiff-50", exp_err_diff=0.5, tags=("misspecified:differential",)))
    m.append(replace(base, name="death_off", death_share=0.0))
    m += [replace(base, name=f"hr{h:.1f}", hr=h) for h in (1.0, 2.0)]
    m.append(replace(base, name="corr0", correlation_scale=0.0))
    m.append(replace(base, name="corr_half", correlation_scale=0.5))
    m.append(replace(base, name="onset_misspecified", onset_shares=PLAN_ONSET_SCENARIOS["early_heavy"],
                     analysis_onset_shares=PLAN_ONSET_SCENARIOS["base"],
                     tags=("misspecified:onset",)))
    unadj = replace(base, adjusted=False, tags=("unadjusted",))
    m.append(replace(unadj, name="unadj_base"))
    m.append(replace(unadj, name="unadj_fpdiff+50", fp_diff_x=1.5, tags=("unadjusted", "misspecified:differential")))
    m.append(replace(unadj, name="unadj_fpdiff-50", fp_diff_x=0.5, tags=("unadjusted", "misspecified:differential")))
    m.append(replace(unadj, name="unadj_experrdiff+50", exp_err_diff=1.5, tags=("unadjusted", "misspecified:differential")))
    m.append(replace(unadj, name="unadj_experrdiff-50", exp_err_diff=0.5, tags=("unadjusted", "misspecified:differential")))
    assert len(m) == 25, len(m)
    return [s.validate() for s in m]


def pairwise_mechanisms(base: Scenario = BASE) -> list[Scenario]:
    """16 interaction corners: Se/Sp (2 levels) x p_FP (2) x differential setting (4)."""
    out = []
    for se, sp in ((0.97, 0.75), (0.81, 0.68)):
        for pfp in (0.0, 0.30):
            for nm, kw in (("fpdiff+50", {"fp_diff_x": 1.5}), ("fpdiff-50", {"fp_diff_x": 0.5}),
                           ("experrdiff+50", {"exp_err_diff": 1.5}), ("experrdiff-50", {"exp_err_diff": 0.5})):
                out.append(replace(base, name=f"pair_sesp{se}_{sp}_pfp{pfp}_{nm}", se=se, sp=sp,
                                   p_fp=pfp, tags=("pairwise", "misspecified:differential"), **kw))
    assert len(out) == 16
    return [s.validate() for s in out]


def q3_corner_mechanisms(min_events: int, max_events: int, base: Scenario = BASE) -> list[Scenario]:
    """8 Q3 grid corners: min/max events x worst/best accuracy x prevalence 0.40/0.65.

    n is set to ceil(events / 0.75) so fixed-event censoring is reachable.
    """
    out = []
    for ev in (min_events, max_events):
        for acc in (0.80, 0.99):
            for prev in (0.40, 0.65):
                out.append(replace(base, name=f"q3corner_e{ev}_acc{acc}_prev{prev}", events=int(ev),
                                   n=int(math.ceil(ev / 0.75)), se=acc, sp=acc, prevalence=prev,
                                   tags=("q3corner",)))
    return [s.validate() for s in out]


def correctly_specified(s: Scenario) -> bool:
    """True when the correction targets the generating conditional log HR with a correct model.

    False under differential error or onset misspecification (the correction assumes
    non-differential error and the analysis onset), and for unadjusted analyses, whose
    estimand is the marginal (non-collapsible) HR rather than the generating conditional HR.
    """
    return s.adjusted and not any(t.startswith("misspecified") for t in s.tags)
