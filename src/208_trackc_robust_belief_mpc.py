"""Finite-horizon belief MPC for Track C (simulation only).

This policy uses noisy log-burden readings and its own particle filter. It never reads
the simulated patient's true parameter arrays. At each observed scan it compares every
binary treatment pattern over the next scan interval. It repeats each pattern over a
two-interval prediction window, then applies only the first interval and replans at the
next scan.

The planning utility is the lower of the baseline-referenced and RANO-like restricted
times, minus a fixed course penalty. The forecast is deliberately local: it has no
terminal value after 168 days, uses a broad independent prior for m, omits switching and
reversion, and estimates past RANO nadir from the filter's burden mean. These are
approximations for a bounded comparator, not a clinical controller or a novelty claim.
The outer evaluation must still score both endpoints at 365 and 730 days, actual courses,
and paired lower-tail outcomes.
"""
from __future__ import annotations

from itertools import product

import numpy as np

import trackc_sim as tc
from trackc_integrated_signal_model import (
    F0_REFERENCE_BOUNDS,
    SignalModelParameters,
    SignalObservations,
    integrated_signal_log_likelihood,
)


# The anchored development family contains both weak and strong kill values. The default
# ParticleFilter prior (m=6..20) excludes most weak-kill patients, so this policy uses a
# broad support interval. It does not encode the calibrated world's mixture structure.
BELIEF_RANGES = dict(tc.RANGES, m=(0.1, 20.0, "log"))
INTEGRATED_BELIEF_RANGES = dict(
    BELIEF_RANGES, f0=(F0_REFERENCE_BOUNDS[0], F0_REFERENCE_BOUNDS[1], "log")
)


def robust_endpoint_utility(
    ttp_baseline,
    ttp_rano,
    courses_baseline,
    courses_rano=None,
    *,
    tau=730.0,
    course_penalty=5.0,
):
    """Per-draw utility under the worse of two endpoint definitions.

    Each endpoint gets its own course count because progression stops treatment in the
    simulator. The utility is min(RMST_baseline - cost, RMST_RANO - cost). Inputs may be
    scalars or broadcastable arrays. ``tau`` is the restricted-time horizon in days;
    ``course_penalty`` is an assumed number of restricted days per course.
    """
    tau = float(tau)
    course_penalty = float(course_penalty)
    if not np.isfinite(tau) or tau <= 0:
        raise ValueError("tau must be finite and positive")
    if not np.isfinite(course_penalty) or course_penalty < 0:
        raise ValueError("course_penalty must be finite and non-negative")
    if courses_rano is None:
        courses_rano = courses_baseline
    tb, tr, cb, cr = np.broadcast_arrays(
        np.asarray(ttp_baseline, dtype=float),
        np.asarray(ttp_rano, dtype=float),
        np.asarray(courses_baseline, dtype=float),
        np.asarray(courses_rano, dtype=float),
    )
    if not all(np.isfinite(a).all() for a in (tb, tr, cb, cr)):
        raise ValueError("times and course counts must be finite")
    if np.any(tb < 0) or np.any(tr < 0) or np.any(cb < 0) or np.any(cr < 0):
        raise ValueError("times and course counts must be non-negative")
    u_baseline = np.minimum(tb, tau) - course_penalty * cb
    u_rano = np.minimum(tr, tau) - course_penalty * cr
    return np.minimum(u_baseline, u_rano)


class RobustBeliefMPC:
    """Bounded scan-driven MPC using the existing Track C policy interface.

    Parameters:
        scan_every: visible scan interval in 28-day cycles (3 gives 84-day scans).
        budget: maximum courses. Must match ``simulate(..., budget=...)`` when overridden.
        course_penalty: assumed restricted days assigned to one course.
        n_particles: filter particles per patient.
        prediction_particles: posterior draws used by the planner per patient.
        forecast_cycles: local forecast length. Must be a multiple of ``scan_every``;
            the selected scan-interval pattern repeats throughout this window.
        stop_endpoint: treatment stops at ``baseline``, ``rano``, the first of either, or
            the observed two-positive-scan rule. The observed rule uses noisy scan values
            to stop treatment; latent endpoint forecasts remain part of planning utility.
        assumed_future_scan_miss_probability: fixed iid probability that a scheduled scan
            in an MPC forecast is unavailable. It affects forecasts only, uses common
            missingness draws across candidate patterns, and is allowed only for the
            observed two-scan stopping rule. Zero preserves the complete-follow-up forecast.
        ranges: optional parameter prior passed to ``ParticleFilter``.

    Benchmarking: ``evaluate_robust_belief_mpc`` applies the policy's scan interval and
    course budget to ``simulate``. A harness can replay the same pre-generated ``y``
    scan stream to this policy and every comparator; the policy reads only ``sigma``
    from ``scen`` and the supplied readings. When a scheduled scan has no usable
    reading, this policy holds treatment for that patient until its next usable scan.
    """

    uses_filter = True

    def __init__(
        self,
        scan_every=3,
        budget=tc.BUDGET,
        course_penalty=5.0,
        n_particles=500,
        prediction_particles=16,
        forecast_cycles=6,
        stop_endpoint="either",
        assumed_future_scan_miss_probability=0.0,
        ranges=None,
    ):
        self.scan_every = _as_int(scan_every, "scan_every")
        self.budget = _as_int(budget, "budget")
        self.course_penalty = float(course_penalty)
        self.n_particles = _as_int(n_particles, "n_particles")
        self.prediction_particles = _as_int(prediction_particles, "prediction_particles")
        self.forecast_cycles = _as_int(forecast_cycles, "forecast_cycles")
        if stop_endpoint not in ("baseline", "rano", "either", "observed_two_scan"):
            raise ValueError("stop_endpoint must be baseline, rano, either, or observed_two_scan")
        self.stop_endpoint = stop_endpoint
        if isinstance(assumed_future_scan_miss_probability, (bool, np.bool_)):
            raise ValueError("assumed_future_scan_miss_probability must be finite and between 0 and 1")
        try:
            assumed_future_scan_miss_probability = float(assumed_future_scan_miss_probability)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(
                "assumed_future_scan_miss_probability must be finite and between 0 and 1"
            ) from exc
        if not np.isfinite(assumed_future_scan_miss_probability) or not (
            0.0 <= assumed_future_scan_miss_probability <= 1.0
        ):
            raise ValueError("assumed_future_scan_miss_probability must be finite and between 0 and 1")
        if assumed_future_scan_miss_probability > 0.0 and stop_endpoint != "observed_two_scan":
            raise ValueError(
                "assumed_future_scan_miss_probability requires observed_two_scan stopping rule"
            )
        self.assumed_future_scan_miss_probability = assumed_future_scan_miss_probability
        if not 1 <= self.scan_every <= 4:
            raise ValueError("scan_every must be between 1 and 4 cycles")
        if not 1 <= self.budget <= tc.BUDGET:
            raise ValueError(f"budget must be between 1 and {tc.BUDGET}")
        if self.course_penalty < 0 or not np.isfinite(self.course_penalty):
            raise ValueError("course_penalty must be finite and non-negative")
        if self.n_particles < 2:
            raise ValueError("n_particles must be at least 2")
        if not 1 <= self.prediction_particles <= self.n_particles:
            raise ValueError("prediction_particles must be in [1, n_particles]")
        if not self.scan_every <= self.forecast_cycles <= 12:
            raise ValueError("forecast_cycles must be between scan_every and 12")
        if self.forecast_cycles % self.scan_every:
            raise ValueError("forecast_cycles must be a multiple of scan_every")
        self.ranges = BELIEF_RANGES if ranges is None else ranges
        self.patterns = np.asarray(
            sorted(product((False, True), repeat=self.scan_every), key=lambda p: (sum(p), p)),
            dtype=bool,
        )

    def reset(self, scen, rng):
        """Start a filter from scan precision only; ignore true parameter arrays in scen."""
        if "sigma" not in scen:
            raise ValueError("scen must provide sigma for the scan likelihood")
        self.rng = rng
        self.pf = tc.ParticleFilter(
            scen["sigma"], self.n_particles, rng, ranges=self.ranges
        )
        self.n = self.pf.N
        self.used = np.zeros(self.n, dtype=int)
        self.plan = np.zeros((self.n, tc.N_CYCLES), dtype=bool)
        # The RANO nadir starts at the first observed burden, not the unconditioned prior.
        # It remains NaN until a patient has a usable observation.
        self.nadir_est = np.full(self.n, np.nan, dtype=float)
        self.observed_baseline_log = np.full(self.n, np.nan, dtype=float)
        self.observed_nadir_log = np.full(self.n, np.nan, dtype=float)
        self.observed_positive_scan_count = np.zeros(self.n, dtype=int)
        self.observed_stopped = np.zeros(self.n, dtype=bool)
        self._planning_observation_noise = None
        self._planning_scan_available = None

    def _update_visible(self, j, y):
        """Update only rows with an actual reading; missing rows get no likelihood or resample."""
        y = np.asarray(y, dtype=float)
        seen = np.flatnonzero(~np.isnan(y))
        if seen.size == 0:
            return seen
        B = np.maximum(self.pf.S + self.pf.R, 1e-300)
        self.pf.logw[seen] += -0.5 * (
            (y[seen, None] - np.log(B[seen])) / self.pf.sigma[seen]
        ) ** 2
        w = self.pf.w
        ess = 1.0 / (w ** 2).sum(1)
        resample = seen[ess[seen] < self.pf.P / 2]
        if resample.size:
            self.pf._resample_move(resample, j, w[resample])
        return seen

    def _update_observed_stop(self, y):
        if self.stop_endpoint != "observed_two_scan":
            return
        (
            self.observed_baseline_log,
            self.observed_nadir_log,
            self.observed_positive_scan_count,
            self.observed_stopped,
            _newly_stopped,
        ) = tc.update_observed_two_scan_state(
            y,
            np.ones(self.n, dtype=bool),
            self.observed_baseline_log,
            self.observed_nadir_log,
            self.observed_positive_scan_count,
            self.observed_stopped,
        )

    def _sample_posterior(self, rows):
        """Draw a small weighted posterior sample for bounded planning."""
        weights = self.pf.w[rows]
        pick = np.empty((rows.size, self.prediction_particles), dtype=int)
        for k in range(rows.size):
            pick[k] = self.rng.choice(
                self.pf.P,
                size=self.prediction_particles,
                replace=True,
                p=weights[k],
            )
        row_grid = rows[:, None]
        state = {
            "S": self.pf.S[row_grid, pick].copy(),
            "R": self.pf.R[row_grid, pick].copy(),
            "theta": {
                name: value[row_grid, pick].copy()
                for name, value in self.pf.theta.items()
            },
        }
        return state

    def _forecast_pattern(self, state, rows, j, pattern, nadir_start, t_base_now, t_rano_now,
                          *, on_mask=None, return_draws=False):
        """Predict both endpoint times on one shared treatment path.

        Batched use (script 225 speed-up): ``nadir_start`` may be 2-D (rows, draws),
        ``on_mask`` (scan_every, rows, draws) replaces ``pattern`` per draw, and
        ``return_draws`` returns per-draw utility instead of the row mean."""
        theta = state["theta"]
        S, R = state["S"].copy(), state["R"].copy()
        burden = S + R
        B0 = theta["B0"]
        ttp_base = t_base_now.copy()
        ttp_rano = t_rano_now.copy()
        courses = np.zeros_like(ttp_base, dtype=float)
        nadir_start = np.asarray(nadir_start, dtype=float)
        nadir = np.minimum(nadir_start if nadir_start.ndim == 2 else nadir_start[:, None], B0)
        observed_stopped = None
        observed_baseline = None
        observed_nadir = None
        observed_positive_count = None
        observation_noise = None
        if self.stop_endpoint == "observed_two_scan":
            observed_baseline = np.broadcast_to(self.observed_baseline_log[rows, None], burden.shape).copy()
            observed_nadir = np.broadcast_to(
                self.observed_nadir_log[rows, None], burden.shape
            ).copy()
            observed_positive_count = np.broadcast_to(
                self.observed_positive_scan_count[rows, None], burden.shape
            ).copy()
            observed_stopped = np.broadcast_to(
                self.observed_stopped[rows, None], burden.shape
            ).copy()
            if self._planning_observation_noise is not None:
                observation_noise = self._planning_observation_noise[rows]
            else:
                observation_noise = np.zeros(
                    (rows.size, burden.shape[1], self.forecast_cycles + 1), dtype=float
                )

        for h in range(self.forecast_cycles):
            cycle = j + h
            on = on_mask[h % self.scan_every] if on_mask is not None else bool(pattern[h % self.scan_every])
            if self.stop_endpoint == "observed_two_scan":
                still_treat = ~observed_stopped
            elif self.stop_endpoint == "baseline":
                still_treat = np.isnan(ttp_base)
            elif self.stop_endpoint == "rano":
                still_treat = np.isnan(ttp_rano)
            else:
                still_treat = np.isnan(ttp_base) & np.isnan(ttp_rano)
            treat = (self.used[rows, None] + courses < self.budget) & still_treat & on
            courses += treat
            S, R = tc.run_cycle(
                S,
                R,
                theta,
                treat,
                h * tc.CYCLE_DAYS,
                prog_level=tc.PROG_FACTOR * B0,
                ttp=ttp_base,
            )
            if (cycle + 1) % self.scan_every == 0:
                B_rano = S + R
                threshold = tc.RANO_FACTOR * np.maximum(nadir, tc.RANO_FLOOR * B0)
                hit = np.isnan(ttp_rano) & (B_rano >= threshold)
                ttp_rano[hit] = (h + 1) * tc.CYCLE_DAYS
                nadir = np.minimum(nadir, B_rano)
                if self.stop_endpoint == "observed_two_scan":
                    predicted_reading = np.log(np.maximum(S + R, 1e-300)) + observation_noise[:, :, h + 1]
                    if self._planning_scan_available is not None:
                        predicted_reading = np.where(
                            self._planning_scan_available[rows, :, h + 1],
                            predicted_reading,
                            np.nan,
                        )
                    (
                        observed_baseline,
                        observed_nadir,
                        observed_positive_count,
                        observed_stopped,
                        _newly_stopped,
                    ) = tc.update_observed_two_scan_state(
                        predicted_reading,
                        True,
                        observed_baseline,
                        observed_nadir,
                        observed_positive_count,
                        observed_stopped,
                    )

        forecast_days = self.forecast_cycles * tc.CYCLE_DAYS
        ttp_base = np.where(np.isnan(ttp_base), forecast_days, ttp_base)
        ttp_rano = np.where(np.isnan(ttp_rano), forecast_days, ttp_rano)
        utility = robust_endpoint_utility(
            ttp_base,
            ttp_rano,
            courses,
            courses,
            tau=forecast_days,
            course_penalty=self.course_penalty,
        )
        if return_draws:
            return utility
        return utility.mean(axis=1)

    def _replan(self, rows, j, nadir_prev):
        if rows.size == 0:
            return
        state = self._sample_posterior(rows)
        B0 = state["theta"]["B0"]
        burden = state["S"] + state["R"]
        t_base_now = np.where(burden >= tc.PROG_FACTOR * B0, 0.0, np.nan)
        if j > 0 and j % self.scan_every == 0:
            threshold = tc.RANO_FACTOR * np.maximum(nadir_prev[:, None], tc.RANO_FLOOR * B0)
            has_prior_nadir = np.isfinite(nadir_prev[:, None])
            t_rano_now = np.where(has_prior_nadir & (burden >= threshold), 0.0, np.nan)
        else:
            t_rano_now = np.full(burden.shape, np.nan)

        self._planning_observation_noise = None
        self._planning_scan_available = None
        if self.stop_endpoint == "observed_two_scan":
            noise = self.rng.standard_normal(
                (rows.size, self.prediction_particles, self.forecast_cycles + 1)
            )
            noise *= self.pf.sigma[rows, 0][:, None, None]
            self._planning_observation_noise = np.zeros(
                (self.n, self.prediction_particles, self.forecast_cycles + 1), dtype=float
            )
            self._planning_observation_noise[rows] = noise
            self._planning_scan_available = np.ones(
                (self.n, self.prediction_particles, self.forecast_cycles + 1), dtype=bool
            )
            missing_probability = self.assumed_future_scan_miss_probability
            if missing_probability >= 1.0:
                self._planning_scan_available[rows] = False
            elif missing_probability > 0.0:
                available = self.rng.random(
                    (rows.size, self.prediction_particles, self.forecast_cycles + 1)
                ) >= missing_probability
                self._planning_scan_available[rows] = available

        # Current scan updates the observable nadir estimate. Use that updated value for
        # future predictions; nadir_prev is only for the current scan's RANO call.
        nadir_start = self.nadir_est[rows].copy()
        scores = np.empty((self.patterns.shape[0], rows.size), dtype=float)
        for k, pattern in enumerate(self.patterns):
            scores[k] = self._forecast_pattern(
                state, rows, j, pattern, nadir_start, t_base_now, t_rano_now
            )
        best = np.argmax(scores, axis=0)
        for offset in range(self.scan_every):
            cycle = j + offset
            if cycle >= tc.N_CYCLES:
                break
            self.plan[rows, cycle] = self.patterns[best, offset] & (self.used[rows] < self.budget)

    def act(self, j, y):
        """Replan only at observed scans; repeat the stored block on unobserved cycles."""
        y = np.asarray(y, dtype=float)
        if y.shape != (self.n,):
            raise ValueError(f"expected {self.n} readings, got shape {y.shape}")
        if not 0 <= j < tc.N_CYCLES:
            raise ValueError(f"cycle index must be in [0, {tc.N_CYCLES - 1}]")
        if j % self.scan_every == 0:
            self._update_observed_stop(y)
            visible = self._update_visible(j, y)
            if visible.size:
                nadir_prev = self.nadir_est[visible].copy()
                burden_mean = self.pf.burden_mean()
                has_prior_nadir = np.isfinite(nadir_prev)
                self.nadir_est[visible] = np.where(
                    has_prior_nadir,
                    np.minimum(nadir_prev, burden_mean[visible]),
                    burden_mean[visible],
                )
                active_mask = ~self.observed_stopped[visible]
                active = visible[active_mask]
                if active.size:
                    self._replan(active, j, nadir_prev[active_mask])
        action = self.plan[:, j].copy() & (self.used < self.budget)
        if self.stop_endpoint == "observed_two_scan":
            action &= ~self.observed_stopped
        return action

    def advance(self, j, treat):
        """Record applied courses and propagate the filter under known past actions."""
        treat = np.asarray(treat, dtype=bool)
        if treat.shape != (self.n,):
            raise ValueError(f"expected {self.n} treatment actions, got shape {treat.shape}")
        applied = treat & (self.used < self.budget)
        self.used += applied
        self.pf.propagate(j, applied)


class SignalConditionedBeliefMPC(RobustBeliefMPC):
    """Robust-belief MPC initialized with explicit molecular and/or MRI signal evidence.

    The policy receives only observed signals and a fixed assumed likelihood. It never
    receives the simulated patient's true f0. Use the same broad integrated prior for
    signal and no-signal comparisons.
    """

    def __init__(
        self,
        observations: SignalObservations | None,
        parameters: SignalModelParameters,
        *,
        channels=("molecular", "mri"),
        mri_template=None,
        **kwargs,
    ):
        self.signal_channels = frozenset(channels)
        if self.signal_channels - {"molecular", "mri"}:
            raise ValueError("channels may contain only 'molecular' and 'mri'")
        if self.signal_channels and not all(
            hasattr(observations, name) for name in ("molecular_report", "mri_score")
        ):
            raise TypeError("observations must provide molecular_report and mri_score")
        if not all(hasattr(parameters, name) for name in ("q", "a", "b", "d")):
            raise TypeError("parameters must provide q, a, b, and d")
        self.signal_parameters = SignalModelParameters(
            q=parameters.q, a=parameters.a, b=parameters.b, d=parameters.d
        )
        if observations is None:
            self.signal_observations = None
        else:
            self.signal_observations = SignalObservations(
                molecular_report=np.asarray(observations.molecular_report).copy(),
                mri_score=np.asarray(observations.mri_score, dtype=float).copy(),
            )
        self.mri_template = None if mri_template is None else np.asarray(mri_template, dtype=float).copy()
        ranges = kwargs.pop("ranges", None)
        super().__init__(
            ranges=INTEGRATED_BELIEF_RANGES if ranges is None else ranges,
            **kwargs,
        )

    def reset(self, scen, rng):
        """Initialize prior particles, then condition weights on supplied baseline signals."""
        n_patients = len(scen["sigma"])
        if self.signal_channels:
            if (
                self.signal_observations.molecular_report.shape != (n_patients,)
                or self.signal_observations.mri_score.shape != (n_patients,)
            ):
                raise ValueError("signal arrays must have one value per simulated patient")
        super().reset(scen, rng)
        if self.signal_channels:
            self.pf.logw += integrated_signal_log_likelihood(
                self.pf.theta["f0"],
                self.signal_observations,
                self.signal_parameters,
                channels=self.signal_channels,
                mri_template=self.mri_template,
            )


def _as_int(value, name):
    """Accept integral numeric settings without silently truncating fractions or booleans."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be an integer")
    try:
        numeric = float(value)
        result = int(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be an integer") from exc
    if not np.isfinite(numeric) or numeric != result:
        raise ValueError(f"{name} must be an integer")
    return result


def evaluate_robust_belief_mpc(
    evaluation_scenarios, policy, seed, *, stop_endpoint=None, endpoint=None
):
    """Evaluate both endpoints on one path using the policy's configured stop rule.

    ``endpoint`` remains as a compatibility alias for callers that want to set the
    treatment stop rule explicitly; returned outcomes always include both endpoint times.
    """
    if not isinstance(policy, RobustBeliefMPC):
        raise TypeError("policy must be a RobustBeliefMPC")
    if endpoint is not None:
        if stop_endpoint is not None:
            raise ValueError("pass stop_endpoint or endpoint, not both")
        stop_endpoint = endpoint
    if stop_endpoint is None:
        stop_endpoint = policy.stop_endpoint
    if stop_endpoint != policy.stop_endpoint:
        raise ValueError("evaluation stop_endpoint must match the planner's configured rule")
    eval_scenarios = dict(evaluation_scenarios)
    eval_scenarios["scan_every"] = policy.scan_every
    return tc.simulate_two_endpoints(
        eval_scenarios,
        policy,
        seed,
        stop_endpoint=stop_endpoint,
        budget=policy.budget,
    )


__all__ = [
    "BELIEF_RANGES",
    "INTEGRATED_BELIEF_RANGES",
    "RobustBeliefMPC",
    "SignalConditionedBeliefMPC",
    "evaluate_robust_belief_mpc",
    "robust_endpoint_utility",
]
