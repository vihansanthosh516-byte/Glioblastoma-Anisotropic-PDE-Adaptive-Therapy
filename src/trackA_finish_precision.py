"""Track A calibration precision planning with generated logistic data only."""

import json
from math import floor, log, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit, logit
from scipy.stats import chi2, norm


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output" / "trackA_finish_precision"
BAND = (0.8, 1.2)
GROSS = (0.5, 2.0)
SIZES = (18, 84, 102, 200, 400, 900)
LOGIT_SDS = (0.5, 1.0, 2.0, 4.0)
SIMULATION_SD = 2.0
TRUE_SLOPES = (1.0, 0.5)
LEVELS = (0.90, 0.95)
CUTOFFS = {level: chi2.ppf(level, df=1) for level in LEVELS}
SEED = 20261213
REPETITIONS = 1500
CONTEXT_SOURCE = "https://pubmed.ncbi.nlm.nih.gov/34031906/"


def logistic_weight(value):
    return expit(value) * expit(-value)


def ray_bound_per_observation(t, curvature_max):
    delta = t - 1.0
    return 2 * curvature_max * (delta - np.log1p(delta))


def ideal_bound():
    max_logit = brentq(lambda z: z * tanh(z / 2) - 2, 1, 10)
    curvature_max = max_logit**2 * logistic_weight(max_logit)
    lower, upper = BAND
    best_fit = (upper - lower) / log(upper / lower)
    endpoint_limits = [
        ray_bound_per_observation(endpoint / best_fit, curvature_max)
        for endpoint in BAND
    ]
    assert np.isclose(*endpoint_limits, rtol=1e-12, atol=0)
    per_observation = min(endpoint_limits)

    grid = np.linspace(lower, upper, 10_001)
    grid_max = np.minimum(
        ray_bound_per_observation(lower / grid, curvature_max),
        ray_bound_per_observation(upper / grid, curvature_max),
    ).max()
    assert 0.999 < grid_max / per_observation <= 1.0

    limits = []
    for level, cutoff in CUTOFFS.items():
        real_threshold = cutoff / per_observation
        limits.append({
            "level": level,
            "chi_square_cutoff": cutoff,
            "strict_n_threshold": real_threshold,
            "minimum_integer_n_necessary": floor(real_threshold) + 1,
        })
    return {
        "maximizing_absolute_logit": max_logit,
        "curvature_max": curvature_max,
        "best_fitted_slope_for_lr_bound": best_fit,
        "best_minimum_endpoint_lr_per_observation": per_observation,
        "grid_best_minimum_endpoint_lr_per_observation": grid_max,
        "containment_limits": limits,
    }


def gaussian_information(slope, logit_sd):
    # At zero intercept and symmetric X, E[w X]=0 and slope information
    # after estimating the intercept equals E[w X**2].
    def integrand(z):
        x = logit_sd * z
        return 2 * x**2 * logistic_weight(slope * x) * norm.pdf(z)

    return quad(integrand, 0, np.inf, epsabs=1e-12)[0]


def normal_probability(lower, upper, slope, standard_error):
    if lower >= upper:
        return 0.0
    lower_z = (lower - slope) / standard_error
    upper_z = (upper - slope) / standard_error
    if lower_z > 0:
        return float(norm.sf(lower_z) - norm.sf(upper_z))
    return float(norm.cdf(upper_z) - norm.cdf(lower_z))


def wald_probabilities(n, slope, information):
    standard_error = 1 / sqrt(n * information)
    half_90 = sqrt(CUTOFFS[0.90]) * standard_error
    half_95 = sqrt(CUTOFFS[0.95]) * standard_error
    lower, upper = BAND
    return {
        "expected_wald_95_half_width": half_95,
        "point_in_band_with_95_reporting": normal_probability(
            lower, upper, slope, standard_error
        ),
        "point_plus_95_excludes_gross": normal_probability(
            max(lower, GROSS[0] + half_95), min(upper, GROSS[1] - half_95),
            slope, standard_error,
        ),
        "strict_90_containment": normal_probability(
            lower + half_90, upper - half_90, slope, standard_error
        ),
    }


def gaussian_planning(curvature_max):
    results = []
    for slope in TRUE_SLOPES:
        for logit_sd in LOGIT_SDS:
            information = gaussian_information(slope, logit_sd)
            assert 0 < information < curvature_max / slope**2
            rows = [
                {"n": n, **wald_probabilities(n, slope, information)}
                for n in SIZES
            ]
            if slope == 1.0:
                half_band = (BAND[1] - BAND[0]) / 2
                central_80 = norm.ppf(0.90)
                targets = {
                    "point_in_band_with_95_reporting": floor(
                        central_80**2 / (half_band**2 * information)
                    ) + 1,
                    "strict_90_containment": floor(
                        (sqrt(CUTOFFS[0.90]) + central_80)**2
                        / (half_band**2 * information)
                    ) + 1,
                }
                # At the band midpoint, increasing n expands the acceptance
                # region and contracts the estimator's Gaussian distribution.
                gross_key = "point_plus_95_excludes_gross"
                smaller = targets["point_in_band_with_95_reporting"] - 1
                larger = targets["strict_90_containment"]
                assert wald_probabilities(larger, slope, information)[gross_key] >= 0.8
                while larger - smaller > 1:
                    middle = (larger + smaller) // 2
                    power = wald_probabilities(middle, slope, information)[gross_key]
                    if power >= 0.8:
                        larger = middle
                    else:
                        smaller = middle
                targets[gross_key] = larger
                for key, n in targets.items():
                    assert wald_probabilities(n - 1, slope, information)[key] < 0.8
                    assert wald_probabilities(n, slope, information)[key] >= 0.8
            else:
                targets = None
            results.append({
                "true_slope": slope,
                "logit_sd": logit_sd,
                "expected_slope_information_per_observation": information,
                "minimum_n_for_80_percent_wald_probability": targets,
                "sample_sizes": rows,
            })
    return results


def separation_status(x, y):
    event_x = x[y]
    nonevent_x = x[~y]
    if not event_x.size or not nonevent_x.size:
        return "single_class"
    if event_x.min() >= nonevent_x.max() or nonevent_x.min() >= event_x.max():
        return "separation"
    return None


def fit_and_profile(x, y):
    """Fit the unpenalized slope and return the optimized intercept profile."""
    event_count = y.sum()
    event_logit = logit(event_count / y.size)
    x_min, x_max = x.min(), x.max()

    def linear_predictor(slope):
        offset = x * slope
        bound_one = event_logit - x_min * slope
        bound_two = event_logit - x_max * slope
        intercept = brentq(
            lambda a: np.sum(expit(a + offset)) - event_count,
            min(bound_one, bound_two) - 1e-8,
            max(bound_one, bound_two) + 1e-8,
            xtol=1e-11,
        )
        return intercept + offset

    def profile_score(slope):
        eta = linear_predictor(slope)
        # Sum the Bernoulli residual without subtracting probabilities from 1.
        residual = np.where(y, expit(-eta), -expit(eta))
        return float(np.dot(x, residual))

    score_at_zero = profile_score(0.0)
    direction = 1 if score_at_zero >= 0 else -1
    edge = float(direction)
    for _ in range(24):
        if direction * profile_score(edge) <= 0:
            break
        edge *= 2
    else:
        raise RuntimeError("Finite MLE slope not bracketed")
    fitted_slope = brentq(profile_score, min(0.0, edge), max(0.0, edge), xtol=1e-10)

    signed_outcome = np.where(y, 1.0, -1.0)

    def profile_log_likelihood(slope):
        eta = linear_predictor(slope)
        return float(-np.sum(np.logaddexp(0.0, -signed_outcome * eta)))

    return fitted_slope, linear_predictor(fitted_slope), profile_log_likelihood


def binomial_metric(successes, denominator):
    estimate = successes / denominator
    z = norm.ppf(0.975)
    adjustment = 1 + z**2 / denominator
    midpoint = (estimate + z**2 / (2 * denominator)) / adjustment
    radius = z * sqrt(
        estimate * (1 - estimate) / denominator + z**2 / (4 * denominator**2)
    ) / adjustment
    return {
        "count": int(successes),
        "denominator": denominator,
        "fraction": estimate,
        "wilson_95_monte_carlo_interval": [max(0, midpoint - radius), min(1, midpoint + radius)],
    }


def simulate_cell(rng, n, true_slope, curvature_max):
    counts = dict.fromkeys((
        "single_class", "separation", "finite_fit", "point_in_band_with_95_reporting",
        "point_plus_95_excludes_gross", "strict_90_containment", "strict_95_containment",
        "profile_95_covers_true_slope",
    ), 0)
    slope_estimates = []
    ray_checks = 0
    for _ in range(REPETITIONS):
        x = rng.normal(0.0, SIMULATION_SD, size=n)
        y = rng.random(n) < expit(true_slope * x)
        failure = separation_status(x, y)
        if failure:
            counts[failure] += 1
            continue

        fitted_slope, eta, profile_log_likelihood = fit_and_profile(x, y)
        slope_estimates.append(fitted_slope)
        counts["finite_fit"] += 1
        maximum = profile_log_likelihood(fitted_slope)

        def lr(endpoint):
            statistic = 2 * (maximum - profile_log_likelihood(endpoint))
            assert statistic >= -1e-7
            return max(0.0, statistic)

        counts["profile_95_covers_true_slope"] += lr(true_slope) <= CUTOFFS[0.95]
        if BAND[0] <= fitted_slope <= BAND[1]:
            counts["point_in_band_with_95_reporting"] += 1
            counts["point_plus_95_excludes_gross"] += (
                min(lr(GROSS[0]), lr(GROSS[1])) > CUTOFFS[0.95]
            )
            min_lr = np.inf
            for endpoint in BAND:
                statistic = lr(endpoint)
                ratio = endpoint / fitted_slope
                scaled_eta = ratio * eta
                scaled_log_likelihood = -np.logaddexp(
                    0.0, np.where(y, -scaled_eta, scaled_eta)
                ).sum()
                ray_lr = 2 * (maximum - scaled_log_likelihood)
                limit = n * ray_bound_per_observation(ratio, curvature_max)
                assert statistic <= ray_lr + 1e-7
                assert ray_lr <= limit + 1e-7
                min_lr = min(min_lr, statistic)
                ray_checks += 1
            counts["strict_90_containment"] += min_lr > CUTOFFS[0.90]
            counts["strict_95_containment"] += min_lr > CUTOFFS[0.95]

    failures = counts["single_class"] + counts["separation"]
    assert failures + counts["finite_fit"] == REPETITIONS
    assert counts["strict_95_containment"] <= counts["strict_90_containment"]
    assert counts["strict_90_containment"] <= counts["point_plus_95_excludes_gross"]
    assert counts["point_plus_95_excludes_gross"] <= counts["point_in_band_with_95_reporting"]
    return {
        "n": n,
        "true_slope": true_slope,
        "separation_or_single_class_failure": binomial_metric(failures, REPETITIONS),
        "metrics_all_repetitions": {
            key: binomial_metric(value, REPETITIONS) for key, value in counts.items()
        },
        "profile_95_coverage_given_finite_fit": binomial_metric(
            counts["profile_95_covers_true_slope"], counts["finite_fit"]
        ),
        "finite_fitted_slope_quantiles_10_50_90": np.quantile(
            slope_estimates, [0.1, 0.5, 0.9]
        ).tolist(),
        "ray_inequality_comparisons_of_endpoint_lrs": ray_checks,
    }


def percent(metric):
    return f"{100 * metric['fraction']:.1f}%"


def build_report(results):
    limits = results["profile_lr_feasibility_bound"]
    n90, n95 = [
        row["minimum_integer_n_necessary"] for row in limits["containment_limits"]
    ]
    simulation = results["finite_sample_simulation"]
    lines = [
        "# Track A calibration precision planning",
        "",
        "**Planning only.** A strict profile likelihood interval entirely inside [0.8, 1.2] "
        f"requires at least {n90} independent observations at 90% confidence and {n95} at 95%. "
        "These are mathematical feasibility floors. The finish prompt's example calls for a "
        "point estimate of 0.8–1.2 with its CI reported. Full containment adds a stronger "
        "criterion at either confidence level. The gross-slope screen is also a planning scenario.",
        "",
        "Inputs are mathematics and generated independent logistic observations. "
        "The [machine-readable result](trackA_finish_precision.json) contains all calculations "
        "and Monte Carlo intervals.",
        "",
        "## Ideal design bound",
        "",
        r"Let $x_i=\operatorname{logit}(p_i)$, $\eta_i=a+bx_i$, and "
        r"$w(z)=\operatorname{logistic}(z)\operatorname{logistic}(-z)$. "
        "Fit a free intercept and slope by unpenalized logistic maximum likelihood on the "
        "fixed prediction logits. Let $a,b$ denote a finite, identifiable joint MLE.",
        "",
        r"The local slope information after estimating the intercept is the Schur complement "
        r"$I_{b\mid a}=\sum_i w(\eta_i)(x_i-\bar x_w)^2$, where $\bar x_w$ is the weighted mean. "
        r"For $b\ne 0$, this equals $b^{-2}\sum_i w(\eta_i)(\eta_i-\bar\eta_w)^2$. "
        r"It is bounded above by $b^{-2}\sum_i \eta_i^2 w(\eta_i)\le nC/b^2$. "
        r"The maximum $C=\max_z z^2 w(z)$ occurs at either sign of the positive root of "
        r"$z\tanh(z/2)=2$. Equality in the curvature bound requires balanced counts at the two "
        "maximizing logits.",
        "",
        f"The positive root is {limits['maximizing_absolute_logit']:.9f} and "
        f"$C={limits['curvature_max']:.9f}$.",
        "",
        r"Write $g(r)=\ell(ra,rb)$, with $\ell$ the log likelihood. Both fitted scores vanish, "
        r"so $g'(1)=0$. For any $r>0$, $-g''(r)=\sum_i\eta_i^2w(r\eta_i)\le nC/r^2$. "
        r"Integrating twice gives $g(1)-g(t)\le nC(t-1-\log t)$. "
        r"The function $t-1-\log t$ has zero value and derivative at 1 and second derivative $1/t^2$.",
        "",
        r"For a positive endpoint $B$, take $t=B/b$ when $b\in(0.8,1.2)$. "
        r"The fit at slope $B$ can choose intercept $ta$ or one with higher likelihood. "
        r"Thus the profile statistic $LR(B)=2[\ell(a,b)-\sup_\alpha\ell(\alpha,B)]$ "
        r"is at most $2nC(t-1-\log t)$. Strict containment requires both endpoint "
        r"statistics to exceed the relevant one-degree-of-freedom $\chi^2$ cutoff. "
        "The fitted slope must first sit inside the band.",
        "",
        r"The lower endpoint bound increases with $b$ inside the band, and the upper decreases. "
        r"The best minimum occurs where the bounds cross, at $b=(1.2-0.8)/\log(1.2/0.8)$. "
        f"This slope is {limits['best_fitted_slope_for_lr_bound']:.9f} and the smaller endpoint "
        f"statistic cannot exceed {limits['best_minimum_endpoint_lr_per_observation']:.12f} times $n$.",
        "",
        "| Profile interval | LR cutoff | Necessary strict n threshold | First integer eligible |",
        "|---|---:|---:|---:|",
    ]
    for row in limits["containment_limits"]:
        lines.append(
            f"| {row['level']:.0%} | {row['chi_square_cutoff']:.6f} | "
            f"n > {row['strict_n_threshold']:.6f} | {row['minimum_integer_n_necessary']} |"
        )
    lines.extend([
        "",
        "The bound applies to the stated likelihood and cutoffs. Falling above the floor "
        "removes this impossibility. Actual information and power still depend on the design.",
        "",
        "## Gaussian-logit expected information and normal approximation",
        "",
        r"Assume $X\sim N(0,\sigma^2)$ and $Y\mid X\sim\operatorname{Bernoulli}"
        r"(\operatorname{logistic}(\beta X))$, with zero intercept and a correctly specified model. "
        r"Symmetry gives $E[w(\beta X)X]=0$. Quadrature of $E[w(\beta X)X^2]$ gives the "
        "expected slope information per observation after estimating the intercept.",
        "",
        r"Approximate $\hat b$ by a normal variable with mean $\beta$ and standard error "
        r"$s=[nE[w(\beta X)X^2]]^{-1/2}$. The point rule integrates this approximation over "
        "[0.8, 1.2] and reports a 95% interval. The gross-slope rule intersects [0.8, 1.2] with "
        r"$(0.5+z_{0.975}s,\ 2.0-z_{0.975}s)$. The strict 90% rule integrates over "
        r"$(0.8+z_{0.95}s,\ 1.2-z_{0.95}s)$. Empty ranges have probability zero.",
        "",
        "| True slope | Logit SD | Info per obs. | n for 80% point | n for 80% point + gross | n for 80% strict 90% |",
        "|---:|---:|---:|---:|---:|---:|",
    ])
    for scenario in results["gaussian_wald_planning"]:
        targets = scenario["minimum_n_for_80_percent_wald_probability"]
        target_cells = " | ".join(str(targets[key]) for key in (
            "point_in_band_with_95_reporting", "point_plus_95_excludes_gross",
            "strict_90_containment"
        )) if targets else "— | — | —"
        lines.append(
            f"| {scenario['true_slope']:g} | {scenario['logit_sd']:g} | "
            f"{scenario['expected_slope_information_per_observation']:.6f} | {target_cells} |"
        )
    lines.extend([
        "",
        "The sample-size targets apply at true slope 1. The next table uses logit SD 2. "
        "A 95% Wald interval extends approximately one tabulated half-width from the estimate.",
        "",
        "| True slope | n | 95% half-width | Point | Point + gross | Strict 90% |",
        "|---:|---:|---:|---:|---:|---:|",
    ])
    for scenario in results["gaussian_wald_planning"]:
        if scenario["logit_sd"] != SIMULATION_SD:
            continue
        for row in scenario["sample_sizes"]:
            lines.append(
                f"| {scenario['true_slope']:g} | {row['n']} | {row['expected_wald_95_half_width']:.3f} | "
                f"{row['point_in_band_with_95_reporting']:.1%} | "
                f"{row['point_plus_95_excludes_gross']:.1%} | {row['strict_90_containment']:.1%} |"
            )
    lines.extend([
        "",
        "## Finite-sample profile likelihood simulation",
        "",
        f"The simulation used logit SD {SIMULATION_SD:g}, intercept 0, seed {SEED}, and "
        f"{REPETITIONS:,} independent replicates per row. Failed fits include single-class draws "
        "and threshold separation. Decision probabilities use every replicate as the denominator, "
        "with failures counted as zero passes. The simulation uses LR at the relevant slopes for "
        "CI containment, exclusion, and coverage. A finite fit here has a bounded profile interval.",
        "",
        "| True slope | n | Fit failure | Point with 95% reporting | Point + gross | Strict 90% | Strict 95% | 95% coverage among finite fits |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for row in simulation:
        metrics = row["metrics_all_repetitions"]
        lines.append(
            f"| {row['true_slope']:g} | {row['n']} | "
            f"{percent(row['separation_or_single_class_failure'])} | "
            f"{percent(metrics['point_in_band_with_95_reporting'])} | "
            f"{percent(metrics['point_plus_95_excludes_gross'])} | "
            f"{percent(metrics['strict_90_containment'])} | "
            f"{percent(metrics['strict_95_containment'])} | "
            f"{percent(row['profile_95_coverage_given_finite_fit'])} |"
        )
    upper_at_zero = binomial_metric(0, REPETITIONS)["wilson_95_monte_carlo_interval"][1]
    checks = sum(row["ray_inequality_comparisons_of_endpoint_lrs"] for row in simulation)
    lines.extend([
        "",
        f"The JSON reports 95% Wilson Monte Carlo intervals. With {REPETITIONS:,} draws, "
        f"zero observed cases have an upper Wilson endpoint of {upper_at_zero:.2%}. "
        f"All {checks:,} numerical endpoint checks satisfied "
        r"$LR(B)\le 2[g(1)-g(B/b)]\le 2nC(B/b-1-\log(B/b))$.",
        "",
        "**Weakest assumption.** The synthetic design gives 50% expected prevalence and independent, "
        "correctly specified logistic outcomes. Actual prevalence, score spread, clustering, and "
        "model misspecification could change precision. The profile interval uses an asymptotic "
        "cutoff, and the fixed-SE normal approximation can be optimistic at small samples. "
        "Slope alone leaves calibration-in-the-large and local calibration unknown. These calculations "
        "cannot establish cohort eligibility, clinical calibration, or clinical usefulness.",
        "",
        "For broader external-validation sample-size planning, see "
        f"[Riley et al.]({CONTEXT_SOURCE}). The profile LR and information bounds are derived above.",
        "",
    ])
    return "\n".join(lines)


def main():
    bound = ideal_bound()
    simulation = []
    cells = [(slope, n) for slope in TRUE_SLOPES for n in SIZES]
    seeds = np.random.SeedSequence(SEED).spawn(len(cells))
    for (slope, n), seed_sequence in zip(cells, seeds):
        row = simulate_cell(np.random.default_rng(seed_sequence), n, slope, bound["curvature_max"])
        for containment in bound["containment_limits"]:
            if n < containment["minimum_integer_n_necessary"]:
                key = f"strict_{round(100 * containment['level'])}_containment"
                assert row["metrics_all_repetitions"][key]["count"] == 0
        simulation.append(row)
    results = {
        "scope": "Analytic calculations and synthetic independent logistic draws for planning",
        "calibration_point_band": list(BAND),
        "gross_slope_limits": list(GROSS),
        "strict_containment_mandated_by_finish_prompt": False,
        "assumptions": {
            "predictor": "Fixed prediction logit in the proof, Gaussian in planning and simulation",
            "outcome": "Synthetic Bernoulli with probability logistic(true_slope * predictor)",
            "true_intercept": 0.0,
            "estimation": "Unpenalized logistic maximum likelihood with a free intercept",
            "profile_interval": "Inversion of a one-degree-of-freedom chi-square cutoff",
            "simulation_seed": SEED,
            "simulation_repetitions_per_cell": REPETITIONS,
            "simulation_logit_sd": SIMULATION_SD,
            "monte_carlo_interval": "95% Wilson binomial interval",
        },
        "profile_lr_feasibility_bound": bound,
        "gaussian_wald_planning": gaussian_planning(bound["curvature_max"]),
        "finite_sample_simulation": simulation,
        "planning_context_source": CONTEXT_SOURCE,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.with_suffix(".json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    OUTPUT.with_suffix(".md").write_text(build_report(results), encoding="utf-8")


if __name__ == "__main__":
    main()
