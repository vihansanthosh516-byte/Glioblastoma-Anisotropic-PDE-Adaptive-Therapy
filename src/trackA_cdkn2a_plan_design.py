"""Compute outcome-blind design power for the proposed CDKN2A research plan."""

import json
from pathlib import Path

from scipy.stats import beta, binom

OUTPUT = Path(__file__).resolve().parents[1] / "output" / "trackA_cdkn2a_plan_design_2026-12-11.json"
COMPARATORS = 7
MARGIN = 0.02
ALPHA = 0.05
MIN_CLASS = 15
SENSITIVITY = 0.85
CONFIDENCE_FLOOR = 0.70
MAX_REFERRAL = 0.80


def design(n):
    cutoff = next(k for k in range(n + 1) if binom.sf(k - 1, n, 0.5) <= ALPHA)
    sign = {}
    for win_rate in (0.70, 0.75, 0.80, 0.85):
        probability = float(binom.sf(cutoff - 1, n, win_rate))
        sign[str(win_rate)] = {
            "single": probability,
            "all_comparators_lower_bound": max(0, 1 - COMPARATORS * (1 - probability)),
        }
    prevalence, sensitivity, specificity = 0.45, 0.95, 0.65
    utility_rate = 0.0
    for positives in range(MIN_CLASS, n - MIN_CLASS + 1):
        p_class_count = binom.pmf(positives, n, prevalence)
        for tp in range(1, positives + 1):
            if tp / positives < SENSITIVITY:
                continue
            if beta.ppf(ALPHA, tp, positives - tp + 1) < CONFIDENCE_FLOOR:
                continue
            p_tp = binom.pmf(tp, positives, sensitivity)
            max_fp = int(MAX_REFERRAL * n) - tp
            utility_rate += p_class_count * p_tp * binom.cdf(max_fp, n - positives, 1 - specificity)
    return {
        "usable_test_n": n,
        "minimum_sign_wins": cutoff,
        "sign_power_by_true_win_rate": sign,
        "minimum_mean_gain_at_cutoff_under_design": (0.08 * cutoff - 0.015 * (n - cutoff)) / n,
        "utility_scenario_pass_probability": float(utility_rate),
        "full_gate_design_lower_bound_at_0.80_win_rate": max(
            0, sign["0.8"]["all_comparators_lower_bound"] + utility_rate - 1
        ),
    }


def main():
    result = {
        "scope": "exact calculations under hypothetical design assumptions",
        "proposed": {
            "comparator_count": COMPARATORS,
            "one_sided_alpha": ALPHA,
            "minimum_brier_gain": MARGIN,
            "minimum_per_class": MIN_CLASS,
            "minimum_discovery_n": 60,
            "minimum_test_n": 50,
            "dev_threshold_target_recall": 0.90,
            "minimum_test_recall": SENSITIVITY,
            "minimum_exact_one_sided_recall_bound": CONFIDENCE_FLOOR,
            "maximum_test_referral_rate": MAX_REFERRAL,
        },
        "assumptions": {
            "prevalence": 0.45, "sensitivity": 0.95, "specificity": 0.65,
            "gain_if_win": 0.08, "gain_otherwise": -0.015,
        },
        "designs": [design(n) for n in (50, 60, 75)],
        "weakest_point": "Hypothetical effect and prevalence. Assay eligibility and class counts are unverified.",
    }
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()