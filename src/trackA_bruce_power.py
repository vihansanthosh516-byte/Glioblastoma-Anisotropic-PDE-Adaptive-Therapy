"""Exact design power for the paired, one-sided BRUCE sign-test gate."""

import json
from pathlib import Path

from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "trackA_bruce_power_2026-12-11.json"
ALPHA = 0.05
COMPARATORS = 8
MARGIN = 0.01


def design(n):
    critical = next(k for k in range(n + 1) if binom.sf(k - 1, n, 0.5) <= ALPHA)
    powers = {}
    for probability in (0.60, 0.70, 0.75, 0.80, 0.85):
        per_comparator = float(binom.sf(critical - 1, n, probability))
        powers[str(probability)] = {
            "single_comparison_power": per_comparator,
            "all_comparisons_power_lower_bound": max(0.0, 1 - COMPARATORS * (1 - per_comparator)),
        }
    return {
        "n": n,
        "required_wins": critical,
        "null_tail": float(binom.sf(critical - 1, n, 0.5)),
        "mean_gain_at_critical_under_two_point_design": (critical * 0.03 - (n - critical) * 0.005) / n,
        "power": powers,
    }


def main():
    result = {
        "scope": "planning assumptions only, no patient outcomes",
        "alpha": ALPHA,
        "comparators": COMPARATORS,
        "win_margin_absolute_fraction": MARGIN,
        "designs": [design(n) for n in (30, 31)],
        "weakest_point": (
            "The assumed win probability is unmeasured. The assumed two-point gain distribution is optimistic. The bound covers the "
            "full decision only under that design, where the required wins force the mean gain above the margin."
        ),
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()