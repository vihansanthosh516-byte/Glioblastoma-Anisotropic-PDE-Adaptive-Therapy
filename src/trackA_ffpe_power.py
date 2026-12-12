"""Exact paired sign-test design for the FFPE RNA-to-methylation gate."""

import json
from pathlib import Path

from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "trackA_ffpe_power_2026-12-11.json"


def design(n):
    critical = next(k for k in range(n + 1) if binom.sf(k - 1, n, 0.5) <= 0.05)
    power = {str(p): float(binom.sf(critical - 1, n, p)) for p in (0.65, 0.75, 0.80, 0.85)}
    return {
        "n": n,
        "required_wins": critical,
        "single_comparator_power": power,
        "all_seven_power_lower_bound": {p: max(0.0, 1 - 7 * (1 - v)) for p, v in power.items()},
        "mean_at_critical_under_two_point_design": (0.08 * critical - 0.01 * (n - critical)) / n,
    }


def main():
    result = {
        "scope": "planning assumptions only",
        "margin": 0.02,
        "alpha": 0.05,
        "design": [design(n) for n in (30, 40, 50)],
        "weakest_point": "The two-point design assumes optimistic, unknown win probabilities.",
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()