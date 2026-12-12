"""Power calculations for the locked CPTAC tissue ratio benchmark."""

import json
from pathlib import Path

from scipy.stats import binom

OUT = Path(__file__).resolve().parents[1] / "output" / "trackA_glutamate_power_2026-12-11.json"


def design(n):
    critical = next(k for k in range(n + 1) if binom.sf(k - 1, n, 0.5) <= 0.05)
    power = {str(p): float(binom.sf(critical - 1, n, p)) for p in (0.65, 0.75, 0.80, 0.85)}
    return {
        "n": n,
        "critical_wins": critical,
        "single_comparator_power": power,
        "all_eight_power_lower_bound": {p: max(0, 1 - 8 * (1 - v)) for p, v in power.items()},
        "minimum_design_mean_at_critical": (critical * 0.30 - (n - critical) * 0.05) / n,
    }


def main():
    result = {
        "scope": "assumed win-loss distribution, no patient outcomes",
        "win_margin_discovery_sd": 0.10,
        "win_gain_assumed": 0.30,
        "nonwin_gain_assumed": -0.05,
        "designs": [design(n) for n in (30, 40, 54)],
        "weakest_point": "Large true patient-level wins are assumed, not observed.",
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()