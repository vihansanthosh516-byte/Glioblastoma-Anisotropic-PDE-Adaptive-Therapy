"""Check alignment envelopes when residual translation is in or out of family."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from src.track_b_transition_audit import alignment_envelope, history_on_coverage, transition_bounds
from src.track_b_transition_stress import EFFECTS, SIGN_MARGIN, _history, _resample, _target


SEEDS = tuple(range(202612124, 202612140))
ERRORS = {
    "prior_error_4mm": (0, 2, 0),
    "target_error_4mm": (0, 0, 2),
    "crop_and_errors_2mm": (10, 1, 1),
}
RADII = (0, 1, 2)


def _case(seed, rates, crop, prior_error, target_error):
    previous, middle, jitter = _history(seed)
    origin, origin_coverage = _resample(middle, "middle", (0, 0, 0))
    prior, prior_coverage = _resample(previous, "previous", (0, 0, 0))
    states, bands = history_on_coverage(prior, origin, prior_coverage, origin_coverage)
    target = _target(middle, states, bands, rates, jitter)
    _, full_target = _resample(target, "target", (0, 0, 0))
    truth = transition_bounds(states, bands, target, full_target)["bounds"][0]

    prior_variants = {}
    target_variants = {}
    for correction in range(-max(RADII), max(RADII) + 1):
        prior, prior_coverage = _resample(previous, "previous", (prior_error + correction, 0, 0))
        prior_variants[correction] = history_on_coverage(prior, origin, prior_coverage, origin_coverage)
        target_variants[correction] = _resample(
            target, "target", (0, target_error + correction, 0), start_y=crop
        )
    pair_results = {
        (p, t): transition_bounds(*prior_variants[p], *target_variants[t])
        for p, t in itertools.product(prior_variants, target_variants)
    }
    return truth, {
        radius: alignment_envelope(
            result for (p, t), result in pair_results.items() if max(abs(p), abs(t)) <= radius
        )
        for radius in RADII
    }


def _summarize(cases, radius):
    observed = [(truth, by_radius[radius]["bounds"]) for truth, by_radius in cases]
    valid = [(truth, bounds) for truth, bounds in observed if bounds is not None]
    widths = [hi - lo for _, (lo, hi) in valid]
    return {
        "n_cases": len(observed),
        "carries_true_contrast": sum(lo - 1e-12 <= truth <= hi + 1e-12 for truth, (lo, hi) in valid),
        "resolves_positive_over_2pp": sum(lo > SIGN_MARGIN for _, (lo, _) in valid),
        "resolves_negative_below_minus_2pp": sum(hi < -SIGN_MARGIN for _, (_, hi) in valid),
        "eligibility_unstable": len(observed) - len(valid),
        "median_width": float(np.median(widths)) if widths else None,
    }


def experiment():
    results = {}
    for effect, rates in EFFECTS.items():
        results[effect] = {}
        for name, shifts in ERRORS.items():
            cases = [_case(seed, rates, *shifts) for seed in SEEDS]
            results[effect][name] = {f"plus_minus_{2 * r}mm": _summarize(cases, r) for r in RADII}
    return {
        "evidence": "synthetic_development",
        "seeds": SEEDS,
        "correction_families": "prior x and target y shifts vary independently in 2 mm increments",
        "imposed_errors_in_voxels_crop_y_prior_x_target_y": ERRORS,
        "results": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    path = parser.parse_args().output
    result = experiment()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
