"""Run the Track B geometric stress experiment on digital masks only."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import affine_transform

from src.track_b_coverage_scoring import (
    common_support,
    coverage_from_geometry,
    transition_window_on_support,
)
from src.track_b_transition_audit import history_on_coverage, transition_bounds
from src.track_b_transition_estimand import history_band_counts


SHAPE = (35, 35, 35)
EFFECTS = {"null": (0.25, 0.25), "positive": (0.40, 0.20)}
SCENARIOS = {
    # Removed y slices, target y offset error, prior x offset error (voxels).
    "aligned": (0, 0, 0),
    "crop_4mm": (2, 0, 0),
    "crop_12mm": (6, 0, 0),
    "crop_20mm": (10, 0, 0),
    "crop_28mm": (14, 0, 0),
    "target_shift_2mm": (0, 1, 0),
    "target_shift_4mm": (0, 2, 0),
    "prior_shift_2mm": (0, 0, 1),
    "prior_shift_4mm": (0, 0, 2),
    "crop_and_shifts": (10, 1, 1),
}
SEEDS = tuple(range(202612100, 202612124))
SIGN_MARGIN = 0.02


def _resample(labels, visit, offset, *, start_y=0):
    native = labels[:, start_y:, :]
    transform = np.eye(4)
    transform[:3, 3] = offset
    transform[1, 3] -= start_y
    registered = affine_transform(
        native, transform, output_shape=SHAPE, order=0, prefilter=False
    )
    return registered, coverage_from_geometry(visit, native.shape, SHAPE, transform)


def _history(seed):
    rng = np.random.default_rng(seed)
    axes = np.indices(SHAPE)
    center = (17, rng.integers(13, 19), rng.integers(15, 20))
    radius = rng.uniform([12, 11, 10], [15, 15, 14])
    distance = sum(((axis - origin) / scale) ** 2 for axis, origin, scale in zip(axes, center, radius))
    core = distance <= rng.uniform(0.10, 0.18)
    flair = (distance <= 1.0) & ~core
    middle = np.where(core, 1, np.where(flair, 2, 0)).astype(np.uint8)
    old_edge = center[0] + 0.20 * (axes[2] - center[2]) + rng.uniform(-2, 2)
    previous = np.where((middle == 2) & (axes[0] > old_edge), 0, middle)
    return previous, middle, rng.random(SHAPE)


def _target(middle, state, bands, rates, jitter):
    # Put conversions preferentially on opposite sides in the two groups.
    # This deliberately makes the y crop informative rather than random.
    ranking = np.indices(SHAPE)[1] + 3 * jitter
    target = middle.copy()
    for row in history_band_counts(state, bands):
        for code, rate in enumerate(rates, start=1):
            selected = (state == code) & (bands == row["band"])
            indices = np.flatnonzero(selected)
            scores = ranking[selected] * (1 if code == 1 else -1)
            converted = indices[np.argsort(scores)[: round(len(indices) * rate)]]
            target.flat[converted] = 3
    return target


def _run_case(seed, rates):
    previous, middle, jitter = _history(seed)
    middle_image, middle_cov = _resample(middle, "middle", (0, 0, 0))
    previous_image, previous_cov = _resample(previous, "previous", (0, 0, 0))
    true_state, truth_bands = history_on_coverage(previous_image, middle_image, previous_cov, middle_cov)
    target = _target(middle, true_state, truth_bands, rates, jitter)
    _, full_target = _resample(target, "target", (0, 0, 0))
    truth, _ = transition_bounds(true_state, truth_bands, target, full_target)["bounds"]

    results = {}
    for name, (crop, target_error, prior_error) in SCENARIOS.items():
        prior, prior_cov = _resample(previous, "previous", (prior_error, 0, 0))
        state, bands = history_on_coverage(prior, middle_image, prior_cov, middle_cov)
        observed, target_cov = _resample(target, "target", (0, target_error, 0), start_y=crop)
        support = common_support((prior_cov, middle_cov, target_cov), ("previous", "middle", "target"))
        complete = transition_window_on_support(state, bands, observed, support)
        result = transition_bounds(state, bands, observed, target_cov)
        results[name] = {
            "truth": truth,
            "complete_case": complete["difference"] if complete else None,
            "coverage_bounds": result["bounds"] if result else None,
        }
    return results


def _stationary(seed):
    _, middle, _ = _history(seed)
    origin, middle_cov = _resample(middle, "middle", (0, 0, 0))
    new_fractions = []
    for shift in (0, 1, 2, 3):
        prior, prior_cov = _resample(middle, "previous", (shift, 0, 0))
        states, _ = history_on_coverage(prior, origin, prior_cov, middle_cov)
        new_fractions.append(float(np.count_nonzero(states == 1) / np.count_nonzero(states)))
    return new_fractions


def _aggregate(rows, positive):
    truth = np.array([row["truth"] for row in rows])
    points = np.array([row["complete_case"] for row in rows if row["complete_case"] is not None])
    valid = [row for row in rows if row["coverage_bounds"] is not None]
    bounds = np.array([row["coverage_bounds"] for row in valid])
    truths_with_bounds = np.array([row["truth"] for row in valid])
    lower, upper = bounds.T
    return {
        "n_digital_masks": len(rows),
        "truth_median": float(np.median(truth)),
        "complete_case_median": float(np.median(points)) if points.size else None,
        "complete_case_n": int(points.size),
        "complete_case_positive_over_2pp": int(np.count_nonzero(points > SIGN_MARGIN)),
        "complete_case_negative_below_minus_2pp": int(np.count_nonzero(points < -SIGN_MARGIN)),
        "bounds_n": len(valid),
        "bounds_median_endpoints": np.median(bounds, axis=0).tolist(),
        "bounds_contain_true_contrast": int(np.count_nonzero(
            (lower <= truths_with_bounds + 1e-12) & (truths_with_bounds <= upper + 1e-12)
        )),
        "bounds_resolve_positive_over_2pp": int(np.count_nonzero(lower > SIGN_MARGIN)),
        "bounds_resolve_negative_below_minus_2pp": int(np.count_nonzero(upper < -SIGN_MARGIN)),
        "truth_matches_injection": bool((truth > SIGN_MARGIN).all()) if positive else bool(
            (abs(truth) < 0.005).all()
        ),
    }


def experiment():
    summary = {}
    for effect, rates in EFFECTS.items():
        cases = [_run_case(seed, rates) for seed in SEEDS]
        summary[effect] = {
            name: _aggregate([case[name] for case in cases], effect == "positive")
            for name in SCENARIOS
        }
    stationary = np.array([_stationary(seed) for seed in SEEDS])
    return {
        "evidence": "synthetic_development",
        "grid_shape": SHAPE,
        "spacing_mm": 2,
        "seeds": SEEDS,
        "scenario_voxels": SCENARIOS,
        "scenario_axis_order": ["crop_y", "target_error_y", "prior_error_x"],
        "injected_rates_new_persistent": EFFECTS,
        "material_direction_reporting_threshold": SIGN_MARGIN,
        "stationary_prior_shift_mm": [0, 2, 4, 6],
        "stationary_apparent_new_fraction_median": np.median(stationary, axis=0).tolist(),
        "stationary_apparent_new_fraction_max": stationary.max(axis=0).tolist(),
        "results": summary,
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
