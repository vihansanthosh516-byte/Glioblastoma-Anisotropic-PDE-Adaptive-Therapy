"""Development diagnostics for the three-visit FLAIR transition."""

import numpy as np
from scipy.ndimage import binary_erosion

from src.track_b_coverage_scoring import ScanCoverage
from src.track_b_transition_estimand import (
    GRID_SPACING_MM,
    construct_history_states,
    target_field_coverage,
)


def _coverage_mask(coverage, visit, shape):
    if not isinstance(coverage, ScanCoverage):
        raise TypeError("coverage must be a geometry-derived ScanCoverage")
    if coverage.visit != visit or coverage.mask.shape != shape:
        raise ValueError(f"expected {visit} coverage with shape {shape}")
    return coverage.mask


def history_on_coverage(previous, middle, previous_coverage, middle_coverage):
    """Return history states with the 2-mm lookup neighborhoods observed.

    Distance bands use the observed middle-visit core. The six face neighbors
    and center cover the exact lookup radius on the isotropic 2-mm grid.
    Exclude grid-edge candidates whose neighborhoods extend outside the grid.
    """
    previous, middle = map(np.asarray, (previous, middle))
    prior_mask = _coverage_mask(previous_coverage, "previous", previous.shape)
    middle_mask = _coverage_mask(middle_coverage, "middle", middle.shape)
    state, bands = construct_history_states(
        np.where(prior_mask, previous, 0),
        np.where(middle_mask, middle, 0),
        voxel_spacing_mm=GRID_SPACING_MM,
    )
    state[~binary_erosion(prior_mask & middle_mask)] = 0
    return state, bands


def transition_bounds(state, bands, target, target_coverage, *, min_voxels=10):
    """Bound the risk difference over missing follow-up labels.

    Eligibility and distance weights come entirely from the supplied history
    states. Coverage alone determines which target labels are observable.
    Each missing voxel can take either outcome. These bounds condition on
    the supplied registration and labels and have no sampling interpretation.
    """
    state, bands, target = map(np.asarray, (state, bands, target))
    observed = _coverage_mask(target_coverage, "target", state.shape)
    if target.shape != state.shape:
        raise ValueError("target shape does not match the history")
    if not np.isin(target[observed], [0, 1, 2, 3, 4]).all():
        raise ValueError("invalid observed target label")
    rows = target_field_coverage(state, bands, observed, min_voxels=min_voxels)
    if not rows:
        return None
    matched_total = sum(min(row["n_new"], row["n_persistent"]) for row in rows)
    converted = observed & np.isin(target, [1, 3])
    lo = hi = 0.0
    result = []
    for row in rows:
        band_converted = (bands == row["band"]) & converted
        entry = {"band": row["band"], "weight": min(row["n_new"], row["n_persistent"]) / matched_total}
        for group, code in (("new", 1), ("persistent", 2)):
            count = row[f"n_{group}"]
            missing = row[f"{group}_outside"]
            conversions = int(np.count_nonzero(band_converted & (state == code)))
            entry[f"n_{group}"] = count
            entry[f"{group}_missing"] = missing
            entry[f"{group}_conversions"] = conversions
            entry[f"{group}_risk_bounds"] = [conversions / count, (conversions + missing) / count]
        new_lo, new_hi = entry["new_risk_bounds"]
        persistent_lo, persistent_hi = entry["persistent_risk_bounds"]
        lo += entry["weight"] * (new_lo - persistent_hi)
        hi += entry["weight"] * (new_hi - persistent_lo)
        result.append(entry)
    return {"bounds": [lo, hi], "bands": result}


def alignment_envelope(results):
    """Take the outer bounds over a predeclared family of alignments.

    An alignment with no eligible matched band makes the result unresolved.
    The envelope only describes the supplied family and has no confidence
    level unless fit and validated in a separate measurement study.
    """
    results = list(results)
    if not results:
        raise ValueError("at least one alignment variant is required")
    endpoints = []
    for result in results:
        if result is None:
            continue
        interval = np.asarray(result["bounds"], dtype=float)
        if (interval.shape != (2,) or not np.isfinite(interval).all()
                or interval[0] > interval[1] or (np.abs(interval) > 1 + 1e-12).any()):
            raise ValueError("invalid alignment bounds")
        endpoints.append(interval)
    n_ineligible = len(results) - len(endpoints)
    bounds = None
    if not n_ineligible:
        bounds = [float(min(pair[0] for pair in endpoints)), float(max(pair[1] for pair in endpoints))]
    return {"bounds": bounds, "n_variants": len(results), "n_ineligible": n_ineligible}
