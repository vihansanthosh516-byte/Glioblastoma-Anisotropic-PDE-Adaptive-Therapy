"""Regression tests using fabricated 2-mm grids."""

import unittest

import numpy as np

from src.track_b_coverage_scoring import coverage_from_geometry
from src.track_b_transition_audit import alignment_envelope, history_on_coverage, transition_bounds
from src.track_b_transition_estimand import summarize_window


class TransitionAuditTest(unittest.TestCase):
    shape = (7, 7, 7)

    def coverage(self, visit, x_start=0, x_stop=7):
        transform = np.eye(4)
        transform[0, 3] = -x_start
        return coverage_from_geometry(
            visit, (x_stop - x_start, 7, 7), self.shape, transform
        )

    def test_history_requires_prior_lookup_neighborhood(self):
        previous = np.zeros(self.shape, dtype=int)
        previous[2, 2, 2] = 2
        middle = np.zeros(self.shape, dtype=int)
        middle[0, 0, 0] = 1
        middle[0:4, 2, 2] = 2
        prior_coverage = self.coverage("previous", x_start=1)
        middle_coverage = self.coverage("middle")
        args = (prior_coverage, middle_coverage)
        state, _ = history_on_coverage(previous, middle, *args)
        self.assertEqual(state[:, 2, 2].tolist(), [0, 0, 2, 2, 0, 0, 0])
        previous[0] = 2
        altered, _ = history_on_coverage(previous, middle, *args)
        np.testing.assert_array_equal(altered, state)

    def test_distance_matching_uses_fixed_history_weights(self):
        state = np.zeros(self.shape, dtype=int)
        bands = np.zeros_like(state)
        target = np.zeros_like(state)
        state[:4, 0, 0] = 1
        state[:2, 1, 0] = 2
        state[:3, 2, 0] = 1
        state[:3, 3, 0] = 2
        bands[:, 2:4, 0] = 1
        target[0, 0, 0] = 1
        target[2, 0, 0] = 3  # Missing at follow-up.
        target[0, 3, 0] = 3
        result = transition_bounds(
            state, bands, target, self.coverage("target", x_stop=2), min_voxels=1
        )
        self.assertEqual([row["weight"] for row in result["bands"]], [0.4, 0.6])
        np.testing.assert_allclose(result["bounds"], [-0.3, 0.3])
        self.assertEqual(result["bands"][0]["new_missing"], 2)
        target[2:] = 99
        self.assertEqual(
            transition_bounds(
                state, bands, target, self.coverage("target", x_stop=2), min_voxels=1
            ),
            result,
        )

    def test_full_coverage_collapses_bounds_to_existing_estimate(self):
        state = np.zeros(self.shape, dtype=int)
        state[:, 0, 0] = 1
        state[:3, 1, 0] = 2
        target = np.zeros_like(state)
        target[:4, 0, 0] = 1
        target[:2, 1, 0] = 3
        bands = np.zeros_like(state)
        expected = summarize_window(state, bands, target, min_voxels=1)["difference"]
        result = transition_bounds(state, bands, target, self.coverage("target"), min_voxels=1)
        np.testing.assert_allclose(result["bounds"], [expected, expected])

    def test_missing_target_does_not_exclude_history_eligible_band(self):
        state = np.zeros(self.shape, dtype=int)
        state[3:, 0, 0] = 1
        state[3:, 1, 0] = 2
        target = np.zeros_like(state)
        coverage = self.coverage("target", x_stop=2)
        self.assertEqual(
            transition_bounds(state, target, target, coverage, min_voxels=1)["bounds"],
            [-1.0, 1.0],
        )
        self.assertIsNone(transition_bounds(state, target, target, coverage))

    def test_coverage_roles_and_observed_labels_validated(self):
        state = np.zeros(self.shape, dtype=int)
        with self.assertRaisesRegex(TypeError, "ScanCoverage"):
            transition_bounds(state, state, state, np.ones(self.shape, bool))
        with self.assertRaisesRegex(ValueError, "target"):
            transition_bounds(state, state, state, self.coverage("previous"))
        with self.assertRaisesRegex(ValueError, "target label"):
            transition_bounds(state, state, state + 99, self.coverage("target"))

    def test_alignment_envelope_has_outer_endpoints(self):
        outcome = alignment_envelope([{"bounds": [0.05, 0.10]}, {"bounds": [-0.07, 0.08]}])
        self.assertEqual(outcome, {"bounds": [-0.07, 0.10], "n_variants": 2, "n_ineligible": 0})

    def test_ineligible_alignment_cannot_be_silently_dropped(self):
        outcome = alignment_envelope([{"bounds": [0.10, 0.30]}, None])
        self.assertEqual(outcome, {"bounds": None, "n_variants": 2, "n_ineligible": 1})
        with self.assertRaisesRegex(ValueError, "at least one"):
            alignment_envelope([])
        with self.assertRaisesRegex(ValueError, "invalid"):
            alignment_envelope([{"bounds": [0.4, 0.3]}])


if __name__ == "__main__":
    unittest.main()
