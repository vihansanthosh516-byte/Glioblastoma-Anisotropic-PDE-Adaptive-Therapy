# Track B transition measurement stress test | December 10, 2026

**Differential scan coverage reversed a deliberately positive transition, and registration error created a positive transition when the true contrast was near zero.** Missing-target bounds fixed the coverage-only problem. They still require credible alignment.

## Design

The simulator generated 24 seeded ellipsoid-and-shell mask geometries on a 2-mm grid. Each geometry received the same two scenarios: 25% conversion in both FLAIR groups (with voxel-count rounding), and 40% newly appearing versus 20% persistent FLAIR conversion. Rates were assigned in each eligible physical-distance band. Conversion locations favored opposite y ends in the two groups, so a one-sided y crop preferentially removed conversions from one group. The stress grid also shifted the previous or next scan by a known number of voxels. A separate stationary experiment used identical prior and origin images.

Both scored methods start from the same history states and use the same target geometry. Complete-case scoring discards uncovered voxels before determining band weights. The new diagnostic fixes band membership, patient/window support and weights from observable history, then counts missing target outcomes in each group. History eligibility requires the center and six face-adjacent voxels to be observed at both prior and origin visits because the history rule searches within 2 mm. Both methods use the same hard labels and neither estimates clinical probabilities. The ±2 percentage-point reporting cutoff describes these stresses; it is not a patient-data decision threshold.

## Results

| Scenario | Injected contrast | Complete-case median | Median lower and upper bound | Bounds contain the aligned contrast |
| --- | ---: | ---: | ---: | ---: |
| Aligned | 0 points | 0.0 points | [0.0, 0.0] | 24/24 |
| 20-mm crop | 0 points | −21.2 points | [−36.3, +0.3] | 24/24 |
| 4-mm prior shift | 0 points | +3.0 points | [+3.0, +3.0] | 0/24 |
| 2-mm target shift | 0 points | −4.0 points | [−4.0, −4.0] | 0/24 |
| Aligned | +20 points | +20.0 points | [+20.0, +20.0] | 24/24 |
| 12-mm crop | +20 points | +17.2 points | [+12.5, +20.0] | 24/24 |
| 20-mm crop | +20 points | +2.9 points | [−16.4, +20.0] | 24/24 |
| 28-mm crop | +20 points | −28.7 points | [−57.2, +21.9] | 24/24 |

- Across all four crop sizes and both effect scenarios, the bounds contained the aligned contrast in **192/192** comparisons. This is a check of missing-data accounting under correct alignment, conditional on the simulated masks.
- The 28-mm crop reversed the injected positive contrast to below −2 points in **24/24** complete-case comparisons. The bounds treated all 24 as unresolved at the ±2 point reporting cutoff. Under a 12-mm crop, the lower bound remained above +2 points in 17/24 positive comparisons.
- With an identical prior and origin mask, median apparent new FLAIR was **0.0%, 0.0%, 4.7%, and 10.8%** under 0-, 2-, 4-, and 6-mm prior shifts. The fixed 2-mm history tolerance absorbs one voxel of translation in this example. Different FLAIR geometry, rotation, resampling and label errors can behave differently.
- With a 20-mm crop plus 2-mm prior and target shifts, the bounds included the aligned contrast in 13/24 null cases and 0/24 positive cases. Coverage alone cannot fix registration.

The simulated geometry and conversion ranks deliberately favor an informative crop. The numbers show what can happen, with no estimate of how often it happens in patient MRI. Each of the two scenarios reuses the same 24 geometries. Interval endpoints in the table are medians across digital masks, with no confidence-interval interpretation.

## What this changes

Keep the historical scorer. For future development, report fixed-history missing-target bounds and complete-case results together. Combine the missing-target analysis with a separate alignment sensitivity and measure local error against independent landmarks and repeat scans before choosing any clinically plausible perturbations. A spatial result whose direction changes across credible geometry choices is unresolved. Report history changes, coverage attrition, and the number of windows whose matched band disappears under perturbation. These diagnostics inform a new protocol rather than altering a frozen result.

Reproduce with `python -m src.track_b_transition_stress --output <new-path>`. The runner refuses to overwrite a result. [Summary JSON](../output/track_b_transition_stress_20261210/synthetic_summary.json) · [Roadmap](trackB_research_roadmap_2026-12-10.md)
