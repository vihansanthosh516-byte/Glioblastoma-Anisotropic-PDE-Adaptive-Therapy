# Track B alignment envelope stress test | December 10, 2026

**Next-visit alignment was the harder measurement problem in these synthetic cases.** Widening the sensitivity family to include the true shift suppressed false directions, but also made a real 20-point contrast unresolved in every case with a 4-mm target error.

## Development experiment

Generated 16 fresh seeds from the same synthetic mask generator as the first measurement stress. Each had a near-zero or +20-percentage-point contrast. Perturbed prior x and target y translations independently around the presumed alignment, in 2-mm increments. The three Cartesian families were ±0, ±2 and ±4 mm in each axis. Combined the lowest lower endpoint and highest upper endpoint across variants. An ineligible variant makes the window unresolved, with its failure counted. This family models two directions of translation only. It neither validates a deformable transform nor assigns a probability to any alignment.

| Imposed error | Family | Aligned contrast inside envelope, null | False direction beyond ±2 points | Positive contrast resolved above +2 points |
| --- | --- | ---: | ---: | ---: |
| Prior +4 mm | Single alignment | 0/16 | 16/16 positive | 16/16 |
| Prior +4 mm | ±4 mm | 16/16 | 0/16 | 16/16 |
| Target +4 mm | Single alignment | 0/16 | 16/16 negative | 16/16 |
| Target +4 mm | ±2 mm | 0/16 | 13/16 negative | 16/16 |
| Target +4 mm | ±4 mm | 16/16 | 0/16 | 0/16 |
| 20-mm crop and both +2 mm | ±2 mm | 16/16 | 0/16 | 1/16 |

With the ±4-mm family, the aligned contrast lay inside the envelope in all 96 scenarios (3 errors × 2 effects × 16 reused geometries). The family includes the simulated correct correction by construction. This checks implementation and illustrates an information limit. It does not show that ±4 mm is appropriate on actual scans. The ±2-mm family missed the aligned contrast in every +4-mm target-error case, including every injected positive case. No matched band became ineligible in the seeded stress; a unit test covers that behavior.

## External decision

Prioritize independent next-visit landmarks near the FLAIR/core region and blinded labels before evaluating model complexity. Analyze prior and target registration errors separately. Trace how disagreement varies with distance to the cavity and interval phase. Use development data to set a displacement family, including plausible rotation/deformation and reader disagreement if support exists, then freeze it before external scoring. If credible target alignments can erase an effect of meaningful size, report that loss of resolution rather than narrowing the family after seeing the target.

Reproduce with `python -m src.track_b_alignment_stress --output <new-path>`. [Aggregate](../output/track_b_alignment_stress_20261210/synthetic_summary.json) · [First synthetic stress](trackB_transition_measurement_result_2026-12-10.md)
