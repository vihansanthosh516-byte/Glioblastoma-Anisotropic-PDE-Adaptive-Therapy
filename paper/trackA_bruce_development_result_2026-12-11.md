# Track A A06 development decision: stop for baseline saturation

The frozen [gate](trackA_solve_gates_2026-12-11.md) stopped A06 before candidate fitting or test scoring. The strongest baseline was already below the saturation floor. A new model with zero error could still not achieve the required improvement over that baseline on these development patients.

| Comparator | Patient mean absolute error, percentage points |
| --- | ---: |
| Patient independence | 3.427 |
| Field independence | 3.006 |
| Tile independence | 2.625 |
| Tile bounds midpoint | 2.322 |
| Patient common odds ratio | 0.729 |
| Tile common odds ratio | 0.521 |
| Ecological regression | 2.958 |
| Bounded ridge | 1.512 |

These scores come from leave-one-patient-out comparisons on the development patients in the [generated output](../output/trackA_bruce_dev_baselines_2026-12-11.json). Weakest point: both the marginal counts and paired reference come from the same MIBI acquisition, and development patients are concentrated at one site. Error on genuinely separate staining assays could be higher. The public source stores shared Parquet row groups. The extractor uses blind identifiers to index development assay rows before conversion or aggregation. The test labels were neither surfaced nor scored.

This run closes A06 for the current restart. Replacing one dependence model with another cannot overcome the frozen development gate. The [candidate ledger](trackA_restart_candidates_2026-12-11.md) records the next data-eligibility search.