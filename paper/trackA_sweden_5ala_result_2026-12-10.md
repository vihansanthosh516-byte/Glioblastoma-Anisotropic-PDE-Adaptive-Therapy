# Track A result: tumor-cell-only test along 5-ALA / distance gradient, CELLxGENE SL040 + SL057 (2026-12-10)

Protocol: `paper/trackA_sweden_5ala_prereg_LOCKED_2026-12-10.md`; prereg and code pushed before run. One run.
Output: `output/trackA_sweden_5ala/result.json`. FRESH data (first use in this project).

**Deviation 1 (arithmetic in prereg text, not in method).** The prereg said SL040 has C(6,4)=15 location assignments.
The rule as written (4 high-fluorescence core locations + 3 eligible periphery locations) gives C(7,4)=35, so 35 x 6 = 210
assignments, p floor 1/210. The code followed the written rule. The text count was wrong. No analysis choice changed.

| Metric | Value |
|---|---|
| Tumor cells core / edge | SL040 33,311 / 1,191; SL057 9,506 / 540 |
| **Primary: stratified AUROC, tumor cells, core vs periphery** | **0.893, location-level exact p 0.0048 -> PASS** |
| Per patient | SL040 0.88; SL057 0.99 |
| SL040 gradient (location means, tumor cells only) | Spearman rho 0.89 across necrotic core > high > low fluorescence > periphery |
| Bastola stratified | 0.77 |
| Saadawy stratified | 0.47 |
| Cell-cycle control | 0.51 (no proliferation difference) |

## Why it matters
Purity cannot explain this: only tumor cells (authors' labels) are compared. In SL040 the hypoxia/MES program falls
step by step from necrotic core to high to low fluorescence to periphery, inside tumor cells. Inference unit is the
sampled location, not the cell.

## Weakest points
1. 2 patients. The location permutation guards against cell pseudo-replication but not against patient-level chance.
2. SL057 separation is near-perfect (0.99) and Bastola also 0.99: periphery tumor cells there may differ in quality
   (few cells, 540; possible label or ambient-RNA effects). Not checked.
3. Zones are 5-ALA fluorescence and distance, not MRI enhancement.
4. Authors' tumor-cell calls were used as given.

## Exploratory QC (added after the run, not pre-registered; `src/trackA_sweden_qc_explore.py`, `output/trackA_sweden_qc_explore/result.json`)
Core tumor cells have more UMIs than periphery tumor cells (median SL040 23,490 vs 14,638; SL057 29,260 vs 13,606), and the
hypoxia score correlates with UMIs (rho 0.41 / 0.31). Within UMI quintiles the core-vs-periphery AUROC stays high
(SL040 0.66-0.97; SL057 0.95-0.99), so cell quality does not explain the result. Lowest-UMI quintile in SL040 is the weakest (0.66).
Prior art: this gradient was already reported on this same cohort (Mossi Albiach et al., Med 2026); see
`paper/trackA_prior_art_tumorcell_gradient_2026-12-10.md`. This result is confirmatory.
