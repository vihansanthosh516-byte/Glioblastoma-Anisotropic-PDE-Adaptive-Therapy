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
