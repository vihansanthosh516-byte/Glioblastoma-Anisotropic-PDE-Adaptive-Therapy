# Track A result: tumor-spot-only test, Greenwald GSE237183 Visium (2026-12-10)

Protocol: `paper/trackA_greenwald_tumorspot_prereg_LOCKED_2026-12-10.md`; prereg and code pushed before run. One run, no deviations.
Output: `output/trackA_greenwald_tumorspot/result.json`. Second-tier (same sections as the spent pseudobulk test).

| Patient | Malignant spot fraction core / edge | Malignant spots core / edge | Hypoxia AUROC (malignant spots) |
|---|---|---|---|
| ZH881 | 0.20 / 0.01 | 551 / 14 | 0.91 (descriptive, < 20 edge spots) |
| ZH916 | 0.54 / 0.00 | 1457 / 0 | not computable |
| ZH1019 | 0.34 / 0.08 | 378 / 141 | 0.62 (eligible) |

**Primary (1 eligible patient): AUROC 0.616, spot-level p 0.0001 -> PASS by the letter of the rule.**

## Weakest points
1. Only ONE eligible patient. This PASS is very weak evidence and must not be presented as a replication on its own.
2. Infiltrating sections have few or no 7+/10- spots, as expected; Visium spots mix cells.
3. Bastola 0.50 and cell-cycle 0.51 on the same spots: only the hypoxia program shows the core shift.

## Post hoc tally of all tumor-cell-only analyses (not pre-registered)
Patients with core > edge inside tumor cells/spots: Darmanis 4/4, Pai 3/3, Greenwald 2/2 -> 9/9.
One-sided sign test p = 1/512 = 0.002. Per-patient AUROCs 0.53-0.91.
