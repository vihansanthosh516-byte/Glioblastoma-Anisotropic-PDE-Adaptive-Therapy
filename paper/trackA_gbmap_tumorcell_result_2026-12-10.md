# Track A result: tumor-cell-only core vs periphery, GBmap Wu2020 + Yu2020 (2026-12-10)

Protocol: `paper/trackA_gbmap_tumorcell_prereg_LOCKED_2026-12-10.md`; prereg and code pushed before run. One run, no deviations.
Output: `output/trackA_gbmap_tumorcell/result.json`. Fresh patients (Darmanis cells excluded).

| Eligible patient | Neoplastic cells core / periphery | Hypoxia AUROC |
|---|---|---|
| Wu2020 YCM | 612 / 743 | 0.61 |
| Yu2020 S1 | 231 / 46 | 0.71 |
| Yu2020 S3 | 127 / 39 | 0.72 |
| Yu2020 S6 | 192 / 83 | **0.43 (reversed)** |
| Yu2020 S12 | 158 / 39 | 0.59 |

**Primary: 4/5 core > periphery, sign test p 0.19; stratified AUROC 0.604 -> FAIL** (needed 5/5).
Bastola stratified 0.63; Saadawy 0.54; cell-cycle 0.54.
Descriptive (too few cells in one sector): LWZ 0.86, S11 0.90, S13 0.99, S5 0.82, ZBY 0.54, S2 0.41, PXC 0.37.

## Weakest points
1. Mixed platforms and study-specific "core"/"periphery" definitions.
2. One clear reversal (S6). Effect is small (0.59-0.72) in the others.
3. GBmap's neoplastic label is a harmonized transfer-learning call, not re-checked.

## Running tally of tumor-cell-only analyses (post hoc pooling, not pre-registered)
Eligible patients with core > edge inside tumor cells: Darmanis 2/2, Pai 3/3, Greenwald 1/1, Sweden 2/2, GBmap 4/5 -> 12/13.
One-sided sign test p = 14/8192 = 0.0017. Effect sizes mostly 0.55-0.90. The direction is very consistent; the size varies a lot.
Prior art already reports this gradient (`paper/trackA_prior_art_tumorcell_gradient_2026-12-10.md`).
