# Track A result: Pai GSE286419 core vs margin snRNA (2026-12-09)

Protocol: `paper/trackA_pai_prereg_LOCKED_2026-12-09.md` (pushed before run). One run, no deviations.
Output: `output/trackA_pai/result.json`.

| Metric | Value |
|---|---|
| Samples | 3 IDH-wt patients, core + margin each (pseudobulk snRNA) |
| RNA purity, core / margin | 0.83/0.50, 0.73/0.37, 0.67/0.40 -> purity AUROC 1.00 |
| Hypoxia raw AUROC | 1.00 (exact p 0.05, floor) |
| **Hypoxia after purity (primary)** | **0.56, exact p 0.50; core > margin in 2/3 -> FAIL** |
| Bastola raw / adj | 1.00 / 0.67 |
| Saadawy raw / adj | 0.67 / 0.44 |

## Weakest points
1. n = 3 pairs; could never reach p < 0.05 (stated in advance).
2. With 6 points and purity perfectly separating groups, the residualisation removes almost all group difference by construction (collinearity).

## What this changes (important, applies to the whole Track A claim)
Here the purity model separated core from margin cleanly, and the hypoxia signal beyond purity nearly vanished (0.56).
Across cohorts, the "beyond purity" effect is largest where purity was measured worst:

| Cohort | Purity AUROC (how well purity separates regions) | Hypoxia after purity |
|---|---|---|
| GSE116520 | 0.61 (model weak) | 0.80 |
| Hu 2023 (DNA purity) | 0.69 | 0.66 |
| Pai | 1.00 (model clean) | 0.56 |

This pattern fits residual confounding: part of the "beyond purity" signal may be purity the model missed.
It is post hoc across 3 cohorts and not a test. The claim "hypoxia marks core beyond purity" must carry this caveat.
