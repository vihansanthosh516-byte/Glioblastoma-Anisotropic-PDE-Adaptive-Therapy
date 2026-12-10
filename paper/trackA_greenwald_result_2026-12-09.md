# Track A result: Greenwald GSE237183 enhancing vs infiltrating (2026-12-09)

Protocol: `paper/trackA_greenwald_prereg_LOCKED_2026-12-09.md` (pushed before run). One run.
Output: `output/trackA_greenwald/result.json`.
Deviation 1: `h5py` was missing in `.venv`; installed with pip. The script crashed at import before reading any data. Code unchanged.

| Metric | Value |
|---|---|
| Sections | 3 enhancing core / 4 infiltrating edge (3 paired patients) |
| Hypoxia raw AUROC | 1.00 (exact p 0.029, the minimum possible) |
| **Hypoxia after RNA purity (primary)** | **0.75, exact p 0.20 -> FAIL** |
| Paired, after purity | core > edge in 2/3 (ZH881 +0.17, ZH916 +1.31, ZH1019 -0.48) |
| RNA purity AUROC | 0.67 (one value 1.06, outside 0-1: model extrapolating on Visium pseudobulk) |
| Bastola raw / adj | 0.83 / 0.58 |
| Saadawy raw / adj | 0.58 / 0.33 |

## Weakest points
1. n = 7 sections; only a perfect split could pass (p floor 0.029). Underpowered by design (stated in advance).
2. Purity model output 1.06 for one section: off-scale on Visium pseudobulk, so the adjustment is noisy.
3. Direction after purity agrees with the other cohorts (AUROC 0.75 > 0.5) but is not significant.

## Cross-cohort table (hypoxia after purity, all locked)
| Cohort | AUROC | p | Bar |
|---|---|---|---|
| Gill | 0.83 | sig | met |
| Ivy GAP | 0.62 | 0.003 | not met |
| Hu 2023 (DNA purity) | 0.66 | 0.006 | not met |
| GSE116520 | 0.80 | 0.0009 | met |
| Greenwald (7 sections) | 0.75 | 0.20 | FAIL (underpowered) |

Same direction in 5/5 cohorts; significant in 4/5; bar met in 2/5.
