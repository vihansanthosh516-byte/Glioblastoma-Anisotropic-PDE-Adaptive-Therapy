# Track A: Hu 2023 hypoxia beyond DNA purity — RESULT (2026-12-06)

One locked run (commit e753669; code SHA-256 dc5e6926...e62e). Output `output/trackA_hu_purity/result.json`. 108 IDH-wt GBM biopsies (67 CE, 41 NE), 29 patients (13 with both).

## Frozen verdict: NOT REPLICATED (0.70 bar missed; signal significant)

| Quantity | Value |
|---|---|
| WES DNA purity, CE vs NE median | 0.68 vs 0.55; AUROC 0.685 |
| Hypoxia/MES program, raw | AUROC 0.729, within-patient p 0.003 |
| **Hypoxia/MES program after WES purity** | **AUROC 0.664, p 0.006** (needed 0.70) |
| After RNA-model purity | 0.644 |
| Bastola raw / WES-adjusted | 0.746 / 0.690 |
| Saadawy raw / WES-adjusted | 0.702 / 0.648 |
| **TCGA-trained RNA purity model vs WES purity (external check)** | **Spearman 0.68** |

## Cross-cohort picture (hypoxia/MES program after purity adjustment)

| Cohort | Labels | Purity source | AUROC after purity | p |
|---|---|---|---:|---:|
| Gill 2014 | MRI CE vs NE | RNA model | 0.83 | (bootstrap CI above 0.5) |
| Ivy GAP | pathologist CT vs LE | RNA model | 0.62 | 0.003 |
| **Hu 2023** | **MRI CE vs NE** | **WES DNA** | **0.66** | **0.006** |

Every cohort keeps a significant core signal beyond purity; the size is moderate (0.62-0.83) and the pre-set 0.70 bar was met only in Gill. This is three locked tests; no rule was changed after seeing results.

## What is solid now

1. Core vs edge expression differences are only partly tumor content. A hypoxia/mesenchymal-reactive program marks the enhancing core beyond DNA-measured purity, consistently but modestly.
2. A rank-based RNA purity model trained on TCGA DNA purity transfers to an independent cohort and platform (rho 0.68 vs WES purity in Hu).
3. Earlier claim "tumor density explains core vs edge" is withdrawn.

## Weakest points

- Effect size moderate; 13 patients have both labels in Hu; Ivy and Gill partly exposed today.
- The hypoxia program is known biology (hypoxia in enhancing core); novelty is the purity-controlled, multi-cohort test, not the program.
