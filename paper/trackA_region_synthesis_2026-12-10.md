# Track A region part: synthesis of all locked tests (2026-12-10)

Every row is one locked, pre-registered run (plan + code pushed before the run). The score is the same frozen 50-gene
hypoxia/MES program in all rows (`output/trackA_density_adjusted_edge/density_proxy_genes.json`).

## A. Bulk / pseudobulk: core vs edge after removing purity
| Cohort | Purity source | AUROC after purity | p | Verdict | File |
|---|---|---|---|---|---|
| Gill GSE59612 | RNA model | 0.83 | sig | PASS | paper/trackA_gill_* |
| Ivy GAP | RNA model | 0.62 | 0.003 | below bar | paper/trackA_purity_model / ivy |
| Hu 2023 | WES DNA | 0.66 | 0.006 | NOT REPLICATED | paper/trackA_hu_purity_result_2026-12-06.md |
| GSE116520 | RNA model | 0.80 | 0.0009 | PASS | paper/trackA_gse116520_result_2026-12-09.md |
| Greenwald GSE237183 (7 sections) | RNA model | 0.75 | 0.20 | FAIL (underpowered) | paper/trackA_greenwald_result_2026-12-09.md |
| Pai GSE286419 (3 pairs) | RNA model | 0.56 | 0.50 | FAIL | paper/trackA_pai_result_2026-12-09.md |

Problem found: the "beyond purity" effect is largest where purity separates regions worst (GSE116520 purity AUROC 0.61 -> 0.80)
and smallest where purity is measured well (Pai 1.00 -> 0.56; Hu DNA 0.69 -> 0.66). This fits residual confounding (post hoc).

## B. Tumor cells only (purity removed by design)
| Cohort | Eligible patients | Stratified AUROC | p (unit) | Verdict | File |
|---|---|---|---|---|---|
| Darmanis GSE84465 | 2 | 0.77 | 0.0001 (cells) | PASS | paper/trackA_darmanis_tumorcell_result_2026-12-10.md |
| Pai GSE286419 snRNA (same samples as A) | 3 | 0.58 | 0.0001 (cells) | FAIL (bar 0.60) | paper/trackA_pai_tumorcell_result_2026-12-10.md |
| Greenwald Visium spots (same sections as A) | 1 | 0.62 | 0.0001 (spots) | PASS, 1 patient only | paper/trackA_greenwald_tumorspot_result_2026-12-10.md |
| Sweden 5-ALA SL040/SL057 (fresh) | 2 | 0.89 | 0.005 (locations) | PASS | paper/trackA_sweden_5ala_result_2026-12-10.md |
| GBmap Wu2020 + Yu2020 (fresh) | 5 | 0.60 | 0.19 (patients) | FAIL (4/5) | paper/trackA_gbmap_tumorcell_result_2026-12-10.md |

Post hoc pooled: 12/13 eligible patients show core > edge inside tumor cells (sign test p 0.0017). Sizes 0.43-0.99.

## What Track A region can honestly claim
1. Inside tumor cells, a hypoxia/MES program is higher in the tumor core than at the edge, in 12 of 13 patients across 5 datasets.
   The direction is robust. The size varies a lot (median about 0.7).
2. In bulk tissue, much of the core-vs-edge difference is purity. The "beyond purity" part is moderate and partly residual confounding.
3. A DNA-anchored RNA purity model transfers across platforms (rho 0.68 vs WES purity in Hu 2023).

## What it cannot claim
- New biology: the gradient is already published, including on the Sweden cohort (Mossi Albiach et al., Med 2026; de Jong et al., Nature 2026; Ravi et al., Cancer Cell 2022). See `paper/trackA_prior_art_tumorcell_gradient_2026-12-10.md`.
- Tumor-intrinsic cause: Mossi 2026 shows the same gradient in non-tumor cells, so local hypoxia likely acts on all cells.
- A new method that beats existing ones: NOT met (uniqueness rule). Bastola's edge signature performs about as well as the hypoxia program in most cohorts.

## Next steps (ranked)
1. **Blocked on user (1 click):** Wu/Gaiti Dev Cell 2025 Table S1 (`mmc2.xlsx`) maps sample letters to peritumoral / edge / core for
   11 patients (GSE274987 + GSE274986, snRNA). cell.com blocks automated download. With it, an 11-patient MRI-defined three-zone
   tumor-cell test is possible (biggest fresh cohort found).
2. Wang et al. 2024 Sci Adv (CNGB CNP0003766): 5 patients, tumor core + peritumoral snRNA; access terms unverified.
3. For a NEW METHOD (uniqueness rule), the most defensible direction found: a two-axis biopsy model (purity axis + tumor-cell
   state axis) that outputs where a biopsy came from, benchmarked against Bastola, Saadawy, Ivy GAP and Neftel MES on fresh
   data only. Not started: every bulk cohort above is spent, so it needs fresh bulk data with region labels.
