# Track A: is there a low-purity gap for a new CDKN2A RNA method? (2026-12-31)

**Answer: no gap that purity can fill.** A simple three-gene model (CDKN2A, CDKN2B, MTAP) with a cutoff learned from other cancers is already close to the best possible cutoff for that score.

**Status: development data, not a test.** Nine TCGA cancers were used: PAAD, MESO, ESCA, SKCM (primary tumours only), BLCA, LUSC, HNSC, LUAD, STAD. They can no longer serve as an untouched test for this question. The CPTAC test list stays sealed; no CPTAC non-GBM file was opened. The nine cancers were picked because CDKN2A loss was expected to be common, not at random.

## Data
- 2,793 paired primary tumours (GDC STAR counts and ASCAT3, same sample, one file each, FFPE excluded, md5 checked).
- 2,771 usable for the DNA label: 550 whole-gene losses and 2,221 kept. 22 mixed calls were excluded.
- 2,612 have a published DNA-based ABSOLUTE purity (521 losses).

## 1. Ranking drops a little at low purity, and purity does not fix it
Same-cancer AUC ([output](../output/trackA_pancan_gap_dev.json)). "Other cancers" means trained with that cancer left out.

| Score | All | Purity < 0.4 | 0.4-0.6 | 0.6 or more |
|---|---:|---:|---:|---:|
| Patients / losses | 2,612 / 521 | 766 / 102 | 869 / 186 | 977 / 233 |
| Trio, frozen on GBM | 0.967 | 0.945 | 0.966 | 0.982 |
| CNAPE refit, frozen on GBM | 0.949 | 0.914 | 0.947 | 0.965 |
| A23 constrained rule, frozen on GBM | 0.849 | 0.886 | 0.873 | 0.813 |
| Trio, other cancers | 0.965 | 0.946 | 0.961 | 0.982 |
| Trio x normal-cell RNA markers | 0.967 | 0.950 | 0.964 | 0.983 |
| Trio x TRUE purity | 0.965 | 0.945 | 0.960 | 0.982 |

Gain over the trio in the low-purity group:
- true purity: -0.0005 AUC (95% bootstrap interval -0.0058 to 0.0044)
- normal-cell RNA markers: +0.0042 (-0.0045 to 0.0139)

## 2. The cutoff is the main failure
| Rule | Losses found | Patients sent |
|---|---:|---:|
| Trio, fixed GBM cutoff | 75% | 19% |
| CNAPE refit, fixed GBM cutoff | 98% | 62% |
| A23 constrained rule, fixed GBM cutoff | 77% | 39% |
| Trio, MIX-style cutoff per cancer, no labels | 98% | 45% |
| Trio, BG14-style cutoff per cancer, no labels | 98% | 44% |

These rows use the 2,612 patients with purity. MIX and BG14 were re-implemented from the paper's description; the authors' code was not run.

## 3. A cutoff learned from other cancers nearly closes it
All 2,771 usable patients, aiming to find 90% ([output](../output/trackA_pancan_cutoff_dev.json)).

| Trio cutoff | Losses found | Patients sent | Cancers at 85% or more |
|---|---:|---:|---:|
| Learned from the other eight cancers | 92% | 27% | 5 of 9 |
| Label-free mixture aimed at 90% | 98% | 46% | 9 of 9 |
| Perfect cutoff (uses the DNA answers) | 89% | 28% | 9 of 9 |

What is left is uneven performance: pancreas 77%, melanoma 77%, stomach 82% and mesothelioma 82% found. These groups are small (39, 26, 33 and 34 losses).

## Weak points
1. ASCAT3 on SNP arrays is the truth here. At low purity it can miss real losses, which would hide or create errors. ABSOLUTE purity can also be wrong.
2. Purity was tested as an added term and an interaction in logistic models, not in every possible model. A more complex model could still find something.
3. The GBM-frozen rules were never meant for other tissues.
4. The analysis was not preregistered. The section 3 check was added after sections 1 and 2 were seen.
5. RCANE, CNVkit and CopyKAT were not run here.

## Recommendation
Do not build the purity-aware method, and do not spend the sealed CPTAC cancers on it. A locked CPTAC test of the simple trio would be a fair confirmation, but it is not a new method.

Scripts: `src/trackA_pancan_dev.py`, `src/trackA_pancan_gap.py`, `src/trackA_pancan_cutoff.py`. Downloaded data stay on the PC.
