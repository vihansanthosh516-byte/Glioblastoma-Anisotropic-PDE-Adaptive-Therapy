# Track A: MGMT status from RNA, development result: NO-GO (2026-12-31)

**The idea of subtracting normal-cell MGMT did not beat simple methods by the required 0.05 AUC in either development cohort. By the [gate](trackC_solve_gates_2026-12-11.md), no test is run.** CGGA 325 and CPTAC GBM methylation stay closed.

The CGGA run finished on 2026-12-31 but was reported late, on 2027-01-01 UTC. No setting was changed.

## Scores (mean cross-validated AUC)
| Method | CGGA 693, n 199 | TCGA-GBM, n 156 |
|---|---:|---:|
| B1 MGMT RNA alone | 0.539 | 0.897 |
| B2 ten-gene classifier, retrained | 0.443 | 0.832 |
| B3 elastic net | 0.488 | 0.542 |
| B4 MGMT + one normal-cell score | **0.541** | 0.929 |
| B5 MGMT + cell markers | 0.489 | **0.941** |
| M1 our mixture model | 0.576 | 0.917 |
| M2 our mixture model, likelihood ratio | 0.571 | 0.917 |
| Gain of our best over the best simple method | +0.035 | -0.024 |
| Verdict (needs +0.05) | no-go | no-go |

Sources: [CGGA](../output/trackC_mgmt_rna_dev/dev_cv.json), [TCGA](../output/trackA_mgmt_tcga_dev.json) (cloud run). In the planned CGGA secondary group (96 primary, IDH-wildtype), ours scored 0.622 and the best simple method 0.560. That gain is above 0.05, but it is a small secondary group and both scores are low. It does not change the verdict.

## Why CGGA looks so different
Checks added after the result ([output](../output/trackC_mgmt_rna_dev/sanity.json)). They change no verdict.
- **The samples are not mixed up.** Recorded sex matches sex-gene RNA (AUC 0.98 in all 693, 0.99 in the 199). Recorded IDH status fits known marker genes (AUC 0.78 to 0.86).
- **The MGMT labels barely relate to MGMT RNA.** AUC is 0.539 in WHO IV (95% bootstrap 0.460 to 0.623) and 0.545 in WHO II-III.
- Only 18 of 36 IDH-mutant WHO IV tumours are labelled methylated, no more than the IDH-wildtype ones (83 of 155). Studies usually report more methylation in IDH-mutant tumours.

The likely reading is that the CGGA 693 MGMT labels are noisy or use a different cutoff. That is not proven, because there is no second assay to check them against. The label source could not be confirmed here. The 325 batch may have the same problem. It was not checked.

## Weak points
1. CGGA 693 cannot judge any RNA method if its labels are this noisy, so the CGGA no-go says little about the idea itself. The TCGA no-go is the informative one.
2. TCGA labels are model-based array calls (MGMT-STP27), not a clinical assay.
3. M1 and M2 were both tried on development data, which flatters our side slightly.

## Meaning
- On TCGA, MGMT RNA plus ordinary cell markers already reaches 0.94. That leaves little room for a new method.
- **Warning for other tracks:** any result that depends on CGGA MGMT labels, such as `src/118_cgga_adjusted_age_mgmt.py`, should be read with this label problem in mind.

**Recommendation:** close this question. Do not spend CGGA 325 or CPTAC on it.
