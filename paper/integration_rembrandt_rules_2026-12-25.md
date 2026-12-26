# Integration: patient choice on REAL survival, second data set: REMBRANDT (rules locked before any survival value was read, 2026-12-25)

**Main question.** Same as the failed test of 2026-12-24: with only 20 or 40 DNA tests, does our rule for choosing patients get closer to the full answer than random choice, on real survival? New patients, new labs.

**Data.** REMBRANDT (GEO GSE108474 RNA, GSE108475 SNP arrays), 14 institutions, not TCGA. 231 tumor patients have RNA, a processed copy number file and a filled survival field: 113 glioblastoma, 72 other glioma types, 46 diagnosis unknown.
- **Repair.** On GEO the gene names of the RNA table are on the wrong rows, in the authors' table and in the series matrix. The rule was found from sex genes and tested on other genes
  (correlation with own DNA copies: EGFR 0.05 before, 0.57 after; CDK4 0.01, 0.51; MTAP -0.25, 0.68). Code: `src/integration_rembrandt_fixnames.py`.
- **Loss** (fixed before the RNA link was looked at): copy state 0 at the array probe nearest to the middle of CDKN2A, Xba array first. 38 losses. Both arrays agree in 95.6% of 159 patients.
- **RNA:** probe 207039_at. Label odds come from TCGA RNA only, because IDH is not measured here. AUC of RNA for loss: 0.824 in all, 0.713 in glioblastoma.
- **Survival model:** loss, age (middle of the 5-year range; 47 missing, with a flag), glioblastoma, diagnosis unknown. Event 1 = death. Patients with time not above 0 or another event code are left out.

**Right answer.** The log HR of loss with all true labels, same patients and model. **Test.** `src/integration_rembrandt_test.py test`: 3,000 random groups of 100; 20 and 40 tests in waves of 5; our rule unchanged. One run.

**PASS needs both:** (1) error of ours below random, 95% interval over patients (infinitesimal jackknife) fully below 0; (2) at least 20% below random.
**Secondary, reported either way:** ours clearly below the simple residual rule (one wave), 95% interval below 0. All other ways are only described.

**Strength, SIMULATED survival on these same patients (18 data sets, 150 groups, printed only):** ours clearly below random in 61% (83% against a second random draw), below the residual rule in 28%.
Two random picks were called different in 1 of 18. So a fail can still mean too few patients.

**Weak points known now.**
- This is the second try at this question. The first gave -0.153 (-0.317 to +0.011). With two tries, one pass is weaker evidence than one single planned test.
- Only 26% of glioblastomas are called as loss here (over half in the TCGA patients used before). The old 100K array probably misses losses, so the "true" labels are not fully true.
- Mixed diagnoses; IDH unknown; ages are ranges. Beating random is a low bar. A pass does not make the method new.

## Result (one run, 2026-12-25, REAL survival): PASS on the main question; secondary question NOT shown
Source: `output/integration_rembrandt_test_2026-12-25.json`. 231 patients, 171 deaths, 38 losses, 3,000 groups. Log HR with all true labels: 0.118.

| Way of choosing | 20 tests | 40 tests | ours lower by | difference (95% interval) |
|---|---|---|---|---|
| ours | 0.189 | 0.121 | | |
| random | 0.544 | 0.377 | 66.3% | -0.306 (-0.483 to -0.128) |
| case-control | 0.601 | 0.429 | 69.9% | -0.360 (-0.583 to -0.137) |
| residual rule, one wave | 0.326 | 0.195 | 40.5% | -0.106 (-0.296 to +0.085) |
| Tao idea, waves | 0.216 | 0.089 | -1.5% | +0.002 (-0.083 to +0.088) |
| Tao idea, one wave | 0.209 | 0.099 | -0.7% | +0.001 (-0.078 to +0.080) |

- Both pass rules hold. This was the second try at this question. With a stricter interval for two tries (97.5%), the difference is still below 0 (-0.509 to -0.103; computed after the test).
- **Secondary:** not clearly better than the residual rule.
- **Described only:** ours ties with the published Tao idea (our version of it), and with our own rule without the special parts (`fixed_waves`, `no_doubt`). So the gain comes from smart choice in general, not from what is special in ours.
- **Limits:** old array may miss losses; diagnosis unknown in 46; IDH unknown; the RNA table was repaired by us and the data owners have not confirmed it yet; one data set. No clinical claim.
