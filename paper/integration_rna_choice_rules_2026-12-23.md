# Integration: which patients of a new lab should get a true DNA test? (rules locked before the test, 2026-12-23)

**SURVIVAL IS SIMULATED. Patients, RNA, DNA calls, age and IDH are real.** A pass is not evidence on real survival.

**Question.** A new lab has cheap RNA for all patients and money for only 20 or 40 true CDKN2A DNA tests. Which patients should be tested, to get the CDKN2A hazard ratio closest to the one with all true labels?

**Our rule (`ours`).** Waves of 5. In each wave, greedily pick the patients whose test most lowers the variance of the log hazard ratio. The variance comes from one joint model: survival, baseline,
and the new lab's RNA quality (intercept and slope of the TCGA label odds, with a prior). Each label guess is first pulled 20% toward 50%, so patients with confident but wrong RNA can still be picked.
The 20% was chosen on the spent labs GLASS and CPTAC, out of 0, 5, 10, 20, 40 and 70%; 5 to 70% were all close.

**Rivals (our own code, same final estimator and same number of tests for all).** random; case-control balanced over RNA; extreme survival residuals, one wave and waves; influence rule, one wave and waves
(idea of Chen and Lumley 2020, Shepherd 2023); stratum design that minimizes the variance (idea of Lotspeich 2024, adapted by us to survival, 8 strata).
Published papers use other estimators too (raking, weighting). Those are not run here. So this compares choosing rules, not whole published packages.
Reported, not in the pass rule: `fixed_waves` (our variance rule that takes the TCGA RNA odds as exactly right) and `no_doubt` (ours without the 20%).

**Patients.** TCGA glioblastoma patients with array RNA and no RNA-seq, so none is in the 504 source patients. Sorted by ID; odd ones use the U133 machine (78), even ones the Agilent machine (77). Loss = GISTIC -2.
The patient list was compared with the RNA-seq list of the source study: one shared patient (TCGA-14-0871) was removed, none is left.
Only counts and RNA range were looked at. TCGA array data were used by Track A for other questions.
**Test.** `src/integration_rna_choice_test.py test`: log HR 0, 0.3, 0.6, 1.0, 1.3; 200 survival draws per cell; error averaged over 20 and 40 tests; seeds from 8_940_000_000. One run.

**PASS needs all:** (1) mean error over both machines below every rival, 95% intervals above 0; (2) at least 5% below the best rival; (3) on each machine not above that best rival; (4) null bias at most 0.05.
**Secondary:** below `fixed_waves` with a 95% interval above 0. If not, planning for RNA quality is not shown to help.

**Weak points known now.** Same consortium as the source, so this is a new machine and new patients, not a new hospital. Small groups: 40 tests are half of a group. The intervals cover survival draws only.
Practice (best rival = residuals, `output/` files local): clear gain in GLASS; without the 20% doubt no clear gain in CPTAC.

**Novelty: small and not settled.** Choosing patients to minimize the variance, in waves, is published (Tao 2020, Lotspeich 2024). Lotspeich 2024 names censored outcomes as future work.
Not found in 6 searches (abstracts, one full text): this for survival, patient by patient, with RNA quality carried over from another lab and distrusted. A full search is still needed.
