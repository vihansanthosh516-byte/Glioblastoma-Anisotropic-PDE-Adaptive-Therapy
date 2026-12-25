# Integration: patient choice on REAL survival (rules locked before any survival of these patients was opened, 2026-12-24)

**Main question.** With money for 20 or 40 DNA tests, does our rule for choosing patients get closer to the full answer than choosing at random, on real survival?
The author approved the use of the real TCGA survival of these 155 patients for this one test, with this main question.

**Data.** The 155 TCGA glioblastoma patients with array RNA from `paper/integration_rna_choice_rules_2026-12-23.md` (U133 78, Agilent 77; 87 with CDKN2A loss, GISTIC -2). Overall survival from cBioPortal, study `gbm_tcga`.
Patients without a survival time above 0 or without a status are left out. The 504 source patients give only the link from RNA, age, grade and IDH to loss. Their survival is not used.
**Right answer.** The log HR of CDKN2A loss with ALL true labels, in the same patients, same survival model (age and IDH as covariates). Error = distance to it. It is not the true biological effect.
**Test.** `src/integration_rna_choice_real.py test`: 3,000 random groups of 100 patients; 20 and 40 tests in waves of 5; our rule unchanged from the simulated test (20% doubt). One run.

**PASS needs both:** (1) error of ours below random, 95% interval over patients (infinitesimal jackknife) fully below 0; (2) at least 20% below random.
**Only described, no claim:** all other ways (case-control, residuals, influence, Tao idea, strata, `fixed_waves`, `no_doubt`).

**Strength, checked on SIMULATED survival of the same patients (printed only).**
- First draft rule (beat every rival): held in 17% of 24 data sets. So that question was dropped before lock.
- This rule with 250 groups: 42% of 24 data sets passed; ours was below random in all 24; two random picks were called different in 2 of 24 (8%, aim 5%). The real run has 3,000 groups, so less noise; its strength was not checked.
- A fail can therefore mean too few patients.

**Weak points known now.** One data set, one consortium, one real survival pattern. Beating random is a low bar; most published ways should also do it. The groups overlap. A pass does not make the method new
(core idea: Reinikainen and Karvanen 2016).
