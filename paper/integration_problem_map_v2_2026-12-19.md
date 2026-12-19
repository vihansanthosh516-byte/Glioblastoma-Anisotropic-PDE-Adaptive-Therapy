# Integration full problem map v2 (2026-12-19)

Scope: every known problem with the Integration method (QBA for misclassified CDKN2A label + false early
progression), from v3 to v9, and one fix for each. Status of each fix: proposed, not done.

## 0. Does synthetic "work"? Only partly.
Synthetic fresh tests: 1 pass, 3 fail.
- PASS: v3 rivals test (output/integration_rivals_test_v3.json).
- FAIL: v4 Part B (tie with MC-SIMEX), multi-caller Part B (tie with naive), v9 interval test (rivals also valid).
Real-label plasmode Part A: PASS for v4 and multi (on the same ~100 main-cohort patients); FAIL for v3; v8 on 276 new
patients tied naive and Larsen (output/integration_v8_test_2026-12-19.json).
So the method is never clearly worse, but it wins clearly only when the label error is large.

## 1. Core problem: too little bias to correct
When labels are good, naive has little bias. Then no correction can beat it by 3%, because the correction adds variance.
Rough size (approximation, not computed here): for a binary label at prevalence 0.5, naive log HR shrinks by about
(Se + Sp - 1). GISTIC alone (0.92, 0.83): about 0.75, so a large bias. Majority of 3 callers: about 0.94, so little bias.
ABSOLUTE alone (0.95, 0.95): about 0.90.
The v8 and v9 tests used the 3-caller majority. That is the case where correction cannot win.
FIX 1: before each lock, compute the exact naive limit with integration_qba_core.cox_limit_misclassified, and a
ceiling of possible RMSE gain. Lock only regimes where the ceiling is above the pass margin. Report this ceiling.
FIX 2: test the realistic clinical case: ONE caller (a clinic has one assay), for example GISTIC-like or panel-like error.
This is where a correction is needed and where it should help.

## 2. Pass rule and score
- P2a "3% below every rival" on mean RMSE ignores the regime. FIX: rule per regime (low/high error) stated in advance.
- P2b Grids with many beta near 0 reward shrinkage (v3 design). FIX: equal bins + big-effect bin rule (done from v7).
- P2c Randomly drawn synthetic settings decide pass/fail (cell resampling: P pass 0.73 rivals, 0.24 v4 B).
  FIX: fixed grids only (done from v8).

## 3. Data
- P3a Outcome is always simulated; no real ground truth. FIX: none possible for RMSE; keep real-outcome analysis as
  exploratory only (output/integration_tcga_v3_2026-12-18.json).
- P3b Real label error is mild with several callers. FIX: see FIX 2; also look for low-purity or FFPE panel calls.
- P3c All real patients with all callers are now used (v8). FIX: new real labels need a new cohort (e.g. CPTAC is spent;
  search GLASS, CGGA, MSK-IMPACT panel calls).
- P3d Small n (~100-276). FIX: pool across cohorts where label rules match.

## 4. Model and architecture
- P4a Callers assumed independent given truth; ASCAT2/ASCAT3/ABSOLUTE share the same SNP-array input, so errors are
  likely correlated. This overstates certainty. FIX: group same-platform callers as one, or add a pairwise
  dependence term with a prior; check on real data (label check shows high ASCAT/ABSOLUTE agreement).
- P4b Shared-artefact term (rho) weakly identified; added nothing. FIX: dropped (done in v8).
- P4c Single start; likelihood can flip to a mirror solution (negated beta). FIX: multi-start + Se+Sp>1 constraint.
- P4d True p_fp given to every method. FIX: misspecified p_fp cells (true 0.2, assumed 0.1) in the next lock.
- P4e Dormant bug: BiasParams built without fp_diff_x / fp_rr_mgmt in 6 files (learn.py:111, rivals.py:140,
  plasmode.py:51, v4_test.py:49, tcga_v3.py:43, blend.py:168). No effect on locked tests (multipliers 1). FIX: pass them.
- P4f Profile curve on 15 coarse points + PCHIP. Checked: error < 0.01. Not a problem.

## 5. Rivals and fairness
- P5a MC-SIMEX gets fixed (0.95, 0.90), not the true rates, and no PsP term. FIX: give it true rates; add a PsP-aware
  rival (e.g. naive with PsP-window censoring).
- P5b rc and logF22 share our likelihood, so they are not independent rivals. FIX: keep, but add an outside rival
  (e.g. Bayesian latent class in a standard package) for the novelty claim.
- P5c Larsen-style is our code with p_fp 0. FIX: acceptable, but say so.

## 6. Process
- P6a Seven versions (v3-v9) designed on spent data: risk of over-fitting the design to past tests.
  FIX: count every test in the report; next lock uses the exact-limit ceiling (FIX 1) instead of more tuning.
- P6b Failures are kept local; repo shows only passes. FIX: a local failure ledger (memory lessons.md has it); the
  write-up must list all 4 synthetic and all plasmode tests.
- P6c Scripts made by copy and sed; hard to audit. FIX: one module with an estimator registry and one test harness.

## Priority
1. FIX 1 + FIX 2 (ceiling check, single-caller regime). This is the only path that can show a clear win.
2. P4a dependence between same-platform callers.
3. P5a fair MC-SIMEX + misspecified p_fp.
4. P4c/P4e code fixes, P6c refactor.
