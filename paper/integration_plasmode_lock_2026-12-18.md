# Integration v3 real-data check (plasmode) — LOCK, 2026-12-18

Written before any plasmode result exists. v3 design is frozen (output/integration_learn_design.json).

## Why plasmode
A plain real-data run (n=104) cannot tell right from wrong: the true HR is unknown.
Plasmode keeps the REAL patients and the REAL label errors, and simulates only the outcome,
so the true HR is known.

## Real parts (TCGA-GBM, Track C main cohort, complete cases with ASCAT3 and GISTIC labels)
- True label X = ASCAT3 CDKN2A call (Track C reference caller).
- Noisy label W = GISTIC call for the same patient. Real disagreement, not simulated.
  Label-only crosstab in the main cohort (n=140 with both): se 69/77 = 0.896, sp 53/63 = 0.841.
- Covariates z = real age (standardised), MGMT, KPS>=80.
- Baseline hazard: exponential with the real PFI median (weeks); covariate log HRs from a real
  Cox fit of PFI on z only (X not in that fit). Event count fixed at the real PFI event count.

## Simulated parts
- Outcome times with log HR beta for X in {0, 0.2, 0.4, 0.7}.
- False early progression p_fp in {0, 0.10}, onset shares = BASE.
- Assumed error rates given to ALL methods: (a) observed (0.896, 0.841) — oracle-ish, computed on
  this cohort; (b) wrong (0.95, 0.95).
- 16 cells x 200 reps. Seed 2_290_000_001 + cell index. Never used before.

## Methods (same data, same assumed rates)
naive Cox on W; logF22; regression calibration (rc); MC-SIMEX; v3.

## Rules (all must hold for PASS) — same as the rivals test
1. v3 mean cell RMSE <= 0.97 x each of naive, MC-SIMEX, rc, logF22.
2. v3 coverage mean in [0.93, 0.97].
3. v3 coverage min >= 0.90.
4. No v3 estimate with |log HR| > 3.

## Honest limits, stated now
- Outcomes are simulated. Only labels and covariates are real.
- GISTIC errors vs ASCAT3 may depend on covariates; v3 assumes they do not. That is the test.
- ASCAT3 is a reference, not ground truth.
- Fail => do not push; learn under the learn-loop workflow with new seeds.
