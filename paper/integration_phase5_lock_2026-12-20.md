# Phase 5 lock — PBA interval validity under estimated Se/Sp, PsP and misspecification (2026-12-20)

Locked before the run. Fix plan: `paper/FIX_PLAN_2026-12-20.md`. Design evidence (design seeds only):
`output/integration_phase4_design.json`, `output/integration_phase4_cover.json`.

## Claim tested
Interval only. No point-estimate claim: on design data no point estimator was clearly best
(MC-SIMEX best in misspecified cells 0.2215, v10 blend best in correct cells 0.2092; `integration_phase4_design.json`).

## Method (frozen)
Profile-likelihood 95% interval (c = 1.0, no prior) of the latent-label PH model with PsP term, marginalised over
K = 4 posterior Se/Sp draws from a gold-standard validation sample (n_val 100, Beta(1,1) priors), log-mean-exp of
the K profile curves (`integration_qba_gen3.pba_fine`), exact interpolated roots, no slack
(`integration_qba_harness.exact_interval`, `coverage`).

## Rivals (Wald 95%)
MC-SIMEX (posterior-mean Se/Sp), rc, logF22. All get the same posterior-mean Se/Sp and assumed p_fp.
Known limit: rc and logF22 are our own code; no outside package rival (no R/Stan on this PC).

## Data
Fresh synthetic, generator `src/integration_qba_gen3.py`, cells and specs exactly as `src/integration_qba_phase4.py`
(beta {-0.7,-0.4,0,0.2,0.4,0.6,0.8,1.0} x spec {correct, misspec}); Se 0.92, Sp 0.83 (assumed values, not
measured accuracy); n 300, at most 220 events, 20% dropout. REPS 150 per cell. Seed base 7_300_000_000 (never used).
Script: `src/integration_qba_phase5_test.py`.

## Pass rules (all must hold)
1. Ours: coverage mean in [0.93, 0.97] in the correct spec AND in the misspec spec (8 cells each).
2. Ours: every cell coverage >= 0.88. (Reason: 150 reps gives a per-cell SE of about 0.018; the lowest of 16
   cells at a true 0.94 is expected near 0.90.)
3. Each rival is NOT valid by the same standard: for each of MC-SIMEX, rc, logF22, at least one of
   (spec mean < 0.93 in either spec) or (some cell < 0.88) holds.
4. Ours: no failed interval in more than 1% of reps.

## Weakest points (stated now)
- Design margins are small (ours 0.936 vs logF22 0.926). Rule 3 may fail on logF22.
- Ours is wider (median 0.97 vs logF22 0.87). Validity is bought with width.
- Synthetic only; Se/Sp values are assumed.
On FAIL: keep the result local, log it, use these seeds as design data, do not retune on them.
