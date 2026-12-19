# Integration v4 fresh test — LOCK, 2026-12-18

Written before any v4 test result exists.

## What failed and what v4 changes
- v3 failed the plasmode check (GISTIC noisy label, n=102): RMSE 0.256 vs naive 0.254. It lost at large effects.
- Lesson: the spike-at-zero prior shrank large effects too hard at n~100.
- v4 search (src/integration_qba_v4_search.py) used ONLY spent sets: train3, spent, v3 test, rivals test, plasmode v3.
  The score is the worst ratio to each rival over two groups (synthetic, real-label plasmode).
- v4 design (output/integration_v4_design.json): point = posterior mean under a Normal(0, 0.35^2) prior on log HR
  (s1=0.35, w=1, no spike); interval = LR cut (1.05, 1.0), the same as v3.
- In-sample worst ratio 0.960 (v3: 1.005). In-sample, so not evidence.

## Fresh test (both parts must pass)
Part A, real-label plasmode, NEW noisy caller: ABSOLUTE (never used as a noisy label here).
- Same as the plasmode lock, but W = ABSOLUTE. Assumed rates (a) observed in this cohort (computed in code, recorded);
  (b) wrong (0.95, 0.95). 16 cells x 200 reps. Seed 2_410_000_001 + cell.
- Note: in the main cohort ABSOLUTE never calls a true deletion absent (se ~1.0), so the errors are one-sided.
Part B, synthetic: 27 new cells from L.settings with seed block 2_530_000_000, 200 reps, seed 2_530_000_001 + cell.

## Rules (for EACH part)
1. v4 mean cell RMSE <= 0.97 x each of naive, MC-SIMEX, rc, logF22.
2. v4 coverage mean in [0.93, 0.97].
3. v4 coverage min >= 0.90.
4. No v4 estimate with |log HR| > 3.
PASS = all rules in both parts.

## Limits stated now
Outcomes are simulated. Margin in-sample is thin (0.96 vs a 0.97 rule). Fail => do not push; learn again.
- Observed ABSOLUTE se = 1.0 in this cohort; capped at 0.995 for all methods (se=1 is degenerate). Recorded in output.
