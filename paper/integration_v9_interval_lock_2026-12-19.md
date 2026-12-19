# Integration v9 lock: interval-validity claim (2026-12-19)

Why reframed: v4-v8 RMSE gains saturated (v8 fresh test tied naive-majority 0.1598 vs 0.1607,
output/integration_v8_test_2026-12-19.json). The distinct property left is a VALID 95% interval when labels are
misclassified AND early progression is falsely called (PsP). This test checks that claim. Locked before any run.

Method (unchanged, no tuning): multi-caller latent-class likelihood with PsP (no shared term, src/integration_qba_multi.py),
profile-LR interval with rule (1.05, 1.0) (src/integration_qba_learn.py interval). Point = v8 blend.

Data: fresh synthetic only (all real patients with all callers were used in v8). New seed block 3_150_000_001 + cell.
Callers set from the real label check (output/integration_label_error_check_2026-12-19.json):
(Se, Sp) = ABSOLUTE-like (0.95, 0.95), GISTIC-like (0.92, 0.83), ASCAT2-like (0.94, 0.90). Prevalence 0.5.
Covariates: 1 normal (effect 0.2), 1 binary MGMT-like (p 0.4, effect -0.4), 1 normal (effect -0.2).
Cells: beta {0, 0.4, 0.7} x p_fp {0, 0.10, 0.20} at n 150 / 110 events (9 cells) + beta {0, 0.4, 0.7} at n 300 /
220 events, p_fp 0.10 (3 cells). 200 reps each. Every method is given the true p_fp where it accepts one.

Rivals and their intervals: naive majority Cox (Wald); MC-SIMEX majority (Se 0.95, Sp 0.90; Wald from SIMEX
variance); Larsen-style latent class (same likelihood, p_fp = 0; plain profile-LR 95% interval).

PASS needs all:
1. Ours: mean coverage 0.93-0.97 and minimum cell coverage >= 0.90.
2. Each rival: minimum cell coverage < 0.90 (fails somewhere ours holds).
3. Ours median interval width <= 2.0 x naive median width.
4. Ours mean cell RMSE <= 1.05 x the best rival (no real loss in accuracy).
5. No |est| > 3.
Coverage counts a hit if lo <= beta + 0.01 and hi >= beta - 0.01 (same as all earlier tests).

Limits: synthetic outcome and labels; callers independent given truth (real shared errors not modelled);
true p_fp given; the claim is validity, not lower RMSE.
