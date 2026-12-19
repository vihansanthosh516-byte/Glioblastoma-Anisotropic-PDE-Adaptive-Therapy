# Integration v10 lock: single-caller test with per-effect-size rules (2026-12-19)

Why: the exact-limit ceiling (output/integration_bias_ceiling_2026-12-19.json) shows naive wins at small effects
for any correction, and correction wins only at large effects with enough events. Rules below are set from that
math, before any v10 data exist.

Method (no tuning): single-label latent likelihood with PsP (integration_qba_learn.one curves), v7d adaptive blend
(design output/integration_v7d_design.json: v4 point, c 0.25, h 0.5, MC-SIMEX weight 0.2, k 1, q = 2 - Se - Sp).
Interval: profile-LR rule (1.05, 1.0).

Data: fresh synthetic. ONE caller, GISTIC-like (Se 0.92, Sp 0.83, measured on real TCGA labels,
output/integration_label_error_check_2026-12-19.json). Prevalence 0.5, n 300, 220 events (fixed by censoring).
Covariates: normal (0.2), binary MGMT-like p 0.4 (-0.4), normal (-0.2). Cells: beta {0, 0.2, 0.4, 0.7} x p_fp {0, 0.10}.
200 reps. Seed 3_300_000_001 + cell index. Run once. All methods get the true Se, Sp, p_fp where they accept them.

Rivals: naive Cox; MC-SIMEX with TRUE Se/Sp; regression calibration (rc); logF(2,2) penalised.

PASS needs all:
1. Small effects (beta 0, 0.2): ours RMSE <= 1.02 x naive (averaged over those cells).
2. Middle effect (beta 0.4): ours RMSE <= 1.02 x naive.
3. Large effect (beta 0.7): ours RMSE <= 0.90 x naive.
4. Ours mean RMSE over all cells <= each of MC-SIMEX, rc, logF22.
5. Coverage mean 0.93-0.97, min >= 0.90.
6. No |est| > 3.

Limits: synthetic; true error rates given; one caller; the claim is "never worse than naive, clearly better at large
effects", not a uniform win.
