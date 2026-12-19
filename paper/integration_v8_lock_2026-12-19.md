# Integration v8 fresh test lock (2026-12-19)

Method v8: multi-caller latent-class QBA with PsP (no shared term), v4 point prior (0.35, 0.6, 1.0, 0.0),
blended: e = 0.8*(nv + lam*(corr-nv)) + 0.2*MC-SIMEX, lam = D^2/(D^2 + 0.25*s^2)
(output/integration_v8_design.json, learned only on the spent multi test). Interval: multi-caller LR interval (1.05, 1.0).

Fresh data: TCGA patients OUTSIDE the main cohort (never used in any Integration test), with non-missing
lab_ascat3 (truth), lab_absolute, lab_gistic, lab_ascat2 and age. Real labels + real age only. No real outcome
column is read: outcome is simulated (exponential, age effect fixed 0.2 per SD, events fixed at 75% of n by
censoring at the order statistic).

Cells (fixed grid): beta {0, 0.2, 0.4, 0.7} x p_fp {0, 0.10}; 200 reps; seed 3_010_000_001 + cell index. Run once.
Rivals: naive majority Cox, MC-SIMEX majority (Se 0.95, Sp 0.90), Larsen-style latent class (MLE, no PsP).

PASS needs all: (1) mean cell RMSE <= 0.97 x each rival; (2) big-effect bin (beta >= 0.4) RMSE <= naive;
(3) interval coverage mean 0.93-0.97, min >= 0.90; (4) no |est| > 3.

Limits: outcome simulated; age the only covariate; MC-SIMEX Se/Sp fixed (not true rates); single fit start.
