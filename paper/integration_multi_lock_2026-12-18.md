# Integration v6 multi-caller latent-class QBA — LOCK, 2026-12-18

Written before any result. Code: src/integration_qba_multi.py (model), src/integration_qba_multi_test.py (test).

## Method (ours, pre-specified)
Latent true label; 3 callers with own unknown Se/Sp (logit-normal prior, centre 0.9, sd 1); shared-error
term rho (all callers flip together; prior centre 0.05, sd 1); PsP outcome error with assumed p_fp (cell value).
Point = v4 rule (Normal(0, 0.35^2) prior posterior mean on the profile curve); interval = LR cut (1.05, 1.0).

## Rivals (same data)
naive Cox on majority vote; MC-SIMEX on majority vote with assumed (Se, Sp) = (0.95, 0.90);
Larsen-style latent class (3 callers, conditional independence, NO PsP term, MLE).
Report only: ablation without shared term (multi_ci).

## Part A plasmode: real TCGA main cohort, complete cases with ASCAT3, ABSOLUTE, GISTIC, ASCAT2.
Truth X = ASCAT3. Callers = ABSOLUTE, GISTIC, ASCAT2 (real labels). Outcome simulated as in the plasmode lock.
Cells beta {0, 0.2, 0.4, 0.7} x p_fp {0, 0.10} = 8 cells x 200 reps. Seed 2_650_000_001 + cell.
Honest note: these patients and the ABSOLUTE/GISTIC labels were used in earlier single-label checks.
New: the 3-caller combination, ASCAT2 as a caller, and seeds.
## Part B synthetic: n 150, 110 events, callers (Se,Sp) = (0.90,0.85), (0.85,0.90), (0.95,0.80),
prevalence 0.5, p_fp 0.15, beta {0, 0.4, 0.7} x shared artefact rho {0, 0.08} = 6 cells x 200 reps.
Seed 2_770_000_001 + cell.

## Rules (each part)
1. Ours mean cell RMSE <= 0.97 x each of naive-majority, MC-SIMEX-majority, Larsen-style.
2. Ours coverage mean in [0.93, 0.97].  3. Ours coverage min >= 0.90.  4. No |log HR| > 3.
PASS = all rules in both parts. Fail => no push; learn.
