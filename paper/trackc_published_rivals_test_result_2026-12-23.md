# Track C: locked test against published dosing methods, result (2026-12-23)

**SIMULATION only. PRIMARY RULE PASSED: our controller scored higher than all 8 rivals.** Leads are small: 0.8 to 2.9 days over the
five trained rivals and the planner, 6.7 to 8.1 days over the simple rules. No clinical claim. No claim of a new method
(`paper/trackc_branch_policy_prior_art_2026-12-22.md`).

Rules were pushed before the run (commit 16c7727, `paper/trackc_published_rivals_test_plan_2026-12-22.md`). One run, 77 new worlds,
seed 20261985, 1,500 patients per world (150 for the planner). Data: `output/trackc_published_rivals_test_2026-12-22/results.json`.

Score = min(baseline-endpoint time, RANO-like time, 730 d) minus an ASSUMED 5 d per course. Numbers are our score minus the rival score, in days.

| Rival (our rebuild) | Mean lead | 95% CI | Bonferroni lower bound (must be > 0) | Worlds above 0 |
|---|---|---|---|---|
| robust | 0.80 | 0.45 to 1.14 | 0.31 | 59/77 |
| history | 1.23 | 0.71 to 1.74 | 0.50 | 56/77 |
| partial | 1.94 | 1.30 to 2.58 | 1.03 | 71/77 |
| gallagher | 1.95 | 1.30 to 2.60 | 1.03 | 57/77 |
| ppo | 2.16 | 1.53 to 2.80 | 1.26 | 74/77 |
| pomcp | 2.93 | 2.54 to 3.32 | 2.37 | 76/77 |
| best_rule | 6.67 | 5.76 to 7.58 | 5.39 | 74/77 |
| best_fixed | 8.09 | 7.07 to 9.11 | 6.65 | 74/77 |

Checks after the run: a separate script recomputed all bounds from the 77 saved worlds and got the same values; world list, model
hashes and lock match; the lead equals the difference of the two arm scores in every world.

## Weak points
- The leads over learned methods are about 1 to 3 days on a mean score of 139.7 d. That is very small in practice.
- "robust" is the closest rival: we lost to it in 18 of 77 worlds.
- The score depends on the assumed 5 d cost. With 10 d per course (policies not retrained), the lead over gallagher is 0.92 d, its
  Bonferroni bound is below 0 (-0.37), and we are ahead in only 33 of 77 worlds. All other rivals stay above 0 at 0, 2 and 10 d.
- The worlds come from the same assumed family as the practice worlds. Nothing here shows it works in another family or in patients.
- Our controller had more model selection and, against some rivals, more training decisions.
- The rivals are our rebuilds, not the authors' code. Temozolomide Q-learning (Zade et al. 2020) and temozolomide tree search
  (Houy and Le Grand 2018) were not rebuilt. The claim is "every method we rebuilt", not "all published methods".
- Earlier tests: script 225 missed its rule; script 227 passed P1, P2 and S2 but failed S1 (RANO time only).

Do not rerun or retune on seed 20261985 or on these 77 worlds.
