# Track C: locked test against published dosing methods, rules (2026-12-22)

SIMULATION only. No clinical claim. Written and pushed BEFORE the test. The test runs once: `py -3.14 src/231_trackc_published_rivals_test.py`.
Models and planner settings are frozen in `output/trackc_published_rivals_test_2026-12-22/lock.json` (sha256).

## Question
On new simulated worlds, does our scan-based controller score higher than every rebuilt published method?
The user changed the Track C goal to this question on 2026-12-22. A new method is NOT claimed
(`paper/trackc_branch_policy_prior_art_2026-12-22.md`).

## Worlds and patients
- 77 new worlds: all controlled worlds in `output/trackc_stage2_D_negative_controls_mixture_drift_q_new/controlled_worlds.csv`.
  They were drawn with a fresh seed from the same assumed family, and were never used for training or for choosing models.
- Seed 20261985 (development block). The sealed Stage 3 block is not used.
- Per world: 600 patients to choose the fixed schedule and the scan rule; 1,500 other patients for the score; 150 others for the planner.
- All methods get the same patients and scan noise. The planner is compared with our controller on its own 150 patients.

## Score
min(baseline-endpoint time, RANO-like time, 730 d) minus 5 d per course. The 5 d cost is ASSUMED.

## Rivals (8)
| Name | Source |
|---|---|
| gallagher | Tumor-size-only actor-critic with memory, PMC11148552; the better of two learning rates on practice |
| partial | Partial-cycle PPO with memory, PMC13336478 |
| robust | GRU-PPO with an adversary, arXiv 2610.22336 |
| history | The same without the adversary |
| ppo | Our earlier PPO rival (script 226) |
| pomcp | Monte Carlo belief planner after arXiv 2401.03972; 8,000 simulations per decision |
| best_fixed | Best fixed schedule, chosen inside each test world |
| best_rule | Best scan rule, chosen inside each test world |

These are our rebuilds in our simulator, not the authors' code. They were trained on the same practice worlds as our controller.

## Primary rule
Difference = our score minus the rival score, averaged in each world. PASS needs the lower Bonferroni bound (0.025/8, one-sided,
t interval across the 77 worlds) above 0 for EVERY one of the 8 rivals. If one rival misses, the test FAILS. No rule changes after the run.

## Also reported, no pass or fail
Mean, 95% CI and number of worlds above 0 for each rival; the same differences with a cost of 0, 2 and 10 d per course
(policies are not retrained for those costs); RANO-like time and courses per arm.

## What practice showed (12 held-out practice worlds, simulated)
1,000 patients per world, final version of our controller (`output/trackc_published_rivals_dev/dev_v3.json`, local): our lead was
+1.47 d over gallagher, +1.36 d partial, +0.55 d robust, +0.90 d history, +1.61 d ppo. Estimated power is 0.94 or more for each of
these five rivals, if the practice gaps hold. We chose this version over our previous one on the same patients (+0.23 d), so these
leads can be slightly too high. Against the planner, only an earlier version was compared (+2.35 d, se 0.51).

## Weak points, known now
- Expected gains over learned rivals are about 0.5 to 1.6 days. That is very small in practice, even if the test passes.
- The score depends on the assumed 5 d cost. In script 227 our earlier version lost to the best fixed schedule in 2 of 7 worlds at 0 d.
- Test worlds come from the same assumed family as the practice worlds. This does not show that it works in another family or in patients.
- Our controller had more model selection than the rivals: several network and tree versions, against one or two settings per rival.
  It also trained on more simulated decisions than some rivals. The robust rival was flat after about 700 of 3,000 updates.
- Not rebuilt: temozolomide Q-learning (Zade et al. 2020, PMID 32311510) and temozolomide tree search (Houy and Le Grand 2018, PMC6019254).
  So the claim is "every method we rebuilt", not "all methods".
- Earlier history: the script 225 controller test missed its rule. Script 227 passed P1, P2 and S2 but failed S1.
