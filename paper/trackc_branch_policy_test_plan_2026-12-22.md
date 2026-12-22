# Track C: branch-trained scan policy, locked test rules (2026-12-22)

SIMULATION only. Written and pushed before any outcome of this policy on the 7 primary worlds was seen.
Test: src/227_trackc_branch_policy_test.py. Training: src/226_trackc_branch_policy_dev.py. Method: src/trackc_branch_policy.py.

## Why a new controller and a new test
Script 225 tested the older belief-based controller (20 patients per world). It did NOT meet its pass rule. The full record is kept
locally. Found after that run:
- The controller and the fixed schedules were tuned for time minus 5 d per course, but the pass rule scored RANO time only.
- 20 patients gave interval half-widths of about 18 to 33 d. The oracle headroom was 15.8 d. A pass was close to impossible.
- The controller's internal model had no drift. The added signal gave no visible gain.
This is a NEW controller and a NEW primary score. It does not turn the script 225 result into a pass.

## Method (frozen)
A decision at each scan (every 84 d): 0, 1, 2 or 3 courses in the next 3 cycles. In training, every action is simulated from
the same latent state with the same noise, then the already learned later stages are followed. Gradient-boosted trees learn
the paired gain from observable data only: readings, noise sd, courses given, past actions. Stages are learned last to first,
2 rounds. Trained on the 61 controlled worlds that are not primary. World parameters are never given to the policy.

## Test (fixed now)
- Worlds 119, 217, 306, 307, 366, 448, 471. Fresh patients, seed base 20262085: 1,000 to choose comparators, 4,000 to score,
  400 for particle-filter arms. Budget 12 courses, treatment stops after two positive scans, horizon scored 730 d.
- Primary score (utility): min(baseline-endpoint time, RANO-like time, 730 d) minus 5 d per course. This is the score that script 211
  already used to choose schedules. The 5 d value is ASSUMED.
- Comparators are chosen INSIDE each test world on separate patients (an advantage for them).

Rules:
- P1: policy minus best of the fixed-schedule family. PASS if the Bonferroni 95% lower bound is above 0 in all 7 worlds.
- P2: policy minus best scan rule (script 194 catalog plus the raw on/off grid of script 211). Same rule, all 7 worlds.
- S1: the script 225 score (RANO time only) against the same best fixed schedule; script 225 rule: 95% CI above 0 in >= 5 of 7 and median > 0.
- S2: against our PPO deep reinforcement learning rival (same worlds, inputs and actions; 300 updates). Same >= 5 of 7 rule.
  Only a pass of S2 allows the words "better than deep reinforcement learning".
- S3 (reported): RANO time against the fixed schedule chosen for RANO time. S4 (reported): 4 particle-filter rules, 400 patients.
- S5 (reported): the policy on the 20 evaluation patients per world of script 225, paired with every older arm, including the
  belief MPC arms. Those patients are spent and few, so this is descriptive.
- Penalty 0, 2 and 10 d per course are reported. The policy is not retrained for them.
The test runs once. No retune on these worlds. A FAIL is reported and stays local.

## Practice evidence (12 held-out practice worlds, 1,000 patients each)
Policy trained on 49 worlds: above best fixed 12/12 (median +5.5 d), above best rule 12/12 (+4.6 d)
(output/trackc_branch_policy_dev/dev_robust5_big.json). Against PPO the scores are close, about 0.6 d apart
(dev_ppo300.json). S2 may fail.

## Weakest points
- Simulation only, assumed world family; training and test worlds come from the same family. No clinical claim.
- The seeds come from the development block. This is a locked test on fresh patients, not the sealed Stage 3 test.
- The 7 worlds were used before (scripts 194, 225), but not to design or tune this policy.
- Gains are small (a few days). The 128-setting particle-filter grid is not rerun at large n.
- Novelty is not established. Deep reinforcement learning for adaptive therapy is published (PMC11148552), and so is
  reinforcement learning for temozolomide in glioblastoma (Zade et al.). Only search snippets were read, not a full review.

## Locked files
sha256 of the two frozen models: output/trackc_branch_policy_test_2026-12-22/lock.json. The run stops if a model does not match.
