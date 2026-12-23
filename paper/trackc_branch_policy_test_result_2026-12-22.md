# Track C: branch-trained scan policy, locked test result (2026-12-22)

SIMULATION only. No clinical claim. One run of src/227_trackc_branch_policy_test.py under the rules pushed in commit 6531fa4
(paper/trackc_branch_policy_test_plan_2026-12-22.md). Models match lock.json. All numbers: output/trackc_branch_policy_test_2026-12-22/results.json.

## Verdicts
| Rule | Result | Verdict |
|---|---|---|
| P1 against best fixed schedule | median +7.5 d, 7/7 | PASS |
| P2 against best scan rule | median +4.7 d, 7/7 | PASS |
| S1 script 225 score (RANO time only), same fixed schedule | median +6.4 d, 4/7 (needed 5) | **FAIL** |
| S2 against our PPO rival | median +0.5 d, 6/7 (needed 5) | PASS, very small gain |
| S3 RANO time against the schedule chosen for RANO time | median -9.7 d, 0/7 | worse (reported only) |

## By world: mean difference in days (95% CI); P1 and P2 also show the Bonferroni lower bound
| World | P1 fixed | P2 rule | S2 PPO | S1 RANO time | P1 with 0 d per course | P1 with 2 d per course |
|---|---|---|---|---|---|---|
| 119 | +6.0 (+5.3 to +6.6), +5.0 | +4.7 (+4.1 to +5.4), +3.8 | +0.5 (+0.1 to +0.9) | +7.8 (+6.3 to +9.2) | +2.5 (+1.7 to +3.4) | +3.9 (+3.1 to +4.7) |
| 217 | +7.6 (+6.8 to +8.5), +6.4 | +3.7 (+2.9 to +4.5), +2.6 | +0.8 (+0.4 to +1.2) | -3.3 (-4.9 to -1.7) | -4.6 (-5.6 to -3.5) | +0.3 (-0.7 to +1.3) |
| 306 | +8.6 (+7.8 to +9.4), +7.5 | +4.1 (+3.4 to +4.8), +3.1 | +1.2 (+0.8 to +1.5) | -1.1 (-2.5 to +0.3) | -2.5 (-3.5 to -1.5) | +1.9 (+1.0 to +2.8) |
| 307 | +3.9 (+3.3 to +4.5), +3.1 | +6.5 (+5.5 to +7.5), +5.1 | +0.5 (-0.1 to +1.1) | +6.4 (+5.2 to +7.7) | +4.7 (+3.9 to +5.4) | +4.4 (+3.7 to +5.1) |
| 366 | +7.5 (+6.6 to +8.3), +6.3 | +5.3 (+4.5 to +6.0), +4.2 | +0.4 (+0.0 to +0.9) | +8.0 (+6.5 to +9.6) | +4.2 (+3.1 to +5.2) | +5.5 (+4.5 to +6.4) |
| 448 | +7.8 (+7.2 to +8.4), +7.0 | +6.7 (+5.9 to +7.5), +5.6 | +0.7 (+0.3 to +1.2) | +0.7 (-0.3 to +1.7) | +3.0 (+2.3 to +3.7) | +4.9 (+4.3 to +5.5) |
| 471 | +5.1 (+4.5 to +5.7), +4.3 | +2.9 (+2.4 to +3.4), +2.2 | +0.2 (+0.0 to +0.4) | +11.9 (+10.7 to +13.0) | +8.0 (+7.2 to +8.7) | +6.8 (+6.2 to +7.5) |

## S4: particle-filter rules (400 patients per world, primary score)
| Arm | Median difference (d) | Worlds with CI above 0 |
|---|---|---|
| filtered_threshold_pilot2 | +21.1 | 7/7 |
| pf_wide_containment | +20.8 | 7/7 |
| pf_tail_trigger_candidate | +21.0 | 7/7 |
| pf_holiday_containment | +12.0 | 7/7 |

## S5: older belief controllers on the 140 spent script 225 patients (descriptive, pooled)
| Arm | Difference (d, 95% CI) |
|---|---|
| loo_dependence_aware_mpc | +8.6 (+2.9 to +14.3) |
| loo_conditional_independence_mpc | +8.9 (+3.8 to +14.1) |
| no_signal_mpc | +9.1 (+3.9 to +14.4) |
| finite_set_minimax_mpc | +10.1 (+2.7 to +17.5) |
| finite_set_d0_minimax_mpc | +12.4 (+4.6 to +20.2) |
| finite_set_minimax_no_signal_mpc | +10.8 (+5.7 to +16.0) |

The older arms count course cost separately for each endpoint; the new policy pays for all courses to the cutoff.

## Weakest points
- The win depends on the ASSUMED cost of 5 d per course. With no cost, the policy is worse than the best fixed schedule in worlds
  217 and 306 (CI below 0). That schedule was chosen for the 5 d score, and the policy was not retrained.
- S1 failed. The policy does not reliably lengthen RANO time. Against a schedule chosen for RANO time it is worse in all 7 worlds.
- The gain over PPO is about half a day. It is a statistical pass, not an important practical difference. One PPO setup, one
  training run and 300 updates were used; a better tuned rival could close the gap.
- Training and test worlds come from the same assumed family. Seeds come from the development block, not the sealed Stage 3 block.
- The script 225 test of the older controller did not meet its rule. This result does not change that.
- The method core is NOT new (paper/trackc_branch_policy_prior_art_2026-12-22.md).
- The 128-setting particle-filter grid was not rerun at large n.
