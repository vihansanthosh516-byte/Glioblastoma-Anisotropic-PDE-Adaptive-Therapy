# Track C write-up: controller vs rebuilt published dosing methods (2026-12-26)

**SIMULATION only. No patients. No clinical claim. No claim of a new method.**

## Verdict
**A small win, in simulation only.** Our frozen controller beat all 10 rebuilt published methods on 149 new simulated worlds under a pre-registered rule.
- Mean score 137.8 d, against 137.0 d for the closest rival (robust).
- This was the third locked test. The first passed, the second failed, this one passed.
- The win holds for assumed course costs of 0, 2 and 5 d. It fails at 10 d.
- Limits are listed below and must travel with the result.

*Corrected 2027-01-02: softer verdict, medians, all three tests in full, and the screening deviation. No run was repeated and no result changed.*

## Goal
Beat the strongest published treatment-scheduling methods. We rebuilt each method and tuned it fairly in our simulator. The test is locked and uses new worlds.

## Setup
- Simulator: Track C ODE model, "mixture_drift_q" world family. Each world is a set of virtual patients.
- Score = min(baseline-endpoint time, RANO-like time, 730 d) minus an ASSUMED 5 d per treatment course.
- Our controller: T5v3 (boosted trees). It has been frozen since test 234.
- Rivals (our rebuilds, not the authors' code): gallagher, partial, robust, history (GRU-PPO), ppo, zade (Q-learning),
  houy (Algorithm H), pomcp (tree search), best_fixed, best_rule.
- PRIMARY rule: the Bonferroni lower bound (one-sided, 0.025/number of rivals, t-test across worlds) must be > 0 against EVERY rival.
- Rules were pushed before each run. Each test ran once on worlds that no earlier step used.

## All locked tests

| Test | Worlds | Rivals | Result | Closest rival (mean lead, bound) |
|---|---|---|---|---|
| 231 | 77 | 8 | PASS | robust (+0.80 d, bound +0.31) |
| 234 | 70 | 10 | FAIL | history (+0.37 d, bound -0.02) |
| 236 | 149 | 10 | **PASS** | robust (+0.74 d, bound +0.44) |

Test 234 is a fail: against history the lower bound was -0.019 (mean +0.37 d, 49 of 70 worlds). It passed against the other nine rivals.
Its raw results were missing from the repo and were recovered from the author's PC on 2027-01-02
(`output/trackc_tmz_rivals_test_2026-12-23/results.json`). A recount from the per-world values of all three result files gives the same
verdicts: pass, fail, pass. The controller was the same in 234 and 236; 236 used more worlds.

Earlier development tests: script 225 missed its rule. Script 227 passed three rules but failed one (S1).
Three later attempts to improve the controller (ih1, ih2, it1) did not beat T5v3 on practice worlds, so T5v3 stayed.

## Test 236 (main result, 149 new worlds)
Lead = our score minus the rival score, in days. Source: `output/trackc_large_rivals_test_2026-12-26/results.json`.

| Rival | Mean lead (d) | Median lead (d) | 95% CI of mean | Bonferroni lower bound | Worlds we win |
|---|---|---|---|---|---|
| robust | 0.74 | 0.25 | 0.53 to 0.94 | 0.44 | 109/149 |
| history (GRU-PPO) | 0.99 | 0.17 | 0.64 to 1.34 | 0.49 | 98/149 |
| partial | 1.53 | 0.58 | 1.15 to 1.92 | 0.98 | 129/149 |
| gallagher | 1.68 | 0.79 | 1.26 to 2.11 | 1.07 | 106/149 |
| ppo | 1.78 | 0.83 | 1.38 to 2.18 | 1.20 | 139/149 |
| pomcp | 2.65 | 2.31 | 2.36 to 2.94 | 2.24 | 141/149 |
| best_rule | 6.14 | 5.51 | 5.54 to 6.74 | 5.27 | 147/149 |
| best_fixed | 7.82 | 7.80 | 7.17 to 8.47 | 6.89 | 147/149 |
| houy | 8.70 | 8.76 | 7.92 to 9.48 | 7.57 | 147/149 |
| zade | 13.68 | 11.90 | 12.89 to 14.48 | 12.54 | 149/149 |

The means are pulled up by a minority of worlds. In the typical (median) world the lead over the two closest rivals is a quarter of a day or less.

Averages over the 149 worlds (same file, `arms`):

| Method | Score (d) | RANO-like time (d) | Courses |
|---|---|---|---|
| **ours** | 137.8 | 268.2 | 4.25 |
| robust | 137.0 | 266.2 | 4.20 |
| history | 136.8 | 265.0 | 4.29 |
| partial | 136.2 | 264.9 | 4.38 |
| gallagher | 136.1 | 262.7 | 3.99 |
| best_fixed | 130.0 | 263.0 | 4.56 |

## Cost check (post hoc, same 149 worlds, `src/236b_trackc_cost_check.py`)

| Assumed cost per course | Beats all 10? | Weakest rival (mean, bound) |
|---|---|---|
| 0 d | yes | pomcp (0.53, 0.10) |
| 2 d | yes | history (0.87, 0.43) |
| 5 d (primary) | yes | robust (0.74, 0.44) |
| 10 d | **no** | gallagher (0.40, -0.47) |

Test 231 found the same 10 d weakness against gallagher (`paper/trackc_published_rivals_test_result_2026-12-23.md`).

## Deviation: worlds were screened against a real trial
On 2026-11-06 we wrote that Track C "will not filter worlds to match the RTOG PFS interval"
(`paper/trackc_rtog0525_calibration_correction_2026-11-06.md`). The December work did filter them.
The December plan (`paper/trackc_calibration_drift_plan_2026-12-20.md`) did not mention that rule or amend it.

What was done for test 236, per world set (`output/trackc_stage2_C_calibration_mixture_drift_q_new3/`, `..._new4/` and the matching
`trackc_stage2_D_negative_controls_...` folders, recovered 2027-01-02):

| Set | Worlds drawn | Median in 143 to 186 d (RTOG 0525) | Also pass both trial hazard-ratio checks |
|---|---|---|---|
| new3 | 500 | 117 | 73 |
| new4 | 500 | 130 | 76 |
| Total | 1,000 | 247 | **149** |

What it means:
- All methods faced the same worlds, and the screen used no score of any method. So the comparison between methods stands for these worlds.
- The result applies only to worlds that pass this screen. We did not test the other worlds.
- The screen does not make the worlds realistic. The simulator has a different time zero, progression rule and scan timing from the trial, and no deaths.
  Its time to progression must not be called PFS or "calibrated to RTOG 0525".
- The worlds of tests 231 and 234 came through the same screening steps.

## Weak points (read these with the result)
- All worlds are simulated. They come from the same assumed world family as the practice worlds.
- The mean leads over the learned rivals robust, history and ppo are 0.7 to 1.8 days on a 730 d cap. The median leads are 0.2 to 0.8 days. This is very small in practice.
- The 5 d cost per course is assumed. The win fails at 10 d against gallagher, where the median lead is negative (-0.70 d).
- Test 234 failed with the same controller. Test 236 was a larger, pre-registered retest on new worlds.
  Both tests must be reported. With 3 locked tests, 2 passed.
- The rivals are our rebuilds. The claim is "every method we rebuilt", not "all published methods".
- Our controller had more model selection than some rivals.

## Figures
Drawn by `src/trackC_final_figures.py` from the saved results of tests 231, 234 and 236. The script first recounts every stored mean,
interval, bound and verdict, and stops if one differs. No simulation is run. PNG (300 dpi), PDF and SVG are in `output/trackC_figures/`.
All figures show simulated patients only.

![Figure 1](../output/trackC_figures/fig1_lead_over_rivals.png)

**Figure 1. The controller leads every rebuilt method, by little against the closest ones.** (a) Locked test 236, 149 simulated worlds. Lead is our
score minus the rival score; score is time to modelled progression (capped at 730 d) minus an assumed 5 d per course. Filled circles, mean with 95% CI;
open diamonds, median world. Worlds, number in which our controller scored higher. (b) The closest rival in each of the three locked tests
(231, 234 and 236). Bars end at the one-sided Bonferroni lower bound; a test passes only if this bound is above 0 for every rival.
Test 1 had 8 rivals, tests 2 and 3 had 10. Rivals are our rebuilds, not the authors' code.

![Figure 2](../output/trackC_figures/fig2_spread_across_worlds.png)

**Figure 2. Most worlds show a small lead over the closest rivals, and a few show a large one.** Each dot is one of the 149 worlds of test 236.
Box, middle half; thick line, median; whiskers, 5th to 95th percentile. Dots are spread vertically only so they can be seen.

![Figure 3](../output/trackC_figures/fig3_cost_check.png)

**Figure 3. The win depends on the assumed cost of a course.** Post hoc check on the same 149 worlds, for the rivals that are closest at 5, 2, 10 and 0 d (left to right).
Bars end at the Bonferroni lower bound (10 rivals). Filled, bound above 0; open, not. At 10 d per course the lead over the Gallagher method is not secure.
The controller was trained at 5 d.

![Figure 4](../output/trackC_figures/fig4_courses_vs_time.png)

**Figure 4. The controller holds off modelled progression slightly longer with a similar number of courses.** Means over the 149 worlds of test 236.
Time is the RANO-like time, before any course cost. The vertical axis starts at 258 d, so gaps look larger than they are: 268.2 d for our controller
against 266.2 d for the closest. The tree-search planner is not shown because its courses and times were not saved.

## Seeds (spent; do not reuse)
231: 20261985. 234: 20261975. 236: 20261974. World sets new3/new4: 20261936–20261951, noise 1806001–1807401.
