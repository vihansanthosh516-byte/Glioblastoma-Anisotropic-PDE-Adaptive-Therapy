# Track C write-up: controller vs rebuilt published dosing methods (2026-12-26)

**SIMULATION only. No patients. No clinical claim. No claim of a new method.**

## Verdict
**Good result for the stated goal.** Our frozen controller beat all 10 rebuilt published methods on 149 new simulated worlds under a pre-registered rule. It holds for course costs 0 to 5 d. Limits are listed below and must travel with the result.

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

Earlier development tests: script 225 missed its rule. Script 227 passed three rules but failed one (S1).
Three later attempts to improve the controller (ih1, ih2, it1) did not beat T5v3 on practice worlds, so T5v3 stayed.

## Test 236 (main result, 149 new worlds)
Lead = our score minus the rival score, in days. Source: `output/trackc_large_rivals_test_2026-12-26/results.json`.

| Rival | Mean lead (d) | 95% CI | Bonferroni lower bound | Worlds we win |
|---|---|---|---|---|
| robust | 0.74 | 0.53 to 0.94 | 0.44 | 109/149 |
| history (GRU-PPO) | 0.99 | 0.64 to 1.34 | 0.49 | 98/149 |
| partial | 1.53 | 1.15 to 1.92 | 0.98 | 129/149 |
| gallagher | 1.68 | 1.26 to 2.11 | 1.07 | 106/149 |
| ppo | 1.78 | 1.38 to 2.18 | 1.20 | 139/149 |
| pomcp | 2.65 | 2.36 to 2.94 | 2.24 | 141/149 |
| best_rule | 6.14 | 5.54 to 6.74 | 5.27 | 147/149 |
| best_fixed | 7.82 | 7.17 to 8.47 | 6.89 | 147/149 |
| houy | 8.70 | 7.92 to 9.48 | 7.57 | 147/149 |
| zade | 13.68 | 12.89 to 14.48 | 12.54 | 149/149 |

## Cost check (post hoc, same 149 worlds, `src/236b_trackc_cost_check.py`)

| Assumed cost per course | Beats all 10? | Weakest rival (mean, bound) |
|---|---|---|
| 0 d | yes | pomcp (0.53, 0.10) |
| 2 d | yes | history (0.87, 0.43) |
| 5 d (primary) | yes | robust (0.74, 0.44) |
| 10 d | **no** | gallagher (0.40, -0.47) |

Test 231 found the same 10 d weakness against gallagher (`paper/trackc_published_rivals_test_result_2026-12-23.md`).

## Weak points (read these with the result)
- All worlds are simulated. They come from the same assumed world family as the practice worlds.
- The leads over the learned rivals are about 1 to 2 days on a 730 d cap. This is very small in practice.
- The 5 d cost per course is assumed. The win fails at 10 d against gallagher.
- Test 234 failed with the same controller. Test 236 was a larger, pre-registered retest on new worlds.
  Both tests must be reported. With 3 locked tests, 2 passed.
- The rivals are our rebuilds. The claim is "every method we rebuilt", not "all published methods".
- Our controller had more model selection than some rivals.

## Seeds (spent; do not reuse)
231: 20261985. 234: 20261975. 236: 20261974. World sets new3/new4: 20261936–20261951, noise 1806001–1807401.
