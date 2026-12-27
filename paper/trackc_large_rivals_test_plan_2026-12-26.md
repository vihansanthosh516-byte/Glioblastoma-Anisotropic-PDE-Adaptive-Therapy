# Track C: larger locked test against 10 rebuilt published methods, rules (2026-12-26)

SIMULATION only. No clinical claim. No new-method claim. Written and pushed BEFORE the test. One run:
`py -3.14 src/236_trackc_large_rivals_test.py`. Models and settings frozen in
`output/trackc_large_rivals_test_2026-12-26/lock.json` (sha256; the same files and hashes as script 234).

## Why
Script 234 (70 worlds) passed against 9 of 10 rivals and failed against history: lead +0.37 d, Bonferroni bound -0.02 d.
The spread of the lead from world to world (about 1-1.7 d) is much larger than the patient noise, so more worlds give more
power than more patients. About 140 worlds give roughly 90% power for a true lead of 0.37 d (rough estimate from the 234 spread).

## Earlier tests of this same frozen controller (must be reported with any result)
- Script 231, 77 worlds, 8 rivals: PASS.
- Script 234, 70 worlds, 10 rivals: FAIL (history only).
- This is the third locked test. Repeating tests raises the chance of a lucky pass; the honest summary is all three together.
- Between 234 and this test, three new controller versions (ih1, ih2, it1; script 235, practice worlds only) were tried and
  none beat the frozen controller on practice. The controller is NOT changed.

## Rivals and controller
Unchanged from script 234: ours (T5v3), gallagher, partial, robust, history, ppo, zade, houy (utility objective, nmc 27),
pomcp, best_fixed, best_rule.

## Worlds and patients
All controlled worlds of the two fresh sets
`output/trackc_stage2_D_negative_controls_mixture_drift_q_new3/controlled_worlds.csv` and `..._new4/...` (configs
mixture_drift_q_new3 and _new4 in `src/trackc_calibration.py`, scenario seeds 20261936-20261951, noise 1_806_001-1_807_401).
Every controlled world of both sets is used, whatever the count; none is dropped. These worlds are never used for training or
choosing. Patient seed 20261974. Per world 600 selection, 1,500 evaluation, 150 planner patients, as in scripts 231 and 234.

## Score and primary rule (unchanged)
min(baseline-endpoint time, RANO-like time, 730 d) minus an ASSUMED 5 d per course.
PASS needs the lower Bonferroni bound (0.025/10, one-sided, t interval across worlds) above 0 for EVERY one of the 10 rivals.
One miss = FAIL. No rule changes after the run. Also reported, no pass/fail: costs 0, 2, 10 d; RANO time; courses.

## Weak points known now
- Expected lead over history and robust is small (about 0.4-1.2 d in 231/234).
- Third test of the same controller (see above).
- Same assumed world family as practice. Our controller had more model selection than the rivals.
- The rebuilt rivals are simplified to our model (see the 234 rules).

## Code fix before the run (2026-12-26, no score was made)
The first start stopped at the world load: both sets number worlds 0-499, so the ids repeat. Fix: worlds of set new4 get
id + 1000 (the id sets the patient seeds and file names only). Counts: 73 (new3) + 76 (new4) = 149 controlled worlds.
