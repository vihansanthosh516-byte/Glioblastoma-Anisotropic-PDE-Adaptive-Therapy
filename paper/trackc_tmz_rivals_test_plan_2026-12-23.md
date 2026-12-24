# Track C: locked test against 10 rebuilt published methods, rules (2026-12-23)

SIMULATION only. No clinical claim. No new-method claim. Written and pushed BEFORE the test. One run:
`py -3.14 src/234_trackc_tmz_rivals_test.py`. Models and settings frozen in `output/trackc_tmz_rivals_test_2026-12-23/lock.json` (sha256).

## Why
Script 231 passed against 8 rebuilt rivals, but two published temozolomide methods were not rebuilt. This test adds them and
repeats all 8 old rivals on a second fresh set of worlds.

## New rivals (our rebuilds from the papers' text, `src/trackc_tmz_rivals.py`)
- houy: Houy and Le Grand 2018, PMC6019254, Algorithm H. One shared schedule planned per world on that world's 600 selection
  patients (true parameters, as for best_fixed). Each cycle: dose or no dose now, then no drug or full dose, keep the best.
  Practice choice (12 held-out practice worlds, script 233): our score with continuation to day 730 (the paper's log-size
  objective was far worse, +55 d). Same practice score with a 6-cycle look-ahead.
- zade: Ebrahimi Zade et al. 2020, PMID 32311510, tabular Q-learning. State = scan number, tumor change since the first scan,
  courses used, noise level. Trained on the 49 training practice worlds. Practice choice: 18 bins of 0.15, alpha 0.1,
  4 million episodes (version z2). 20 million episodes did not help.
Practice leads of ours (300 patients per world, 12 worlds): houy +7.6 d (se 1.0), zade +12.5 d (se 1.1).

## Old rivals (unchanged models, same sha256 as script 231)
gallagher, partial, robust, history, ppo, pomcp, best_fixed, best_rule.

## Worlds and patients
All 70 controlled worlds of `output/trackc_stage2_D_negative_controls_mixture_drift_q_new2/controlled_worlds.csv` (config
mixture_drift_q_new2, seeds 20261992-20261994, noise 1_899_000-1_899_100; never used for training or choosing). Patient seed
20261975. Per world 600 selection, 1,500 evaluation, 150 planner patients, as in script 231.

## Score and primary rule
min(baseline-endpoint time, RANO-like time, 730 d) minus an ASSUMED 5 d per course.
PASS needs the lower Bonferroni bound (0.025/10, one-sided, t interval across worlds) above 0 for EVERY one of the 10 rivals.
One miss = FAIL. No rule changes after the run. Also reported, no pass/fail: costs 0, 2, 10 d; RANO time; courses.

## Weak points known now
- Expected gains over the learned rivals are small (about 1 to 3 days in script 231).
- Both new rivals are simplified to our model: no drug PK, no blood toxicity model, cycle (not day) steps, our score as goal.
- The old rivals are retested; a fail on any of them is a fail.
- Same assumed world family as practice. Our controller had more model selection than the rivals.
