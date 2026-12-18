# Test rules v2, written before the run (2026-12-16, local file, not pushed)

Design: output/integration_learn_design.json. Point prior 0.5 N(0,0.15^2) + 0.5 N(0,0.7^2); interval 1.05 x 3.84 likelihood-ratio cut with N(0,1) prior.
Test: 54 new random settings + the 18 HR 2.5 settings where v1 failed; 250 runs each; new seeds; run once.
Pass needs all 5 rules in src/integration_qba_learn_test.py. Rules 1-4 are the v1 rules; rule 5 (width) is added.
History: registered one-step estimator failed; v1 (map_0.5) failed coverage 0.792; two blends dropped in design.
Expected weakness: naive should have lower RMSE at null and small effects.
6e888f0634184d6d367a1384096ae009ddb7c821039b23b65389ccb19e230a26 *src/integration_qba_learn.py
77c6c84eb256f7e57b04b28041cf825cd5c692715b59d19d383476f6a876ddf9 *src/integration_qba_learn_test.py
4ee714a3bb3cee7f4cdde0a60e6d545994ba6ff7e1f6004cfc2295ee1609815d *output/integration_learn_design.json
Crash after data generation: non-finite curve points. Fix written before scoring: skip bad points; curves with <5 finite points count as misses. Rescore: 4c8e7ff643245ce5

## Version 3 (written before its run)
v2 scored: rules 2, 3, 5 passed; rule 1 failed (RMSE 0.2164 vs naive 0.2157); rule 4 failed (1 wild estimate from a stuck profile fit).
v3 changes: profile curve repair (refit from better neighbours), spike-at-zero prior added to the search, search score = the rule-1 quantity, v2 test data refitted and used as training.
v3 test: settings('test3', 54) + the same 18 HR 2.5 settings, seed 1,530,000,001, 250 runs, same 5 rules, run once.
v3 run 1 crashed after training curves (empty nuisance start after a failed point fit; repair step too slow, ~20 h). Fixed: fresh-start fallback, refit only dented points. Training curves kept (made before any v3 result).
3ff93279ef4910d423e0bbdcdad69a927c9edd112c5d7e16119a65bf73969153 *src/integration_qba_learn.py
fdaf1df4e53b0865a36248d4fd9d66e4154265f9e5e7ad1baaa55f4c7200a93e *src/integration_qba_learn_rescore.py
0efbae7b8a17452abc3a9113e57cae55ed390256fbd61178b5441bce07bce879 *src/integration_qba_learn_test.py
723160c386e11378bee04e85a7ff7ae4f80373917b540ac23a57a9c3c3e401fb *output/integration_learn_design.json
v3 test run 1 was cut off when the session ended (no test file or score written). Rerun unchanged, same seed.
