# Label-error QBA for CDKN2A — test ledger (all fresh tests)

Name: this work was called "Integration". It does NOT join Tracks A, B and C (there is no patient-level link
between tracks). From 2026-12-20 the write-up name is **"label-error QBA for CDKN2A"**: a quantitative bias
analysis for a misclassified CDKN2A label plus false early progression (pseudoprogression).

Score so far: 9 locked fresh tests, **2 PASS, 7 FAIL**. Failing outputs are on disk but not in git
(user rule); this ledger is the public record of them.

| # | Test | Lock | Output | Verdict | Data | Se/Sp given to ours | MC-SIMEX inputs |
|---|---|---|---|---|---|---|---|
| 1 | learn v2 | `integration_methoddev_lock_2026-11-12.md` / `integration_lock_2026-12-13.md` | `output/integration_learn_test_v2.json` | FAIL | synthetic | true | — |
| 2 | learn v3 | `integration_lock_2026-12-13.md` | `output/integration_learn_test_v3.json` | PASS | synthetic | true | — |
| 3 | rivals v3 | `integration_rivals_lock_2026-12-18.md` | `output/integration_rivals_test_v3.json` | PASS | synthetic | true | true (`rivals.py:145`) |
| 4 | plasmode v3 | `integration_plasmode_lock_2026-12-18.md` | `output/integration_plasmode_v3_2026-12-18.json` | FAIL | real TCGA labels, simulated outcome | true | true (`plasmode.py:59`) |
| 5 | v4 | `integration_v4_lock_2026-12-18.md` | `output/integration_v4_test_2026-12-18.json` | FAIL | real labels (A) + synthetic (B) | true | true (`v4_test.py:57,68`) |
| 6 | multi-caller | `integration_multi_lock_2026-12-18.md` | `output/integration_multi_test_2026-12-18.json` | FAIL | real labels + synthetic | estimated (latent class) | **fixed 0.95/0.90** (`multi_test.py:51`) |
| 7 | v8 | `integration_v8_lock_2026-12-19.md` | `output/integration_v8_test_2026-12-19.json` | FAIL (tie) | 276 unused TCGA, simulated outcome | estimated | **fixed 0.95/0.90** (`v8_test.py:41`) |
| 8 | v9 intervals | `integration_v9_interval_lock_2026-12-19.md` | `output/integration_v9_test_2026-12-19.json` | FAIL | synthetic, 3 callers | estimated | **fixed 0.95/0.90** (`v9_test.py:37`) |
| 9 | v10 single caller | `integration_v10_single_caller_lock_2026-12-19.md` (+ erratum 2026-12-20) | `output/integration_v10_test_2026-12-19.json` | FAIL (2 of 9 rules) | synthetic, GISTIC-like | true | true (`v10_test.py:36`) |

Lock file names are in `paper/`. Lock-to-test match for rows 1–2 was not re-checked here.

## Unfairness that applies to every row
- Truth is made with the same model the correction fits (bug doc I-1). All true p_fp given (I-9).
- No confounding between label and covariates (I-6); non-differential error only (I-7); no random censoring (I-8).
- Rows 6–8: MC-SIMEX had wrong Se/Sp (bug doc N1), so those MC-SIMEX comparisons are unfair to MC-SIMEX.
- Rows 6–8 "Larsen-style" rival is our own code with p_fp 0 (I-11).

## Key numbers (cited)
- v8: RMSE ours 0.1598, naive-majority 0.1607, Larsen 0.1594, MC-SIMEX 0.1742; coverage 0.956 (`output/integration_v8_test_2026-12-19.json`).
- v10: RMSE small 0.1485 vs naive 0.1401; large 0.2187 vs naive 0.2421 vs MC-SIMEX 0.1977; coverage 0.961, min 0.93 (`output/integration_v10_test_2026-12-19.json`).

## Weakest point
2 passes in 9 tries, both from the v3 era, both on fully synthetic data that the method's own model generated.
They are weak evidence of a real-world gain.

Source of all bug IDs: `paper/BUG_DOC_2026-12-19.md`.
