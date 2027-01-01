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

## Update 2026-12-20: test 10 (Phase 5, PBA interval) — FAIL
Lock `paper/integration_phase5_lock_2026-12-20.md`; output `output/integration_phase5_test_2026-12-20.json` (local only).
Fair generator (estimated Se/Sp, misspecification, dropout). Ours (PBA interval): coverage 0.932 correct / 0.958 misspec,
min cell 0.90, width 0.97, 0 failed. MC-SIMEX 0.901 / 0.900 and rc 0.911 / 0.936 NOT valid. logF22 0.933 / 0.949,
min 0.907 IS valid and narrower, so rule 3 failed. Score now: 10 tests, 2 PASS, 8 FAIL.
Lesson: our interval is valid under a fair, misspecified world, but so is logF22 (our own code). No unique win.

## Update 2026-12-21: return to Phase 4 — both options in fix plan 4.3 look closed (design data, not a test)
Script `src/integration_qba_phase4_rules_check.py` on `output/integration_phase4_rows.npz` (16 cells, 60 reps, n 300).
- Option (a), never more than 5% worse than naive in any cell AND best mean RMSE: no current method meets it. MC-SIMEX has
  the best mean (0.217 vs naive 0.236) but its worst cell is 1.42x naive. The v10 blend is 0.219, worst cell 1.14x.
- Option (b), a rule for which estimate to trust: "naive if |naive| < c, else the correction" was tuned in-sample.
  Best case with MC-SIMEX is 0.216 vs 0.217 for MC-SIMEX alone (no gain). Any such rule that met the 5% limit had mean
  RMSE 0.233 or more, close to naive.
Weakest point: 60 reps per cell, only this one family of switch rules was tried, synthetic data, assumed Se/Sp.
Score unchanged: 10 tests, 2 PASS, 8 FAIL.

## Update 2026-12-21: Se/Sp of array CDKN2A calls measured against WGS (a measurement, not a method test)
Script `src/integration_wgs_cdkn2a.py` (rules committed in ad22e5e before the comparison); output
`output/integration_wgs_cdkn2a_2026-12-21.json`. TCGA-GBM, same sample vial, WGS deletion = tumor copy number below 0.5.

| Array call | n | Se [95% CI] | Sp [95% CI] |
|---|---|---|---|
| GISTIC | 281 | 0.923 [0.872, 0.954] | 0.912 [0.845, 0.951] |
| ASCAT3 | 265 | 0.918 [0.865, 0.952] | 0.962 [0.907, 0.985] |
| ASCAT2 | 276 | 0.945 [0.900, 0.971] | 0.964 [0.911, 0.986] |
| ABSOLUTE | 281 | 0.982 [0.949, 0.994] | 0.956 [0.901, 0.981] |

- The tests assumed GISTIC-like Se 0.92 and Sp 0.83. Measured Se agrees. Measured Sp is higher under the primary rule.
- The WGS signal is clear: 7 of 281 samples have a copy number from 0.3 to 0.7.
- GISTIC Sp depends on the WGS rule: 0.841 (raw log2 < -1, no purity) to 0.945 (copy number < 0.7). Se is 0.921 to 0.924.
- Weakest points: WGS is not FISH. Purity comes from ABSOLUTE (array data), which favors ABSOLUTE and is not independent.
  Both tests use the same vial, so shared tissue errors are not seen. GBM only.
- Meaning: less label error than assumed, so a correction has less to gain (bug doc M-2). Score unchanged: 2 PASS, 8 FAIL.

## Update 2026-12-21: rules for a real-data test (not run)
Rules `paper/integration_real_test_rules_2026-12-21.md`; simulation `src/integration_real_test_power.py`, output
`output/integration_real_test_power_2026-12-21.json`. TCGA-LGG is the test set; its survival data are unopened. In the
simulation the v10 blend is mostly worse than naive for strong effects at Sp 0.96 or higher, so it is not sent to the test.

## Update 2026-12-21: gate step 1 done, LGG label error measured (labels only, no survival data requested)
Script `src/integration_lgg_labels.py`, output `output/integration_lgg_labels_2026-12-21.json`. GISTIC from cBioPortal, WGS
from GDC, reference rules unchanged (ad22e5e). TCGA-LGG n 421, 45 WGS losses:
Se 0.844 [0.712, 0.923], Sp 0.979 [0.959, 0.989]; 8 of 46 GISTIC losses are false; 7 of 45 real losses are missed, and
GISTIC called all 7 a one-copy loss (-1). Other WGS rules: Se 0.826 to 0.875, Sp 0.971 to 0.982.

Room to improve, SIMULATED outcomes (`src/integration_lgg_headroom.py`, `output/integration_lgg_headroom_2026-12-21.json`,
240 runs per cell). Mean distance to the reference log HR, and share of runs closer than naive:

| True log HR | naive | MC-SIMEX | logF22 | logF22, true Se/Sp given | logF22 + known labels of the 100 validated |
|---|---|---|---|---|---|
| 0.5 | 0.171 | 0.227 (42%) | 0.204 (47%) | 0.179 (52%) | 0.152 (55%) |
| 1.0 | 0.213 | 0.212 (57%) | 0.207 (62%) | 0.170 (73%) | 0.151 (65%) |
| 1.5 | 0.303 | 0.255 (66%) | 0.223 (72%) | 0.172 (83%) | 0.161 (77%) |

- Best lead: use the true labels of the validated patients inside the model. This is a known idea, not a new method.
- The gate asks for 75% closer than naive at log HR 1.0. Even with perfect Se/Sp, logF22 reaches 73%. The gate is NOT
  changed here; it may be too strict, and any change needs a dated note before survival is opened.
- Weakest points: only 45 losses, so Se is uncertain. Raking was not in this run. The last column uses more information
  than MC-SIMEX and logF22 do. Simulated errors do not depend on purity or on the one-copy pattern.

## Update 2026-12-21: simulation gate for candidate `signal_val`: FAIL (2 of 3 rules failed). LGG survival stays closed.
Frozen in 56fb9cd before the run. Script `src/integration_pavl_gate.py gate`; output
`output/integration_pavl_gate_2026-12-21.json` (local only). Real label errors, simulated survival, 240 runs per cell.
This is a simulation gate, not one of the 10 fresh tests; that score stays 2 PASS, 8 FAIL.

| Method | Mean distance (average of 3 cells) | Closer than naive at log HR 1.0 |
|---|---|---|
| signal_val_checked (sibling: signal model from checked patients only) | 0.1199 | 71% |
| **signal_val (candidate)** | **0.1220** | **68%** |
| yes/no call + checked labels in the likelihood | 0.1539 | 67% |
| checked labels swapped in, plain Cox | 0.1773 | 66% |
| purity version (PAVL, dropped) | 0.1900 | 61% |
| CNVassoc-like (our code) | 0.2096 | 57% |
| logF22 | 0.2096 | 61% |
| naive | 0.2206 | - |
| MC-SIMEX | 0.2229 | 55% |
| v10 blend | 0.3230 | 13% |
| raking / validation-only | 0.4061 / 0.5720 | 40% / 31% |

- Rule 1 (lowest average) failed: its own sibling was 0.002 lower; the paired 95% intervals include 0 in all three cells.
  The frozen candidate is not swapped after the fact.
- Rule 2 (never 5% worse than naive) passed. Rule 3 (75% closer at log HR 1.0) failed with 68%.
- Useful signal: the candidate had lower error than naive, MC-SIMEX, logF22 and the yes/no-call likelihood in all three
  cells (paired 95% intervals exclude 0).
- NOT NEW: CNVassoc (Subirana 2011, PMC3121578) models raw copy-number signal with censored outcomes and accepts outside
  label probabilities. Zeng and Lin 2014 and Tao 2017 cover two-phase likelihoods with a costly covariate and cheap
  surrogates. signal_val is close to a special case of these. Only abstracts were read for the last two.
- Weakest points: development and gate used the same 421 label records; the CNVassoc, two-phase and rc rivals are our own
  code, not the published packages; the candidate uses the raw signal, which MC-SIMEX and logF22 do not get.

## Update 2026-12-21: simulation gate for `impact_100_call`: PASS (3 of 3 rules). LGG survival is still closed.
Frozen in ddd2f12 before the run. Script `src/integration_target_check.py gate`; output
`output/integration_target_check_gate_2026-12-21.json`. Real label errors, SIMULATED survival, 240 runs per cell. This is a
simulation gate, not a fresh test; the fresh-test score stays 2 PASS, 8 FAIL.
Method: check 30 random patients, then the 70 patients where the raw signal is unclear AND survival makes the label matter
most; then the two-phase likelihood with the yes/no call.

| Method (100 costly checks each, if any) | Mean distance | Closer than naive at log HR 1.0 |
|---|---|---|
| **impact choice, call likelihood (candidate)** | **0.0530** | **82%** |
| "unsure" choice (active-inference idea), signal likelihood | 0.0722 | 83% |
| random 100, signal likelihood (failed the last gate) | 0.1207 | 66% |
| random 100, call likelihood | 0.1454 | 65% |
| logF22 / MC-SIMEX / raking (random 100) | 0.2056 / 0.2320 / 0.3562 | 60% / 55% / 37% |
| naive (no checks) | 0.2276 | - |

- Paired 95% intervals against "unsure", random, logF22, MC-SIMEX, raking and naive exclude 0 in all three cells.
- With 50 checks, impact choice + signal likelihood: 0.1019, against 0.1207 for 100 random checks. With 50 or fewer checks
  the call likelihood does poorly, so the result depends on the budget.
- NOT NEW as a general idea: Tao, Zeng and Lin 2020 (optimal two-phase designs); Han 2020 (survival, PMC8715910);
  Shepherd 2023 (multi-wave validation); Zrnic and Candes 2024 (arXiv 2403.03208). Only abstracts were read.
- Weakest points: second gate try; rule 1 was clarified before the run (it also passes the stricter reading); the same 421
  label records were used in development; our own code for all rivals, and "impact" is our simple form of the published
  designs, not their software; checked labels and the reference both come from WGS, so checking the right patients
  brings the answer closer by construction; no intervals or coverage were tested, and the choice uses survival.

## Update 2026-12-21: prior-art check for `impact_100_call`: NOT NEW
The choice rule matches Tao, Zeng and Lin 2020 (Theorem 2, proportional hazards case). Details and the open points:
`paper/integration_prior_art_targeted_check_2026-12-21.md`. LGG survival stays closed.

## Update 2026-12-21: one limited try at the strong-effect gap: FAIL by the pre-set rule. Method search stops.
Lock `paper/integration_gap_try_lock_2026-12-21.md` (6999620; frozen ae57a07). Script `src/integration_gap_try.py final`; output
`output/integration_gap_try_final_2026-12-21.json` (local only). SIMULATED survival, real label errors, 240 runs per cell,
budgets 50 and 100, log HR 0.5, 1.0, 1.5. Same estimator for all rules (raw signal + checked labels).

| Choice rule | Mean distance | "info" minus this rule, 95% CI |
|---|---|---|
| **info (new: most information about the log HR, refitted in rounds)** | **0.0637** | - |
| impact_seq (Tao, Zeng and Lin idea per patient, in rounds) | 0.0670 | [-0.0061, -0.0006] |
| impact (same, one step) | 0.0770 | [-0.0166, -0.0102] |
| unsure | 0.1050 | [-0.0463, -0.0364] |
| Tao with strata (our code) | 0.1086 | [-0.0501, -0.0398] |
| random | 0.1304 | [-0.0742, -0.0594] |

- Rule: at least 10% below the best rival. Result: 4.9% below (difference excludes 0). FAIL.
- The new rule had the lowest average, and the gain over the best rival is real in this simulation but small.
- Practical result: with 100 chosen checks, "info" was closer than naive in 91% of runs, against 71% for 100 random checks.
- Weakest points: same 421 label records throughout; our own code for every rival, and our Tao version uses 5 strata and a
  greedy allocation, so their own software could do better; checks and reference both come from WGS; no interval
  coverage tested; no full-text novelty check of the information formula was done.
- Fresh-test score unchanged: 2 PASS, 8 FAIL. LGG survival is still closed.

## Update 2026-12-21: real LGG test prepared; rehearsal gate FAIL (test too weak for a verdict)
Script `src/integration_real_test.py` (lock de7c029); rules, notes (e) to (g) in `paper/integration_real_test_rules_2026-12-21.md`; output
`output/integration_real_test_rehearsal_gate_2026-12-21.json` (local only). SIMULATED survival on the 421 real label records, 24 worlds per
cell, log HR 0.5, 1.0, 1.5. Primary method: published choice idea (Tao, Zeng and Lin 2020) per patient and in rounds.

| Method (100 costly checks each, if any) | Mean distance |
|---|---|
| info_100 (our rule, reported only) | 0.0350 |
| **impact_seq_100 (primary)** | **0.0418** |
| unsure_100 | 0.0884 |
| tao_100 (strata, our code) | 0.0946 |
| random_100 (best rival in the rules) | 0.1269 |
| logF22 / MC-SIMEX / rc | 0.1919 / 0.2043 / 0.2079 |
| naive (no checks) | 0.2434 |
| raking / validation-only | 0.7407 / 0.8998 |

- Primary closer than naive in 79%, 96% and 96% of worlds (log HR 0.5, 1.0, 1.5).
- It passes all three real-test rules in 32% of worlds; the limit was 50%. FAIL. A second random choice passes in 0%.
- Meaning: one cohort with 45 losses is too small for the 90% bootstrap rule. A real run is descriptive only.
- Rule 2 and the rival list were changed before the gate, because the first rehearsal passed in 0 of 24 worlds. Both
  changes make a pass easier. The gate still failed.
- Weakest points: simulated survival; assumed links between the loss, IDH, grade and age; same 421 label records as in
  development; only 20 bootstraps and 30 random orders per world, so 32% is rough; checks and reference both use WGS.
- Fresh-test score unchanged: 2 PASS, 8 FAIL. LGG survival never opened.

## Update 2026-12-22: one real run on TCGA-LGG survival. DESCRIPTIVE ONLY, mixed result
Script `src/integration_real_test.py` (lock de7c029, no change after the lock); output `output/integration_real_test_2026-12-21.json` (local only).
n 415, 107 deaths, 44 WGS losses (24 of these patients died), 45 GISTIC loss calls. Distance = |method log HR - Cox log HR with the WGS label|.

| Method | Mean distance, main WGS rule (reference log HR 0.770) | Mean distance, raw log2 rule (reference 1.228) | Bootstraps where the primary is closer (main rule) |
|---|---|---|---|
| **impact_seq_100 (primary; Tao, Zeng and Lin 2020 idea)** | **0.024** | 0.069 | - |
| info_100 (our rule, reported only) | 0.039 | 0.076 | 42.2% |
| tao_100 (strata, our code) | 0.060 | 0.208 | 65.0% |
| unsure_100 | 0.060 | 0.163 | 71.0% |
| random_100 (best rival, main rule) | 0.263 | 0.160 | 88.4% |
| naive (no checks) | 0.415 | **0.042** (closest) | 86.4% |
| rc | 0.870 | 0.419 | 97.4% |
| MC-SIMEX | 0.979 | 0.506 | 98.8% |
| logF22 | 0.990 | 0.555 | 98.4% |
| validation-only / raking | 1.695 / 1.738 | 1.584 / 1.620 | 99.0% / 98.8% |

- Rule 1 held. Rule 2 did not (88.4%, limit 90%). Rule 3 did not: with the raw log2 rule, naive was the closest.
- By note (g) this is not a pass and not a fail. The fresh-test score is unchanged: 2 PASS, 8 FAIL.
- Main weak point: the reference is not firm. Post hoc check (`src/integration_real_test_posthoc.py`,
  `output/integration_real_test_posthoc_2026-12-22.json`): the two WGS rules disagree on 8 of 415 patients (3 deaths). The reference
  log HR is 0.770 (bootstrap 95% 0.07 to 1.51) or 1.228 (0.48 to 1.79). The change between the two references (0.458) is larger than
  the naive error (0.415).
- The methods that use only the average error rates (rc, MC-SIMEX, logF22) moved away from both references. Naive was closer than all
  three under both WGS rules. This is one cohort.
- Other weak points: 44 losses; checks and reference use the same WGS label, so a checking method has an advantage; own code for every
  rival; 325 failed fits in the bootstraps (about 1.5% of 22,000; the split by method was not saved) and 1 each for raking and validation-only
  in the 200 repeats; no test of confidence intervals; TCGA-LGG is widely published.
- The primary method is a published idea, not a new method. info_100 did not beat it here.

## Update 2026-12-22: HAL/JNEN study, patient table found in the public supplement (counts only)
Source: Table S1, supplementary zip of doi 10.1093/jnen/nlaf062. The user approved the download. The table stays local
(`data/external/hal_jnen_2025_supp/`, git-ignored). Script `src/integration_hal_supp.py`; output `output/integration_hal_supp_2026-12-22.json`. n 40.

| SNP array compared with | Array positive when the other is positive | Array negative when the other is negative |
|---|---|---|
| FISH (2 failed) | 17/17 | 15/21 (71%, 95% CI 48 to 89) |
| NGS, log2 at or below -1 | 18/19 | 15/21 (71%, 48 to 89) |
| p16 protein | 24/25 | 15/15 |
| Study reference status | 23/23 | 16/17 |

- FISH, NGS (log2 at or below -1) and array all agree in 26 of 38 patients.
- The study reference equals a 2-of-3 vote of FISH, NGS and array in 38 of 38 patients. The array is part of its own reference, so the last row
  is too kind to the array.
- When the array disagrees with FISH or NGS, p16 mostly agrees with the array. So a disagreement does not show that the array is wrong.
- Weakest points: 40 patients, wide intervals; selected cases (24 of 40 array-positive), so rates may not carry over; the array is not TCGA's
  GISTIC pipeline. No survival, grade or IDH in the table, so no survival test is possible.
- No method was run. Fresh-test score unchanged: 2 PASS, 8 FAIL.

## Update 2026-12-22: RNA-label correction `adapt`, simulation gate PASS (simulated survival only)
Rules and full result: `paper/integration_rna_hard_sim_rules_2026-12-22.md`; output `output/integration_rna_hard_sim_gate_2026-12-22.json`.
- Mean error 0.135, best rival 0.155: 13.2% lower (95% interval 10.9 to 15.4). All four locked rules hold.
- After a post hoc shrinkage check the gain is 6.6 to 8.4% (`output/integration_rna_hard_sim_shrink_check_2026-12-22.json`).
- It is not the best method in the largest, strongest-effect cells (0.124 against 0.112) and is biased low there.
- Not tested on real survival. Novelty unverified. Fresh-test score unchanged: 2 PASS, 8 FAIL.

## Update 2026-12-22: novelty check of `adapt`: main idea NOT new, one addition not found elsewhere
`paper/integration_adapt_novelty_check_2026-12-22.md`. Closest: VIBP (PMC13130471, March 2026). In simulation the gain comes from age, grade and IDH in the
model and a label share that may move; the two-part RNA shape adds nothing. The real VIBP software was not run. Score unchanged: 2 PASS, 8 FAIL.

## Update 2026-12-22: our correction against real VIBP and CNVassoc: FAIL (simulated survival)
Rules and result: `paper/integration_rna_rivals_rules_2026-12-22.md`; output `output/integration_rna_rivals_gate_2026-12-22.json` (local only).
- Ours 0.070; VIBP 0.132; CNVassoc 0.097; no correction (RNA cutoff) 0.172.
- But standard corrections tie with ours: latent-label EM 0.070, regression calibration 0.071 (all intervals include 0). Rule 2 fails.
- No claim of a better or new method. This is a simulation gate; the fresh-test score stays 2 PASS, 8 FAIL.
- What stands, in simulation: any proper standard correction cuts the error of a plain RNA cutoff by more than half (0.172 to about 0.071).

## Update 2026-12-22: robust version of our correction, second locked test: FAIL on rule 5 (simulated survival)
Rules and result: `paper/integration_rna_rivals2_rules_2026-12-22.md`; outputs `output/integration_rna_rivals_gate2_2026-12-22.json`, `output/integration_rna_rivals2_unseen_2026-12-22.json` (local only).
- Test A, lab changes like those in practice: passed. Ours 0.061, best simple rival 0.067 (9.2% lower, 7.0 to 11.4), CNVassoc 0.095, VIBP 0.131.
- Test B, new kinds of lab change: ours 0.082, EM on standardized RNA 0.083: tie (1.7%, -1.5 to 4.6). So the whole test is a FAIL.
- Second try at this comparison, about 20 versions tried in practice. No third version on this design. Fresh-test score unchanged: 2 PASS, 8 FAIL.

## Update 2026-12-23: blended correction in real new labs (GLASS, CPTAC), third locked test: FAIL (simulated survival)
Rules and result: `paper/integration_rna_newlab_rules_2026-12-22.md`; output `output/integration_rna_newlab_test_2026-12-22.json` (local only).
- Ours 0.086, EM on standardized RNA 0.071: ours 20.4% worse (18.6 to 22.0). Better in CPTAC (0.049 against 0.055), much worse in GLASS (0.123 against 0.088).
- Reason: RNA tracks the deletion much less well in GLASS (AUC 0.770 against 0.920 in TCGA). Test spent. Fresh-test score unchanged: 2 PASS, 8 FAIL (simulation tests are not counted there).
- Practice probe after the fail (spent labs, simulated survival, random patients; `src/integration_rna_fewlabels_probe.py`, output `output/integration_rna_fewlabels_probe_2026-12-23.json`, local only):
  with 20 true DNA results, GLASS error: standard EM without them 0.066, with them 0.060, with perfect recalibration 0.057. With 40: 0.070, 0.050, 0.049. CPTAC gives the same picture.
  So a few DNA results help, but a better recalibration can beat the standard EM by only about 3 to 6%. Choosing WHICH patients to test was not tried.

## Update 2026-12-23: choosing which 20 or 40 patients of a new lab get a DNA test: locked test PASS (simulated survival)
Rules and result: `paper/integration_rna_choice_rules_2026-12-23.md`; output `output/integration_rna_choice_test_2026-12-23.json`. 155 fresh TCGA array patients.
- Ours 17.0% (14.6 to 19.3) lower error than the best rival (extreme residuals), 18.2% lower than influence waves, 55.2% lower than random.
- Secondary question FAILED: planning for unknown RNA quality added nothing (0.6%, -2.3 to 3.4), nor did the 20% doubt. So the special parts are not shown to help; the base rule is close to published theory.
- Real-survival fresh-test score unchanged: 2 PASS, 8 FAIL. This follows three failed simulation tests of an earlier method.
- 2026-12-24, post hoc: also 19.2% (14.2 to 23.9) below our version of the Tao 2020 design, which was missing from the locked test. Prior art: the core step is published (Reinikainen and Karvanen 2016). The possibly new part gave no gain in the locked test.

## Note 2026-12-24: strength check before a real-survival test of patient choice (simulated survival only; no real survival opened)
`src/integration_rna_choice_real.py power 8980000 24 60` (printed only; 24 made-up data sets, 60 groups of 100 from the 155 patients).
- Even when our rule is better on average (mean error 0.066; best rival 0.079, the Tao idea), it was below every rival in only 50% of the data sets, and all three draft pass rules held in only 17%.
- Ours was below random choice (0.182) in all 24, but with a 95% interval in only 29% (60 groups is few for that interval).
- So 155 patients cannot settle "best of all rules" on real survival. They may settle "better than random". The draft rules must change before any lock.

## Update 2026-12-25: patient choice on REAL survival of 154 TCGA array patients: FAIL
Rules and result: `paper/integration_rna_choice_real_rules_2026-12-24.md`; output `output/integration_rna_choice_real_2026-12-24.json` (local only).
- Main question was only "better than random". Ours had 59.4% lower error, but the 95% interval just includes 0 (-0.317 to +0.011). Too few patients for a clear answer.
- The simple published-type residual rule had the lowest average error (0.083 against 0.104 for ours), not clearly different. The simulated win over it was not seen here.
- Real-survival fresh-test score: 2 PASS, 9 FAIL.

## Update 2026-12-25: patient choice on REAL survival, REMBRANDT (231 patients, 14 institutions): PASS
Rules and result: `paper/integration_rembrandt_rules_2026-12-25.md`; output `output/integration_rembrandt_test_2026-12-25.json`.
- Main question "better than random": error 66.3% lower, difference -0.306 (-0.483 to -0.128). Second try at this question; the first (TCGA, 154 patients) failed narrowly.
- Not clearly better than the simple residual rule, and tied with the published Tao idea. No new-method claim.
- The GEO RNA table had gene names on the wrong rows; we repaired it before the test (`paper/rembrandt_gene_name_error_2026-12-25.md`). Owners asked by email, no answer yet.
- Real-survival fresh-test score: 3 PASS, 9 FAIL.

## Update 2026-12-26: rowfix, a tool that puts misplaced gene names back on the right rows: locked test PASS (made-up mistakes in 11 real tables)
Rules and result: `paper/rowfix_test_rules_2026-12-26.md`; output `output/rowfix_test_2026-12-26.json`; tool `src/rowfix.py`.
- 94.5% of the rows got the right name and 0.2% a wrong one. Best other method: 83.8% right, 16.1% wrong. Net higher by 0.266 (0.199 to 0.345).
- The mistakes were made by us; the rivals are our own simple versions; weakest kind is "drift" (84% right). Novelty not proven (limited search).
- This is not a survival test, so the real-survival score stays 3 PASS, 9 FAIL.

## Update 2026-12-28: rowfix, locked tests 2 and 3: PASS (made-up mistakes in real tables)
Report: `paper/rowfix_report_2026-12-28.md`. Test 2 (12 tables): `paper/rowfix_test2_result_2026-12-27.md`. Test 3 (16 tables, against MuFu and CADE): `paper/rowfix_test3_result_2026-12-28.md`.
- Test 3: rowfix 93.1% right and 1.7% wrong; best rival, a simple method, 86.4% and 13.4%. MuFu is our copy, and CADE was not made for this task.
- Weakest points: tables sorted by gene (about 72% right, 7% wrong), and no names in 7 of 16 easy cases when an exact copy is the correct table.
- These are not survival tests, so the real-survival score stays 3 PASS, 9 FAIL.

## Update 2026-12-29: rowfix after changes, locked test 4: FAIL (small tables, made-up mistakes in 16 real tables)
Rules and result: `paper/rowfix_test4_rules_2026-12-29.md`, `paper/rowfix_test4_result_2026-12-29.md`; output `output/rowfix_test4_2026-12-29.json`.
- 6 of 7 rules held. Broken: wrong names in small tables without a mistake (14.6%, 6.8% and 5.4% in three cases, at most 3% allowed).
- On the 1,000 most varying genes: 59.8% right and 1.2% wrong, before the changes 9.1% and 0.1%. With an exact copy: 93.8% right, before 78.1%.
- Not a survival test, so the real-survival score stays 3 PASS, 9 FAIL.

## Update 2026-12-30: rowfix after more changes, locked test 5: FAIL (made-up mistakes in 16 real tables)
Rules and result: `paper/rowfix_test5_rules_2026-12-30.md`, `paper/rowfix_test5_result_2026-12-30.md`; output `output/rowfix_test5_2026-12-30.json`.
- 8 of 9 rules held. Broken: on the 1,000 most varying genes not clearly above rowfix of test 4 (lead 0.041, interval -0.004 to 0.096).
- Far above the simple rivals (lead 0.495 there, 0.153 on whole tables). Correct tables were left alone (worst small table 0.1% wrong).
- One limit (rule 3) was made looser before the run; with the old limit it would be broken too. With an exact copy of a sorted table rowfix got worse (88.0% to 82.3% right).
- Not a survival test, so the real-survival score stays 3 PASS, 9 FAIL.

## Update 2026-12-31: rowfix after the repairs of test 5, locked test 6: FAIL (made-up mistakes in 20 real tables, one chip type)
Rules and result: `paper/rowfix_test6_rules_2026-12-31.md`, `paper/rowfix_test6_result_2026-12-31.md`; output `output/rowfix_test6_2026-12-31.json`.
- 9 of 10 rules held. Broken, as in test 5: on the 1,000 most varying genes not clearly above rowfix of test 4 (lead 0.0190, interval -0.0002 to 0.0449).
- Far above the simple rivals (lead 0.506 there, 0.478 on whole tables). Correct tables were left alone (worst 0.2% wrong).
- Not a survival test, so the real-survival score stays 3 PASS, 9 FAIL.

## Update 2026-12-31: rowfix with several correct tables, locked test 7: FAIL (made-up mistakes in 11 real tables, one chip type)
- Rules locked in commit 1694f1f, one run, no crashes. 10 of 11 rules held. Broken: small tables, pool against one correct table, lead 0.072 (-0.016 to 0.165).
- Held: above every rival with the same pool (most varying rows 0.485, whole tables 0.137); whole tables, pool against one table 0.050 (0.036 to 0.064); correct tables at most 0.002% wrong; random order 0 names.
- The rule that broke was easier than in test 6, as said in the rules. Source: `output/rowfix_test7_2026-12-31.json`, `paper/rowfix_test7_result_2026-12-31.md`. The 11 tables are spent.

## Update 2026-12-31: rowfix chooses between several answers, locked test 8: PASS (made-up mistakes in 28 real tables, two chip types)
- Rules locked in commit 1b9da4c, one run, no crashes, 12 of 12 rules held. Tests 4 to 7 of earlier versions failed.
- Small tables, most varying rows: 84.4% right, 1.2% wrong; lead over one correct table 0.292 (0.188 to 0.404), over the best rival with the same help 0.614 (0.546 to 0.687).
- Weakest: many names lost (34.2% right on most varying rows), sorted by gene (3.8% wrong). No real mistakes in this test.
- Not a survival test, so the real-survival score stays 3 PASS, 9 FAIL. Source: `output/rowfix_test8_2026-12-31.json`, `paper/rowfix_test8_result_2026-12-31.md`.

## Update 2026-12-31: second scan for real misplaced names, all diseases (not a locked test of rowfix)
- 13,239 entries of seven chips, 11,609 checkable. 12 new series from 12 contact persons confirmed by the labs' raw files, 9 with a paper. The 3 known ones were found again.
- 9 tables could be scored by row: rowfix 99.4% right, 0.01% wrong; window by window 98.8% and 0.9%. Weak: the scan finds only mistakes that a shift explains; scoring was added after the first finds.
- Not a survival test, so the real-survival score stays 3 PASS, 9 FAIL. Source: `output/rowfix_scan2_2026-12-31.json`, `paper/rowfix_scan2_result_2026-12-31.md`.
