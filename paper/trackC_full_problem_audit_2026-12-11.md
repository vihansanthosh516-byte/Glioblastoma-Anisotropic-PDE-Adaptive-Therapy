# Track C (and integration): full problem audit (2026-12-11)

**Method:** 3 independent read-only audits (science history, code and statistics, integration and process), plus my spot checks. Nothing was run or changed. Guesses are marked GUESS.

**Track C** = GBM treatment-policy simulation (digital twin, MPC/RL dosing, robust minimax MPC, EARF, C2 RT boost) plus a separate MGMT association study.

---

## 0. The core problem in one paragraph

**Track C optimizes treatment policies inside a simulator that is not anchored to real patient outcomes and cannot reproduce the few real numbers it was calibrated to.** So every result, win or loss, is about the model, not about GBM.

- Only 74 of 500 simulated worlds match the RTOG 0525 standard-arm median.
- 0 of 11 match the MGMT-stratified medians (`START_HERE.md` Track C sections).
- The final HPC evaluation (about 9,500 core-hours) was NOT POSITIVE (`paper/trackc_eval_result_2026-12-04.md`).
- The test design also made a win nearly impossible:
  - The controller's model set contains the "no information" model.
  - The no-signal comparator uses a different controller.
  - A positive result needed an effect of about 12-14 days or more.
- The question changed about 8 times, and each failure produced a new method.

---

## 1. Timeline

| # | Dates | Question | Data | Result | End |
|---|---|---|---|---|---|
| 1 | 08-04 to 09-26 | PDE digital twin + MPC/RL vs standard dosing | Simulated + small real_test | "100% win rate" RL commit reverted 09-25. PPO 12.67 vs Stupp 14.47 mm3 (ledger item 4) | Overclaim retracted |
| 2 | 10-04 to 10-10 | MGMT association | MU-Glioma-Post 130; CGGA | TTP 169 vs 181 d, HR 1.11 [0.75, 1.66], p = 0.60 (`output/mgmt_resistance/results.json`). Min detectable HR 1.74 | Null, underpowered |
| 3 | 10-24 to 10-31 | Belief-containment dosing | Simulation | +24.7 d vs a weak comparator. Lower-tail H1 FAILED twice (`paper/trackc_final_status_2026-10-31.md`) | Stopped |
| 4 | 11-03/04 | Calibrate simulator to trial data (tests A-K) | RTOG 0525 medians | 74/500 worlds match; 0/11 match MGMT medians | Simulator not shown realistic |
| 5 | 11-05 to 11-10 | Integrated MRI + molecular signal in robust MPC | Synthetic signals | Mechanics only. Interval methods failed coverage (max-T 70-93%) | ~130 infrastructure commits |
| 6 | 11-09 to 11-12 | Reach 14-day precision | Seed capacity | Hoeffding needs 27,907 worlds/family. GE-betting interval adopted on 1 AI review | Method shopping |
| 7 | 11-12 to 11-14 | Do real data support the signals? (integration gates) | TCGA 91, Hu 25, CPTAC+Ivy 49, UPENN 403 | All 4 failed: rho 0.114, p 0.229; UPENN HR 0.869, p 0.996 (`paper/integration_failure_diagnosis_2026-11-14.md`) | EARF invented to use weak anchors anyway |
| 8 | 11-18 to 12-04 | Final Tufts evaluation | 317 worlds/family, m = 2 | Single -5.1 [-17.1, 7.9]; mixture +0.8 [-15.5, 14.2], half-width 14.9 > 14. EARF vs no signal -5.8 and -10.5 | NOT POSITIVE |
| 9 | 12-04 | C2: image-guided RT boost | 200 simulated worlds | +0.34 d [0.30, 0.38] vs 14 needed. The lock file predicted FAIL | Failed as predicted |

---

## 2. Every problem

Severity levels: **C** = critical, **H** = high, **M** = medium, **L** = low.

### A. Goal and question

- **A1 (C).** No real patient outcome data in any policy work. No real patient was ever scored under a policy. Every policy result is "SIMULATION on assumed parameter ranges".
- **A2 (C).** The question changed about 8 times: digital twin → RL → belief containment → signal fusion → minimax MPC → EARF → RT boost. Every failure produced a new method.
- **A3 (C).** The finish line cannot be reached. "A new method that beats all baselines" is undefined when the baselines live in a simulator the project wrote itself.
- **A4 (H).** Novelty is mostly pre-empted. Adaptive therapy, MPC, belief control and RL schedules are all published (`paper/trackc_prior_art_full_2026-11-04.md`). EARF is a data-driven ambiguity set, which is established (Delage & Ye 2010).
- **A5 (H).** C2 was run even though its own lock file predicted FAIL.

### B. Simulator realism and circularity

- **B1 (C).** The simulator is not shown to resemble real GBM. Only 74/500 worlds match the RTOG 0525 standard-arm median. The weak-kill conclusion flips with the assumed course cap. 0/11 worlds match the MGMT-stratified medians.
- **B2 (C).** Circular evaluation. The truth anchor (a, b, d) = (0.5, 0.5, 0.5) sits inside the controller's model grid {-0.5, 0, 0.5} (`src/research_grid.py`:29-43, config:38-47). The tumor and filter models are the same ODE class as the truth. The 5 out-of-grid anchors (config:68-94) were never run. EARF's own protocol says it is "Partly circular" (`paper/integration_earf_protocol_2026-11-14.md`:35).
- **B3 (H).** TMZ only, no radiotherapy. C2 used a lumped 4-compartment model with no space and no toxicity term. Hypoxic cells grow slower in that model, so "no gain from targeting" is built in.
- **B4 (H).** The signal inputs failed on real data: MRI→MES rho 0.114; HGCC TMZ score rho -0.102. EARF then simulates these as if they carry information.

### C. Code and design flaws in the final evaluation

- **C1 (C).** The no-signal comparator uses a different controller.
  - `src/211_trackc_policy_benchmark.py`:1024 builds `no_signal_mpc` as `RobustBeliefMPC`, a Bayes planner.
  - The signal arms use `SignalAmbiguityBeliefMPC`, a maximin planner over 135 models.
  - The comment at :1172 says "same controller". That is false for no-signal.
  - So the 3 integration contrasts and EARF-vs-no-signal mix "value of signal" with "minimax vs Bayes". These contrasts are invalid. (Verified.)
- **C2 (H).** Minimax cannot gain from signals as built.
  - The model set includes q = 0.5, a = b = d = 0, the no-information model, so maximin hedges toward "signals are useless".
  - There is no model-evidence weighting (`src/216`:171-187).
  - The null result is partly built in.
- **C3 (H).** A "positive" result needed lower bound > 0 AND half-width ≤ 14 days. Plausible effects of 0-5 days could never pass. The honest label is "inconclusive", which is what the frozen JSON says. The paper says "NOT POSITIVE / neither beat" (`src/trackc_v2_analysis.py`:103-108).
- **C4 (M).** The primary comparator (d0) is a deliberately wrong model (d = 0 vs a true d = 0.5). It measures the cost of a bad comparator.
- **C5 (M).** Secondary arms were run but never reported: q-learning, fixed schedules, best fixed, course-capped. So "does adaptive control beat a fixed schedule?" is still unanswered. The data are in an archive outside the repo (`C:/Users/vihan/Downloads/trackc_results.tar.gz`).
- **C6 (M).** Oracle truncation. `src/trackc_sim.py`:510 stops treatment at true progression, which the controller cannot see. Utility uses true burden, not observed burden.
- **C7 (M).** The design pilot underestimated variance for the mixture family. The half-width came out at 14.9-16.5 days vs a 14-day target.
- **C8 (M).** The code fingerprint (`src/trackc_research_driver.py`:206-223) omits 7 imported files: regime, frontier, Fisher grid, identifiability, schedule, seed registry, GE-betting.
- **C9 (M).** HPC integrity cannot be checked from the repo. Reruns 7790900-17 happened, but per-world failure causes are not on file. Rerunning the same seeds until success could select on outcome (UNVERIFIED).
- **C10 (M).** The GE-betting interval cites arXiv:2608.21694v2 (unverified). It had one AI review and no human statistician. The docstring is stale (`src/trackc_ge_betting.py`:4-5).
- **C11 (M).** The seed registry does not mark evaluation seeds as spent, so a second run on the same seeds is possible.

### D. Legacy code

- **D1 (H).** Inverse estimation is not identifiable.
  - `src/51_inverse_parameter_estimation.py` fits 2 parameters (rho, D) to 1 number (V1 given V0).
  - The docstring claim at :102-103 is false.
  - The "95% CI" is a bootstrap of the optimizer path, with an unseeded RNG (:266).
  - Do not quote per-patient rho or D.
- **D2 (H).** The RL "win" is a fixed timing schedule.
  - All PPO seeds and BC give exactly -0.13916 (8 identical values, verified in `output/rl_equal_budget/evaluate.json`). That equals the fixed schedule combo35_early.
  - combo35_late matches the oracle.
  - There is no CI. Training and evaluation use different simulators.
  - Best config picked on the test set. The "fixed split" docstring is false: the code permutes by seed (`src/66`:371-376).
- **D3 (M).** Scripts 19, 21, 26, 49, 55, 56 and 58 call `os.chdir()` at import time. Any import silently changes the working directory.
- **D4 (L).**
  - Unseeded RNG in `src/sensing/virtual_sensor.py`:191.
  - Broad `except Exception` handlers in `src/hil/pump_interface.py` (UNVERIFIED whether safety-relevant).
  - FNO speedup correctly withdrawn.

### E. MGMT association

- **E1 (H).** Immortal-time bias. `src/118_cgga_adjusted_age_mgmt.py`:55-63 enters TMZ and RT as baseline covariates, but receiving TMZ requires surviving long enough. So the TMZ HR of 0.41 (p = 1.6e-8) is mostly artifact.
  - Y2 conditions on TMZ-treated patients only (post-baseline selection).
  - No time origin is stated. Primary and recurrent tumors are pooled.
  - No proportional-hazards check.
  - Complete-case deletion goes from 374 to 306 patients.
  - The TCGA reference HR is hand-entered (:54).
- **E2 (M).** `src/82_mgmt_calibrated_resistance.py` has 4 problems:
  - TTP is interval-censored by MRI visits but treated as exact.
  - Death is censored, which is an informative competing risk.
  - Left truncation: entry needs survival to the first scan.
  - The "calibrated resistance" rests on a null ratio and an assumed f_r0 = 0.01.
- **E3 (M).** n = 130 with 108 events. The min detectable HR is 1.74, so the null (p = 0.60) is not "no effect".

### F. Process

- **F1 (H).** About 130 commits went to interval coverage, seed registries and test counts (585 tests). That is mechanics, not science.
- **F2 (H).** About 9,500 core-hours were spent on a test whose only possible outcomes were "inconclusive" or "negative in a toy world".
- **F3 (H).** `START_HERE.md`:17,25 still says EARF "built and locked, not run" and "evaluation ready on Tufts". The 12-04 result is not mentioned in START_HERE (verified, 0 mentions).
- **F4 (M).** Overclaims later withdrawn: RL 100% win rate, FNO >1000x, the 62-patient anisotropy validation.
- **F5 (M).** Sealed tests 167-173 are sequential looks at one rule family. "Post hoc mean endpoint" commit 10-25.

---

## 3. What Track C has honestly shown

1. **In its own assumed two-compartment simulator, an uncertainty-aware minimax controller did not beat its d = 0 variant.** This is pre-registered, but "inconclusive" is the right label.
2. **In a toy RT model, adding dose helps, but where the dose goes barely matters at equal dose.**
3. **MGMT shows no detectable relation to time to progression in 130 MU patients:** HR 1.11 [0.75, 1.66]. Power is too low to exclude real effects.
4. **The real-data inputs for the signal channels failed:** MRI→biology and the HGCC TMZ score.
5. **The RL "win" is a fixed schedule that moves the same dose earlier.**
6. **Nothing supports a clinical or patient-specific claim.**

---

## 4. Integration (A + B + C)

- **I1 (C).** No patient-level link exists. Track A cohorts have no MRI. Track B cohorts have no RNA. Track C has no patients. The best A–B joins are TCGA 91, Hu 25 and Ivy ≤10 (`paper/integration_data_inventory_2026-11-12.md`).
- **I2 (C).** All 4 real MRI→biology checks failed. The correlation fell from 0.61 (in-sample) to 0.35 (best of 300 tries) to 0.11 (locked). That is overfit plus winner's curse. The target (bulk Neftel MES) was chosen for convenience, not the robust Track A quantity (tumor purity / cellularity).
- **I3 (H).** EARF fuses 2 anchors whose CIs include 0, so it is mostly the no-signal controller. The result matched that.
- **I4 (H).** No track's finding has been written as an input to another track. Track B's measured noise and Track A's purity effect are never used in Track C.

**A data-feasible integration (GUESS).** Use measured quantities as inputs:
- Track B's real MRI noise (test-retest).
- Track A's real tumor-cell / purity effect sizes.
- Track C's simulator, fixed: same-controller comparator, out-of-grid truths, model-evidence weighting.

Then compute a **value-of-information ceiling**: the most any MRI or molecular signal could improve TMZ scheduling, given the noise we actually measured. That answers a real question either way.

---

## 5. Do not do

- No more HPC policy runs on the current design.
- Do not cite: the integration / EARF-vs-no-signal contrasts, per-patient rho/D from script 51, the RL "beats Stupp", or the CGGA TMZ/RT hazard ratios.
- No new policy method until the C1 and C2 controller bugs are fixed and real anchors exist.
