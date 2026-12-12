# Track B: full problem audit (2026-12-11)

**Method.** 3 independent read-only audits: science history, code and statistics, and integration/process. I spot-checked the key claims myself. Nothing was run or changed. Every number cites a file. Guesses are marked GUESS.

**Track B** means MRI growth and recurrence: PDE growth models, recurrence location, next-scan volume forecasting (VIG), probabilistic RANO, and FLAIR-to-core spatial transition.

---

## 0. The core problem in one paragraph

**Track B keeps asking "can we forecast change on these MRI scans?" when most of the measured change is label noise, and every cohort that could test it is already spent.**
- Segmentation tools disagree on follow-up change by 0.7 to 1.3 ln units (`output/rano_noise/rano_tool_dependence.json`). The best real gain found is 0.022 ln units (VIG vs persistence on LUMIERE).
- About 11 questions in about 12 weeks. Every locked real-data test failed.
- The simple baselines (last value, Gompertz) win on every cohort.
- The best question (spatial FLAIR-to-core transition) needs about 139 patients (`paper/trackB_research_roadmap_2026-12-10.md`). No open, unspent cohort that size exists.
- It also has the same unreachable finish line as Track A: a new method that beats all baselines.

---

## 1. Timeline

| # | Dates | Question | Data (n) | Result | End |
|---|---|---|---|---|---|
| 1 | 07 | Anisotropic PDE growth; "62-patient validation" | UCSF-PDGM (one timepoint per patient) | Raw-DTI anisotropy lost to isotropic in every patient. The 62-patient claim is withdrawn (CLAUDE.md) | Dropped |
| 2 | 09 to 10-05 | PDE Dice vs persistence | MU 105 GBM | +0.013 (CI -0.004 to +0.030). Anisotropic shape = geometric shape (-0.0002) (ledger 2w, 2af) | Negative |
| 3 | 10-09 to 10-16 | H-2/H-3 recurrence-location coverage | PREDICT-GBM 98; UCSF 49 | +0.009 and +0.004, CIs include 0 (ledger 2ax, 2bd) | Failed; test sets spent |
| 4 | 10-16 | H-3v volume forecast | LUMIERE 40-50 | Worse than persistence by 0.33-0.37; coverage 33-66% (ledger 2ba) | Failed; spent |
| 5 | 10-18 to 10-21 | Probabilistic RANO (noise vs 40% threshold) | MU / LUMIERE proxies | 54.5% flip rate on the 28% of pairs that survive the floor | Narrowed and dropped |
| 6 | 10-22 to 10-28 | Synthetic FK recovery, UCSD | Synthetic; UCSD 33 | Locked run crashed at pair 5. The rerun happened after outcomes were partly read (`paper/track_b_ucsd_exploratory_amendment_2026-10-27.md`) | Exposed |
| 7 | 11-03/04 | Duke FLAIR-to-core transition | Duke 33 patients, 101 windows | Scored once on a 10-mm estimand; the current code uses 2 mm (`START_HERE.md`:80,84) | Exposed, under-floor (35) |
| 8 | 11-10/11 | LUMIERE spatial gate | 28 | 7 passed registration QC; 25 needed (`paper/trackB_lumiere_registration_nogo_2026-11-11.md`) | No-go |
| 9 | 11-11 | ACRIN 6677 area forecast | 85 | Model worse than last value: 0.466 vs 0.292, p = 1.5e-5 (`paper/trackB_acrin6677_result_2026-11-11.md`) | Failed |
| 10 | 11-14 | Volume forecast, 17 tries (v1-v8, TCKS, MoE) | MU 135, UCSD, UCSF, LUMIERE | v8 was +0.221 worse on UCSF. Its regression pulls every tumor to the MU mean (`paper/trackB_problem_review_2026-11-14.md`) | 4 cohorts spent |
| 11 | 11-15 to 11-19 | VIG locked test | CFB + WAW, 181 patients | VIG -0.003 vs persistence, CI -0.052 to 0.035, p = 0.92. Gompertz best (`paper/trackB_vig_cfb_waw_result_2026-11-19.md`:11,22) | Failed |
| 12 | 11-19 | VIG-2, noise-aware, image features | 6 cohorts, development only | No candidate passed. "The bottleneck is data" (`START_HERE.md`:25) | Stop |
| 13 | 12-10/11 | Spatial transition again: measurement stress tests, outreach | Synthetic; Burdenko metadata | Burdenko 11 strict / 28 alternate vs a floor of 35. Heidelberg email bounced and was resent. Mount Sinai sent | Waiting on others |

---

## 2. Every problem

Severity: **C** = critical, **H** = high, **M** = medium, **L** = low.

### A. Goal and question

- **A1 (C).** The finish line ("new method, beats all baselines, untouched data") cannot be met. The baselines (persistence, Gompertz) win on small noisy cohorts, and no unspent cohort is large enough.
- **A2 (C).** The question drifted about 11 times. PDE Dice → recurrence coverage → volume forecast → RANO → FLAIR transition → volume VIG → transition again. The spatial primary was fixed in November, but the work kept running on volume forecasts.
- **A3 (H).** The questions were not driven by an unmet clinical need. The November plan says the question was picked "to make the Duke study ask a more biology-relevant question" (`paper/trackB_research_plan_draft_2026-11-03.md`).
- **A4 (H).** Novelty is unverified. VIG is "a new combination of known parts": one index, about 16 queries, mostly abstracts (`paper/trackB_vig_prior_art_2026-11-14.md`). For the spatial transition, close prior art exists (Bertalan 2026, Matsuda 2021, Chang 2016, Hoff 2021).
- **A5 (M).** No stopping rule. After VIG-2, 3 more development families were run on the same 6 cohorts.

### B. Data

- **B1 (C).** Every cohort is spent or exposed: MU, UCSD, UCSF, LUMIERE, CFB, WAW, Duke, PREDICT-GBM, ACRIN. MU alone was used for 14 tries.
- **B2 (C).** The spatial primary needs about 139 patients for a 5-point half-width (roadmap). Duke has 33 (exposed); Burdenko 11-28; Mount Sinai 49 (not yet received).
- **B3 (H).** Outside blockers, no fallback date:
  - Burdenko needs an NIH senior sponsor; the paperwork is only a draft.
  - Heidelberg email bounced.
  - EORTC not applied for.
  - Duke written terms not on file.
- **B4 (M).** Bad data rows. 22 of 298 UCSF rows have day values above 15,000. There is an eligibility mismatch for PatientID_0007 (ledger 2x).

### C. Labels and endpoints

- **C1 (C).** Measurement error is bigger than the effect, and it is not measured on real data.
  - Tool disagreement is 0.7-1.3 ln units vs a gain of 0.022.
  - On synthetic data, a 20-mm crop reversed a +20-point contrast to +2.9, and a 4-mm shift created +3.0 from a null (`paper/trackB_transition_measurement_result_2026-12-10.md`).
  - A ±4 mm alignment envelope left a real 20-point effect unresolved in 0/16 cases (`paper/trackB_alignment_envelope_result_2026-12-10.md`).
- **C2 (H).** Masks come from different tools in each cohort: MU automatic, LUMIERE DeepBraTumIA, CFB the project's own nnU-Net (G1 error 0.25 log units), WAW released masks. They are not ground truth.
- **C3 (H).** No adjudicated progression with dates. Pseudoprogression falls in the first 84 days (ledger 2bc). LUMIERE targets are 72-90% PD. "Recurrence" is a contrast-enhancement location, and bevacizumab confounds it.
- **C4 (H).** The MU "signal" was regression to the mean from noisy labels:
  - Small tumors "grow" and large tumors "shrink"; UCSF shows no such pattern.
  - 11 zero-outcome pairs hold 15.5% of the error.
  - log(voxels+1) turns a vanished lesion into a 4-7 unit cost (`paper/trackB_problem_review_2026-11-14.md`).
- **C5 (M).** Treatment is not modeled. A 180-day phase window mislabels on-chemo patients, and bevacizumab, TTF and surgery fields are unused (problem review #7).

### D. Code and method flaws

- **D1 (H).** Possible time leakage. Every growth model uses the actual next-scan interval (`src/track_b_vig_lumiere.py`:73-86 weights by exp(-dt/tau)). Clinicians shorten intervals when they suspect progression. Only `src/162_growth_zone_cv.py`:11-16 discloses this. The pooled VIG gain (-0.027) may be partly leakage.
- **D2 (H).** The RANO noise "bounds" are degenerate but still feed the calculator.
  - Cross-tool SD is 1.286 / 1.133 / 0.718.
  - The UPenn lower proxy is 1.88 / 0.013 / 0.000; band 2 is exactly 0.
  - `src/rano_calc.py`:46 returns brackets like [0, 0.72].
  - No CI on any MDC (`src/140_rano_tool_dependence.py`:146-148).
- **D3 (H).** The `output/rano_noise/rano_tool_dependence.json` output is stale. The script text was changed (commit 48c8850, 10-20) after the output was written (945e2ab, 10-18). The current script cannot reproduce the file. UNVERIFIED whether the file was hand-edited.
- **D4 (H).** The size band in the calculator ≠ the size band used in estimation. The calculator uses the pair geomean (`src/rano_calc.py`:42); the estimate uses the min of scan geomeans (`src/140_rano_tool_dependence.py`:134-141).
- **D5 (H).** Two PDE result sets contradict each other.
  - forecast_validation (n = 152): aniso − no_change = -0.047, Holm p 0.008.
  - pde_manifest (n = 133): +0.0094.
  - `START_HERE.md`:215 mixes two different solver runs (+0.0059 from the monotone run, +0.0106 from the other run) without naming them.
- **D6 (H).** The PDE family cannot reproduce "no change". The kill term is fixed (`run_improved_aniso.py`:88-89), and the grid minimum is at the edge in 4 of 5 folds. So the PDE loss is partly misspecification.
- **D7 (M).** Some trial-simulation hypotheses are unsatisfiable or tautological:
  - H_S3 needs medians to differ at s = 0, but they are identical (`src/141`:223-225).
  - H_S4 ignores Monte Carlo error (`src/141`:227).
  - PB1 "bias smaller at higher ρ" is true by the AR(1) algebra (`src/142`:94-105).
- **D8 (M).** The simulated tumors only grow: no response, no shrinkage, no pseudoprogression.
- **D9 (M).** Test 1 compares the previous-scan ratio with expert RANO, which is relative to nadir. 72% of pairs (309/430) are excluded non-randomly.
- **D10 (M).** Pseudoreplication. Consecutive pairs share scans; 60 band memberships come from 43 patients (`src/140`).
- **D11 (M).** PDE units. D = 0.013 mm²/day and ρ = 0.02/day are assumed. If the literature value is in cm²/day, D is 100x too small (UNVERIFIED). `src/42_anisotropic_pde.py`:543 pads with 0 but claims reflecting boundaries.
- **D12 (M).** `src/45_validation_synthesis.py`:857-928 runs t-tests on 8 synthetic "patients" with the gap built in.
- **D13 (M).** `cross_validation.py`:6 has a hard-coded Downloads path and a bare `except:` (line 38). Other cwd-relative paths: `src/43_stromal_feedback.py`:885 and `recurrence_reliability/direction_synthetic_pilot.py`:99.
- **D14 (L).** `run_improved_aniso.py` gives the aniso arm more tuning freedom than the iso arm.
- **D15 (L).** A 5,000-resample bootstrap is used for 99.4-99.6% intervals.

### E. Statistics

- **E1 (C).** Power is too low for the effects seen. About 365 patients are needed for 80% power if the gain is 0.022 (`START_HERE.md`:25). The VIG test had about 0.5 power.
- **E2 (H).** Selection: about 20 variants were viewed before the LUMIERE lock. The pooled "-0.027 (CI -0.039 to -0.014)" was chosen after the failure. It is post hoc.
- **E3 (H).** Baselines were fit with squared loss but scored with absolute error. The absolute-loss Gompertz baseline beat VIG by 0.032.
- **E4 (M).** Spent tests reused. UCSD: locked run, rerun, and a "second exposure". LUMIERE was used for H-3v, VIG and the spatial gate.

### F. Process

- **F1 (H).** Overclaims later withdrawn: the 62-patient validation; "MU gains tied to automatic-mask noise"; the Sobol "rho dominance".
- **F2 (M).** START_HERE mixes run sets and holds stale lines. The Track B status is spread across 200+ files.

---

## 3. What Track B has honestly shown

1. **Next-scan volume is hard to beat with simple rules.** Last value and Gompertz win; VIG gains -0.003 on 181 untouched patients.
2. **Segmentation and tool noise is as big as, or bigger than, real follow-up change.** This is the best-supported finding. It is a proxy: two tools, one cohort.
3. **Anisotropic PDE shape adds nothing over geometric shape** on 105 MU GBM patients.
4. **On synthetic data, 2-4 mm alignment error can create or reverse a FLAIR-to-core contrast.** This is a warning, not a measurement.
5. **About 9 locked real-data tests, all reported honestly as failed.**

## 4. A solvable Track B question with data that exists now (GUESS on usability)

**Question.** Measure the real boundary and registration error in GBM follow-up MRI, and ask how much apparent "change" or "transition" this error makes when nothing truly changes.

**Data.** QIN-GBM and RIDER Neuro (same-day repeat scans), UPENN-GBM AI vs corrected masks, and BraTS-Reg landmarks.

**Output.**
- A measured null distribution.
- A minimum detectable effect for every Track B question.
- The noise level an MRI channel really carries, which Track C needs as an input.

This needs no outcome cohort and spends no test set.

## 5. Do not do

- No more volume-forecast variants.
- No reruns on MU, UCSD, UCSF, LUMIERE, CFB, WAW, Duke or PREDICT-GBM.
- No spatial test until a cohort of at least 139 patients is in hand.
