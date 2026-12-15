# Track B new-method plan r1 (2026-12-15)

Status: DRAFT r1. Not locked. No analysis code written. Nothing below is a result. Replaces r0 (`paper/trackB_newmethod_plan_r0_2026-12-15.md`, kept unchanged).
Scope: Track B only. Track C waits until Track B is finished (user, 2026-12-15).
Method name (working): **RT-clock latent progression estimate (RTC-LPE)**. The word "adjudication" is dropped: the output is a model estimate from labels, not clinical truth.

Abstract-level framing (fixed): *a single-centre, exploratory, label-only method for estimating when progression occurred from a sequence of reader response labels and visit dates, built for retrospective curation of benchmark and trial-dataset labels. It is not a bedside tool. The author saw marginal counts of this cohort before writing the plan.*

## 0. What changed from r0, and why

| r0 problem (reviewer / red team) | r1 change | Section |
|---|---|---|
| Ps label unmapped; possible hindsight leak | Label dictionary from the locked loop-5 mapping; Ps handled under 3 pre-set codings; Ps assumed retrospective | 5 |
| 17/57 cited "per task note", n=100 vs n=83 | Cited to audit file key `B2`; all calibration targets recomputed on n=83 from labels and dates only (no death column) at step L0 | 6, 9 |
| Estimand mismatch (date accuracy vs OS discrimination) | Primary estimand = progression-date accuracy, tested in simulation with known truth. Real-data OS is a pre-specified estimation + non-inferiority analysis, not superiority | 1, 7, 12 |
| OS underpowered | Power step P1 is a gate before lock; "beats on OS" removed from the headline | 10, 12 |
| Asymmetric censoring (deaths always after last scan) | One risk-set rule for all: membership at s depends only on imaging dates; S2 co-primary | 7, 11 |
| C-index under-specified | Per-landmark Uno C, fixed weights, KM censoring model, ties = 0.5, patient bootstrap | 7 |
| Simulation calibrated with an OS link from Burdenko | OS link set from literature only; no Burdenko label-OS quantity enters the simulation | 9 |
| Simulator shares the model's structure | Misspecified truths are >= half the cells; win required there; well-specified cells reported separately | 9, 12 |
| Identifiability (b and Weibull shape on one clock) | Pre-lock recovery study at n=83 with the real visit pattern; pre-set fallback | 3, 13 |
| Baselines incomplete / unfairly tuned | Mandatory: msm with time-since-RT covariate on misclassification; joint model (joineRML); landmark penalized Cox on label-history features; matched-hazard ablation; all models scored on continuous P(Prog) | 5 |
| Part C untestable on real data | Grid limited to observed 5th-95th percentile gaps; labelled simulation-only; removed from the main novelty weight | 3C, 4 |
| Novelty check incomplete | L1 is a hard gate with a named query list and a prior-art table; Neal 2013 added as adjacent prior art | 4, 13 |
| No clinically interpretable output | Net reclassification at 90/180 d vs RANO 2.0 approximation, per 100 patients, plus median date shift | 7 |
| Era confound | Corrected: TCIA states treatment 2014-2020; file dates are shifted, so "2008" is not a calendar year | 6 |

## 1. Question and estimand

Question: from reader response labels and visit dates alone, does a latent-state model with a radiotherapy-clock pseudoprogression (PsP) term date progression more accurately than label-only approximations of fixed response rules and existing latent/joint models?

- **Primary estimand (E1):** mean absolute error, in days, between the estimated progression date and the true progression date, and landmark classification accuracy of "progressed by s", under known truth. Only a simulation can measure this, because no real progression date is known. E1 is therefore tested in simulation (section 9), including truths that do **not** share the model's structure.
- **Real-data estimand (E2), exploratory:** the difference in landmark OS discrimination (per-landmark Uno C) between the method and each comparator. OS is an indirect check: a method that dates progression better should, other things equal, separate later survival at least as well. E2 cannot prove date accuracy (a method can track prognosis without dating progression correctly). E2 is analysed as **estimation with a pre-specified non-inferiority margin**, not superiority (section 12).
- **Real-data estimand (E3), non-OS:** cross-fitted calibration of the filtered P(Prog at visit k) against the label at visit k+1 and k+2 (section 8). This gives real-data support that the simulation cannot produce.
- **Clinically readable output (E4):** at s = 90 and 180 d, how many of 100 patients change progression status relative to the RANO 2.0 label-only approximation (B4), split into "called progressed by B4, not by method" and the reverse, plus the median shift of the progression date in days, with bootstrap CIs. Without a gold standard these are reclassifications, not "false calls avoided"; they are not described as avoided errors.

## 2. User (re-scoped)

Supported use: retrospective curation of benchmark and trial-dataset progression labels (for example, Burdenko is used as ground truth by imaging ML papers; the locked audit found 44.4% of first progression labels contradicted at the next visit, see section 6). Possible further user: trial statisticians running sensitivity analyses of PFS dating.

Not supported: bedside decisions, treatment change, prospective scan timing. Part C (interval policy) is hypothesis-generating until tested prospectively.

Unmet: no clinician, trial statistician or central-review group has been consulted. Step L1b (section 13) asks for brief written input from one neuro-oncologist or trial statistician on whether a label-only estimate and an interval curve would be used for dataset curation or PFS sensitivity analysis. If none is obtained before lock, the plan says "user need not externally confirmed" wherever the user is named.

## 3. Method (RTC-LPE)

A. Latent-state model
- Continuous-time hidden process NonProg -> Prog (Prog absorbing for imaging). Death is not in the likelihood (OS never enters the fit).
- Emission: P(observed P | NonProg, t) = logistic(a + b * f(t)); t = days since RT end; f(t) = exp(-t/90) primary, piecewise 0-84 / >84 d secondary. P(observed non-P | Prog) = c.
- Hazard NonProg -> Prog: Weibull in time since RT end (shape k, scale lambda).
- Optional covariate, pre-specified: MGMT status (methylated / unmethylated / missing as its own level) on b, because MGMT methylation is a reported PsP risk factor. Primary model without it; with it as a secondary model.
- Fit: maximum likelihood, forward algorithm (Python), checked against R `msm` on the b = 0, k = 1 special case on simulated data (agreement of log-likelihood to 1e-4).
- **Identifiability gate (pre-lock, L3b):** 500 simulated cohorts with n = 83 and the real post-RT visit-count distribution (27 with 2 visits, 24 with 3, 32 with >= 4; datacheck key `POP_post_rt_visit_count_distribution`). Report bias, RMSE and 95% coverage for a, b, c, k, lambda, and the share of fits at a boundary or not converged. Fallback rules, fixed now: if coverage for k < 0.85 or > 10% non-convergence, fix k = 1 (exponential hazard, PsP term kept); if coverage for b < 0.85, use the piecewise f with one parameter. In the real run, report the share of cross-fit folds that fail; a failed fold uses the fallback model for that fold.

B. Output (no future data at a landmark)
- At landmark s, only visits <= s. Output = filtered P(Prog at s), continuous (primary model predictor). A binary call at 0.5 is secondary and is used only for E4. Smoothed (retrospective) dates are descriptive.

C. Confirmation-interval policy (simulation-only)
- After a first P at t1, choose delay d to minimise L(d) = w * E[detection delay | Prog] + (1 - w) * P(false progression call | NonProg), w in {0.25, 0.5, 0.75}.
- Grid of d restricted to the 5th-95th percentile of observed post-RT gaps (computed at L0 from dates only; the pooled median gap is 77.5 d, audit file `data_quality.population_median_gap_days`), step 7 d. No extrapolation outside it.
- Compared with fixed 28 d (mRANO), 4 wk (RANO 2.0 early window), 4-8 wk (iRECIST), 12 wk (iRANO).
- On real data d* is not reported as guidance. It is reported only as the model's curve, labelled "simulation-validated, not clinically tested".

## 4. Novelty: claim, evidence, limits

Honest position now: the statistical components are standard. msm already allows covariates on misclassification probabilities (Jackson & Sharples 2003; Titman & Sharples 2010, PMID 19654169), so "a time-since-RT covariate on misclassification" alone is reducible to msm and is run as baseline B10b. What is not reducible to msm with a time covariate, and is the claimed contribution:
1. a semi-Markov (RT-clock Weibull) progression hazard jointly with an RT-clock PsP emission, fitted to RANO-type reader labels;
2. filtered, landmark, future-free progression estimates validated against OS and against next-visit labels;
3. a decision-theoretic confirmation-interval curve from the same model (simulation-only, minor weight).
If L1 finds (1) published, the claim becomes "new application and validation", and the user's uniqueness rule is not met; the plan then stops and is re-planned.

Prior-art table (to be completed at L1; cells marked ? are unverified):

| Work | Data | Latent state | RT-clock PsP term | OS validation | Interval policy | Level read |
|---|---|---|---|---|---|---|
| msm (Jackson & Sharples 2003); Titman & Sharples 2010 | panel data, non-oncology | yes | no (covariates possible) | no | no | abstract |
| Neal et al. 2013, PMID 23400596 (minimal growth model) | tumour volumes from images | no (kinetic) | implicit | yes (prognostic) | no | title/abstract snippet |
| Youssef et al. JCO 2023, PMID 37027809 | rule-vs-OS | no | no | yes | no | abstract |
| Heugenhauser et al. NOA 2026, PMC12986764 | rule-vs-OS, volumetric | no | no | yes (PFS-OS rho) | no | abstract, unverified numbers |
| Ji et al. Neuro-Oncol 2021, PMC8099465 | surveillance interval | ? | no | ? | surveillance, not confirmation | abstract |
| STRIDE, arXiv 2610.08848 | Burdenko images | ? | ? | not in abstract | no | abstract only, unverified |
| Joint latent-class models (lcmm, Proust-Lima) | longitudinal markers + event | yes (classes) | no | event | no | not yet searched |
| Cheung 2022, Ramakrishnan 2023, Park 2024 | ? | ? | ? | ? | ? | not located |

Evidence so far: r0 screened about 78 records at abstract level; one further web search on 2026-12-15 (query: hidden Markov misclassification + pseudoprogression + progression dating) returned general PsP reviews, Neal 2013 and a generic misclassification-HMM thesis, no HMM on RANO labels. This is not evidence of novelty; it is a starting point.

All novelty wording in any output is conditional on L1 and must carry the line "prior-art search completed on <date>, full texts of N papers read; unverified items: ...".

## 5. Labels and baselines

### 5.1 Label dictionary (from the locked audit mapping, `paper/trackB_plan_loop5_2026-12-14.md` section 4; `src/trackB_label_lookup.json`)

| Code | Raw label (first-named rule) | Meaning here |
|---|---|---|
| P | progression | progression call |
| Ps | pseudo progression | pseudoprogression label |
| D | distant progression | distant progression |
| X | response, stable (and "response, ..." / "stable, ..." under first-named) | non-progression |
| U | blank / other | skipped |

The source does not document when a Ps label was assigned. A Ps call is normally made after later scans, so it may carry hindsight. Codings, all pre-specified, every method run under each:
- **C1 (primary): Ps = P** (scan was read as suspicious when acquired; the later reclassification is discarded). This removes the hindsight from the input.
- C2: Ps = X (uses the possibly retrospective label; reported as an upper-information sensitivity, flagged as possible leakage).
- C3: Ps held out of the input and coded as P; then used only in E3 as a reference ("did the model give low P(Prog) at visits labelled Ps?"). Descriptive.
- D = P in all primary analyses; D as separate (dropped) in a sensitivity.
- Visits on or before RT end (12 in the audit population, audit `data_quality.visits_on_or_before_RT_end`) are excluded from every method; the 3-week post-RT first scan (TCIA note, datacheck `tcia_notes.first_fup`) is included and falls in the high-PsP window.

### 5.2 Comparators (identical patients, visits, landmarks, codings)

All rule baselines are **label-only rule approximations** (no clinical status, steroids, or non-enhancing disease). They are not RANO as practised.

| # | Comparator | Definition |
|---|---|---|
| B1 | Raw first-P | first P |
| B2 | RANO 2010 approx. | ignore P before RT end + 84 d |
| B3 | mRANO approx. | P confirmed by P >= 28 d later; backdated; reset on X |
| B4 | RANO 2.0 approx. | P before +84 d needs confirming P >= 28 d later; after, accepted |
| B5 | iRANO approx. | P within 182 d needs P >= 84 d later |
| B6 | iRECIST-style | confirmation 28-56 d |
| B7 | imRECIST-style | first P never followed by X (within visits <= s) |
| B8 | Last-label | last label <= s is P |
| B9 | Sustained | >50% of visit + next 2 are P |
| B10 | Plain msm | constant hazard, constant emission |
| B10b | msm + time-since-RT covariate on misclassification | closest existing latent method; same f(t) |
| B10c | Matched-hazard ablation | Weibull hazard, no PsP term (b = 0) |
| B11 | Dawid-Skene-style latent class | no time order |
| B12 | Joint model (joineRML or JM) | longitudinal binary label (logistic mixed model in time since RT) linked to a progression-proxy event; settings fixed at L2 |
| B13 | Landmark penalized Cox on label-history features | features at s: number of P, last label, time since first P, time since RT, visit count; ridge penalty chosen by inner CV within training folds |
| B14 | RTC-LPE with constant hazard | isolates the Weibull term |

Fairness: all model comparators (B10-B14 and RTC-LPE) are scored on their continuous output, use the same 5-fold patient-level cross-fitting with identical folds, and get the same MGMT secondary variant where the software allows. Rules output binary calls; for C-index, ties count 0.5 for every method.

[V] rule details (RANO 2010 dating, mRANO missing confirmation, RANO 2.0 window, iRANO window) are checked against the primary papers at L2, with page/section logged.

Not run, stated as limits: STRIDE and image-based models (no image access; compared in a fixed capability table only); hmmTMB/LMest (covered in function by B10b).

## 6. Data

- File: `data/external/burdenko_clinical.csv` (180 rows). Images not used.
- Locked audit (not re-run): `output/trackB_audit_result_2026-12-13.json`, population n = 100. Key `B1`: 12/27 first P labels followed by X at next visit (0.444, 95% CI 0.255-0.647). Key `B2`: 17/57 first suspicious visits labelled Ps (0.298, 95% CI 0.184-0.434). Key `b2_exposure_status`: "possibly exposed".
- Analysis population (`output/trackB_newmethod_datacheck_2026-12-15.json`): IDH-negative, RT end present, >= 2 post-RT visits, n = 83 (key `POP_idhneg_rt_ge2_post_rt_visits`); 36 deaths, 47 blank (`POP_deaths_nonblank`, `POP_blank_death`); all 36 deaths after the last imaging visit (`POP_death_after_last_fup`); landmark 90 d: 77 at risk, 36 deaths after; 180 d: 60 at risk, 33 deaths after.
- The n = 100 vs n = 83 difference: the audit used IDH-negative with >= 1 post-RT visit (100, datacheck `idhneg_rt_ge1_post_rt_visit`); the method needs >= 2. At L0 a script recomputes on n = 83, from label and date columns only (death column not loaded): the B1-type contradiction rate, the Ps share, visit-gap percentiles, first-P timing. Output: `output/trackB_newmethod_L0_marginals_<date>.json`. These, not the n = 100 values, calibrate the simulation.
- Era: dates are shifted per patient (datacheck `note_dates`); TCIA states treatment at Burdenko 2014-2020 (datacheck `tcia_notes.treated`). r0's "data up to 2008" was a misreading of shifted dates. Second-line treatment is not recorded; this confounds OS (section 11).
- Blank death: undocumented (datacheck `blank_death_meaning`). Step L1c: one written query to the TCIA helpdesk about blank AnonymDeath and follow-up end; reply or no reply is logged.
- External cohort: none with labels + dates + OS is available; spent cohorts are not test sets. Title and abstract state "single cohort; generalisation not tested".

## 7. Real-data benchmark (E2, E4)

- Clock: RT end. Landmarks s = 90 and 180 d (fixed).
- **Risk set (same for everyone):** patient included at s if their last imaging visit is >= s. Death dates do not affect membership. Counts at each landmark under this rule are computed at L0 from dates only and reported; r0's "last contact = max(visit, death)" rule is dropped because deaths always follow the last scan (datacheck `gap_last_fup_to_death_days_median_iqr_min_max`, median 197.5 d).
- Outcome: OS after s. Death observed if present; blank censored at last imaging visit (S1) — see section 11 for co-primary S2.
- Metric: Uno C at each landmark separately, truncation tau = s + 540 d, IPCW from a Kaplan-Meier censoring model, ties in predictor = 0.5. Pooled C = mean of the two landmark C values (weights 0.5/0.5, fixed). Inference: paired bootstrap over patients (not rows), 2000 resamples, seed fixed at lock.
- Secondary: time-dependent AUC at s + 365 d where >= 10 events; calibration slope of continuous P(Prog) vs next label; matched literature metric: per-rule PFS-OS Spearman rho in this cohort, reported alone, not placed in a table next to other cohorts' values.
- E4: reclassification table vs B4 at s = 90 and 180 d, per 100 patients, with bootstrap CIs; median date shift in days.
- Shared-time circularity check: repeat E2 excluding deaths within 60 d after s.

## 8. Real-data non-OS check (E3)

Cross-fitted filtered P(Prog at visit k) (visits <= k only) against the label at k+1: calibration slope, intercept and Brier, for RTC-LPE, B10, B10b, B10c. Pre-specified expectation: if the PsP term is real, RTC-LPE should be better calibrated for early (< 84 d) P labels. Weak point: the next label is noisy; this checks agreement with readers, not truth. Under coding C3, report mean P(Prog) at Ps-labelled visits vs P-labelled visits (descriptive).

## 9. Simulation (E1; known truth)

- Calibration only from L0 marginals (n = 83, labels and dates, no death column).
- OS link from literature, not Burdenko: hazard ratio for death after progression set from a published GBM source located at L2 (candidate: trial-level/individual PFS-OS analyses; citation and value logged before any run). Values {lower, central, upper} of the published range. If no source is found, OS is omitted from the simulation and simulation reports only E1.
- Cells (fixed now). Truth families:
  - W (well-specified): RT-clock PsP decay + Weibull hazard. 
  - M1 no PsP (b = 0); M2 step-change hazard at 6 months; M3 PsP depending on MGMT; M4 reader-dependent error (two reader types, different c); M5 informative visit scheduling (shorter gap after P); M6 PsP decay with a different shape (linear to zero at 120 d).
  - Each family x c in {0.05, 0.15, 0.30} x n in {83, 500}. Misspecified cells = 6 of 7 families, i.e. 36 of 42 cells.
- 1000 replicates per cell, seeds registered. All comparators on identical data.
- Estimands: progression-date MAE and bias; landmark accuracy; Brier; for part C, regret of d* vs the oracle d.
- Full grid reported in one pre-written table whatever the outcome; W cells shown separately from M cells.

## 10. Power (gate P1, before lock)

In simulation at n = 83 with L0 visit patterns and the literature OS link: probability that the 95% CI of pooled Delta C excludes 0 for true Delta C = 0.03, 0.05, 0.08; and the bootstrap SE of pooled C. Rough expectation from r0: SE about 0.04-0.05, so power for 0.05 is likely < 50%.
- Rule fixed now: if power for Delta C = 0.05 is < 80%, E2 has no superiority test at all; it is estimation plus the non-inferiority test below.
- Non-inferiority margin: delta = 0.05 (a C-index difference of 0.05 is used here as the minimal important difference for a prognostic separation; justification logged at L2 with a citation, or the margin is labelled "author-chosen"). If the simulated 95% CI half-width at n = 83 exceeds 0.10, E2 is reported as estimation only, with no non-inferiority claim.

## 11. Censoring and death data

- S1: blank = censored at last imaging visit.
- **S2 (co-primary): patients with a death date or last imaging visit > 365 d after RT end** (blank-death patients with > 365 d: 20 in all IDH groups, datacheck `blank_death_with_last_fup_gt_365d_after_rt`; n = 83 subset counted at L0).
- S3: IPCW with visit count and imaging follow-up.
- S4: tipping point: assign deaths to blank patients at last visit + {90, 180, 365} d.
- Governing rule: E2 conclusions are stated only if S1 and S2 agree in direction and NI status. If S4 changes the NI conclusion at the 180 d or 365 d assignment, the result is labelled "not robust to missing-death assumptions". S4 is always reported.
- Second-line therapy is unrecorded; post-progression survival differences are possible. Sensitivity: post-progression survival (from each method's progression date) reported descriptively.

## 12. Decision rules (fixed; no additions after the real run)

- **Success (method result):** in simulation, RTC-LPE has lower progression-date MAE than **every** comparator (including B10b, B10c, B12, B13) in >= 2/3 of the 36 misspecified cells, AND in the W cells; AND on real data E2 non-inferiority vs B4 and B10b holds (CI lower bound of Delta C > -0.05) under S1 and S2; AND E3 calibration slope for RTC-LPE is closer to 1 than B10b's.
- **Partial (capability, simulation-only):** simulation criterion met, real-data NI not met or E2 estimation-only. Wording allowed: "in simulation, dates progression more accurately than existing label-only methods; real-data OS evidence inconclusive". Never in a headline as "validated".
- **Failure:** simulation criterion not met, or B10b/B10c match RTC-LPE (then the PsP term or Weibull hazard adds nothing). Report as negative; Burdenko is spent for this question; re-plan.
- Pre-written result templates for all three outcomes are added at L5. Under failure, the locked audit (label inconsistency) remains the standalone Track B contribution.
- Part C is reported under any outcome as simulation-only and does not count toward success.

## 13. Lock steps (binding order)

- L0: dates/labels-only marginals on n = 83 (no death column); risk-set counts under section 7 rule.
- L1 (novelty gate): logged queries with hit counts on PubMed, Europe PMC (full text), Google Scholar, arXiv/medRxiv, GitHub: "hidden Markov" AND (RANO OR RECIST); misclassification AND "tumor response"; msm AND (glioma OR "progression-free survival"); pseudoprogression AND (latent OR "time-varying"); "confirmation scan" AND interval AND optimi*; joint latent class AND imaging progression; PFS measurement error interval censoring. Full text of the 5-10 closest papers (must include Youssef 2023, Heugenhauser 2026, Ji 2021, STRIDE, Neal 2013, Titman & Sharples 2010). Locate or rule out Cheung 2022, Ramakrishnan 2023, Park 2024. Complete the section 4 table. Add Heugenhauser, Youssef, Ji, STRIDE numbers to the citation-check file with source passage, or mark "abstract-level, unverified" wherever they appear.
- L1b: request written input from one neuro-oncologist or trial statistician (user to choose and send; Claude does not send messages). L1c: TCIA query on blank death (user to send).
- L2: verify [V] rule details in primary RANO 2010, mRANO, RANO 2.0, iRANO papers; fix B12 settings; locate literature OS link; justify NI margin.
- L3: code; unit tests per rule on hand-made sequences; msm agreement check. L3b: identifiability gate (section 3A).
- L4: simulation + P1. Write numbers into r2.
- L5: freeze r2 + code; SHA-256 (LF) of plan, code, CSV; public tag `prereg-trackB-newmethod-<date>`. Frozen-list clause: every comparator, landmark, margin, coding and sensitivity rule is as written in r1/r2; any L2/L4 decision is logged with date and file hash before L6, and none may depend on real-data OS results.
- L6: real Burdenko run once.

## 14. Exposure disclosure

- Seen: data-check counts (section 6); locked audit results B1 12/27 and B2 17/57 (B2 status "possibly exposed", audit key `b2_exposure_status`; see `paper/trackB_exposure_note_2026-12-13.md`).
- r0 cited "96/40/33/78 death-related counts" without a source file. No file was located for them in this revision; they are removed. 78 = deaths in all 180 patients (datacheck `death_nonempty`).
- Not computed: any association between labels, rules or model outputs and OS on Burdenko.
- Status: light pre-registration after exposure to marginals; stated in every write-up.

## 15. Weakest points (state next to every result)

1. Real data: 83 patients, 36 deaths; E2 is likely estimation-only.
2. The main accuracy evidence (E1) is simulation; truths are author-designed, though most are misspecified.
3. Labels only; rule comparators are approximations.
4. Ps timing undocumented; primary coding discards it.
5. Blank death meaning unknown; deaths always follow last scan.
6. Single centre, no external cohort; second-line therapy unrecorded.
7. Novelty unverified until L1; components are standard statistics.
8. STRIDE (image-based) not comparable on score.
9. Part C is simulation-only, not clinical guidance.
10. No external user confirmation yet (L1b).
