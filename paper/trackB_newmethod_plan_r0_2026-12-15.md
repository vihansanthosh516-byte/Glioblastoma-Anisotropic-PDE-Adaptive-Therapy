# Track B new-method plan r0 (2026-12-15)

Status: DRAFT r0. Not locked. No analysis code written. Nothing below is a result.
Scope: Track B only (MRI progression). Track C waits until Track B is finished (user, 2026-12-15).

## 1. Question

From the RANO-style label sequence and visit dates alone (no images), can a model that knows pseudoprogression (PsP) fades with time since radiotherapy (RT) give a progression time that tracks overall survival (OS) better than the fixed rules used today (RANO 2010, mRANO, RANO 2.0, iRANO, iRECIST-style, raw first-PD, last-label, plain msm)? And, from the same model, what confirmation-scan interval after a first suspicious scan gives the best trade-off between detection delay and false progression calls?

## 2. User

- Trial statisticians and central-review teams who must date progression in GBM trials with only reader labels.
- Neuro-oncology teams deciding when to repeat an MRI after a suspicious post-RT scan.
- Dataset curators who need to flag inconsistent benchmark labels (the locked audit shows this is a real problem; section 6).

## 3. The method (name: PsP-HMM-OS)

Three parts. Each part alone is not new; the claim is the combination and its use (section 4).

A. Latent-state model.
- Continuous-time hidden Markov model, states NonProg -> Prog (Prog absorbing for imaging). Death is NOT in the model in the primary analysis (keeps OS out of the fit; circularity control).
- Emission: P(observed PD | NonProg, t) = logistic(a + b * f(t)), where t = days since RT end and f is a pre-specified decreasing function (primary: f(t) = exp(-t/90); sensitivity: piecewise 0-84 d / >84 d). This is the PsP term. b < 0 is expected but not forced.
- P(observed non-PD | Prog) = constant c (missed or "stable" reads of true progression).
- Transition hazard NonProg -> Prog: Weibull in time since RT end (semi-Markov in RT clock; plain msm assumes constant hazard).
- Fit: maximum likelihood, R `msm`-compatible likelihood re-implemented in Python (forward algorithm), checked against `msm` on the constant-emission special case.

B. Adjudication output (no future data at landmark).
- At landmark s, use only visits <= s. Report filtered P(Prog at s). Adjudicated progression = P(Prog at s) >= 0.5 (threshold pre-specified; no tuning).
- Retrospective (smoothed) dates are reported only as a secondary, descriptive output.

C. Confirmation-interval policy.
- After a first PD at time t1, choose delay d (grid 14-182 days, step 7) for the confirmation scan to minimise expected loss L(d) = w * E[detection delay | true Prog] + (1 - w) * P(false progression call | NonProg), computed from the fitted model (posterior predictive), for w in {0.25, 0.5, 0.75} pre-specified.
- Output: d*(t1) as a function of time since RT end. Compared against fixed 28 d (mRANO), ~4 wk within 12 wk (RANO 2.0), 4-8 wk (iRECIST), 84 d (iRANO).
- This part can be tested only in simulation (section 9). Burdenko visit timing is observational; d* on real data is a model extrapolation, stated as such.

## 4. Novelty claim, evidence, limits

Claim (conditional): No published method was found that (i) fits a misclassification HMM to glioma response-label sequences with a time-since-RT PsP emission, (ii) validates the adjudicated progression against OS with landmark, non-future-information scoring, and (iii) derives a confirmation-scan interval from that model.

Evidence logged (prior-art search 2026-12-15, ~78 records screened, abstract or indexed-passage level only; 3 web + 6 research-index queries):
- Misclassification HMM methods exist and are not new: Jackson & Sharples 2003 (msm), Bureau 2003, Titman & Sharples 2010 (PMID 19654169). Applications found: cardiac allograft vasculopathy, HPV/CIN, cirrhosis, HCC. None on RANO/RECIST labels.
- Rule-vs-OS comparisons exist (design not new): Youssef et al. JCO 2023 (PMID 37027809); Heugenhauser et al. Neuro-Oncol Adv 2026 (PMC12986764; n=137; PFS-OS Spearman rho mRANO 0.70, RANO 2.0 0.66, RANO 0.50). These are the reference numbers, from a different cohort and volumetric reads, so not directly comparable.
- Surveillance-interval optimisation exists, confirmation-interval optimisation not found: Ji et al. Neuro-Oncol 2021 (PMC8099465), 7.4-week surveillance for IDH-wt GBM to 120 weeks.
- Direct competitor on the same cohort: STRIDE, arXiv 2610.08848 (image-based, Burdenko, macro AUC 0.816). Needs images; trained/scored on the same labels the audit found inconsistent; no OS validation reported in the abstract. Must be cited. We cannot run it (no image access), so we compare on capability, not on score.

Limits of the novelty check (must be stated wherever novelty is claimed):
- No full text read for any of the 5 closest papers. NOT DONE.
- No Europe PMC REST, PubMed E-utilities, Google Scholar, or GitHub search. NOT DONE.
- Cheung 2022, Ramakrishnan 2023, Park 2024 not located. UNVERIFIED.
- Lock step L1 (section 13) requires these to be done before any novelty statement is final. If any of them reports a misclassification HMM on glioma response labels, the claim drops to "application with time-varying PsP emission + interval policy", and if that too exists, the plan stops and is re-planned.

What is honestly new if the check holds: the application, the RT-time PsP emission, the filtered-landmark OS validation of a latent adjudicator, and the confirmation-interval policy. The statistics are standard.

## 5. Baselines (all on identical patients, visits and landmarks)

t0 = RT end. Labels L_k at visit dates t_k > t0. "Non-PD" = SD, PR, CR (and any non-PD code in the file). Every rule below is a label-only approximation; clinical decline, steroid dose and outside-field enhancement are not in the data. At landmark s, every rule sees only visits <= s; a PD awaiting confirmation at s counts as NOT progressed (primary) and as progressed (sensitivity).

| # | Rule | Operational definition |
|---|---|---|
| B1 | Raw first-PD (Macdonald-style) | First PD label. |
| B2 | RANO 2010 | Ignore PD at t < t0+84 d; first PD at t >= t0+84 d. |
| B3 | mRANO | PD is preliminary; confirmed if next scan >= 28 d later is PD; backdated to preliminary date; reset if next scan non-PD. Missing confirmation: censor (primary) / count (sensitivity). |
| B4 | RANO 2.0 | PD at t < t0+84 d needs next scan >= 28 d later = PD (backdated); PD at t >= t0+84 d accepted at once. |
| B5 | iRANO | PD within t0..t0+182 d needs PD at >= 84 d later (backdated); after that, accepted at once. Clinical decline assumed absent. |
| B6 | iRECIST-style | First PD = iUPD; iCPD if next scan 28-56 d later is PD; reset on non-PD. Next scan > 56 d: treat as confirmation (primary) / censor (sensitivity). |
| B7 | imRECIST-style | First PD never followed by non-PD. Uses future labels; at landmark only visits <= s. |
| B8 | Last-label | Progressed if last label <= s is PD; date = first PD of terminal PD run. |
| B9 | Sustained (MS-style) | First PD where > 50 % of that visit plus next m visits are PD; m = 2 (primary), 3. |
| B10 | Plain msm | 2-state misclassification HMM, constant hazard, constant emission, no covariates; filtered P(Prog) >= 0.5. |
| B11 | Latent class (Dawid-Skene-style) | Labels conditionally independent, no time order; P(ever Prog) >= 0.5. |
| B12 | Ablation: PsP-HMM without RT-time emission term (b = 0) but with Weibull hazard | Isolates the PsP term. |
| B13 | Ablation: PsP-HMM with constant hazard | Isolates the Weibull term. |

Every [V]-marked detail from the methods scout (RANO 2010 dating of persisting early PD; mRANO missing-confirmation; RANO 2.0 window; iRANO window) must be checked against the primary paper text before lock (L2). Each check is logged in the lock file with the page/section.

Not run (stated, not hidden): STRIDE and any image-based model (no image access); joint longitudinal-survival models (JM/joineRML) and Bayesian CT-HMM tools (hmmTMB, LMest) are candidate extra baselines; decision at L2 whether to add them. If not added, say so as a limit.

## 6. Data and n

- File: data/external/burdenko_clinical.csv (180 rows). Images not used.
- Locked prior result (not re-analysed, not a test set): output/trackB_audit_result_2026-12-13.json. B1: first-progression labels contradicted at next visit in 12/27 (estimate 0.444). PsP share of first suspicious visits: 17/57 (per task note; read from the same file at lock). Audit population there: n=100.
- Data check: output/trackB_newmethod_datacheck_2026-12-15.json (script src/trackB_newmethod_datacheck.py).
  - Analysis population (RT end present, IDH negative, >= 2 post-RT visits): n = 83; >= 3 visits: 56.
  - Deaths in population: 36 of 83; 47 blank AnonymDeath. All death dates fall after the last imaging visit.
  - Median RT end -> last imaging visit 183 d (IQR 110-325). Reverse-KM median follow-up 502 d (blank = censored).
  - Landmark 90 d: 77 at risk, 36 deaths after landmark. Landmark 180 d: 60 at risk, 33 deaths.
- Spent cohorts (MU, UCSD, UCSF, LUMIERE, CFB, WAW, Duke, PREDICT-GBM, ACRIN 6677) are not used as test sets.
- No external validation cohort with labels + dates + OS is currently available. This is a blocker for any generalisation claim; search continues in parallel (human tissue/patient data only).

## 7. Primary benchmark (non-circular, OS)

Design: landmark analysis, clock = RT end.
- Landmarks s = 90, 180 d (primary pair, pre-specified). 270 and 365 d reported only if >= 20 deaths after s.
- Included at s: alive and under observation at s (last contact = max(last visit, death) > s).
- Predictor: binary progressed-by-s from each method (rules: section 5; PsP-HMM and B10/B11: filtered P(Prog at s) >= 0.5). Secondary predictor for models: continuous P(Prog at s).
- Outcome: OS after s; blank death = censored at last imaging visit (primary assumption, section 11).
- Primary metric: Uno IPCW C-index of progressed-by-s for OS after s, truncated at s + 540 d, pooled across s = 90 and 180 via a stacked (super-landmark) Cox model with landmark strata. One pooled number per method.
- Secondary: Heagerty cumulative/dynamic AUC at s + 180 d and s + 365 d (only where >= 10 events by that time); landmark Cox HR; IPCW Brier.
- Circularity controls:
  1. Death never enters the HMM likelihood.
  2. HMM parameters cross-fitted: 5-fold, patient-level; each patient's filtered posterior uses parameters fitted without that patient's fold. Folds seeded and fixed at lock.
  3. Only visits <= s used (no smoothing, no future confirmation).
  4. Threshold 0.5 fixed; no tuning on OS.
- Inference: paired patient-level bootstrap (2000 resamples, seed fixed at lock) of Delta C = C(PsP-HMM) - C(baseline) for each baseline. Report 95 % percentile CI. Main comparators for the decision rule: B4 (RANO 2.0), B3 (mRANO), B10 (plain msm).

## 8. Second (non-OS) check: next-visit consistency

Not used for the decision rule; reported as supportive. For patients with a PD label followed by >= 1 later visit, how often does each method's "progressed" call at the PD visit agree with the method's own status one visit later (self-consistency), and with the label one visit later. Weak point: the next label is itself noisy.

## 9. Simulation validation (known truth; separate from the real test)

Generator calibrated to Burdenko marginals only (visit gaps, visit counts, first-PD timing distribution, 12/27 contradiction rate, 17/57 PsP share, OS link). Calibration uses descriptive summaries; no method is tuned on the real OS.
- Truth: Weibull time to Prog from RT end; transient PsP false-PD probability decaying with time since RT; non-PD|Prog error c; visit times resampled from empirical gaps with optional state-dependent visit intensity; OS hazard = baseline Weibull x exp(beta * 1[Prog]); informative dropout scenario.
- Grid: PsP strength (3 levels), c (0.05, 0.15, 0.30), visit spacing (empirical, x0.5, x2), n (83, 180, 500, 2000).
- Misspecified truths (required): PsP not decaying (b = 0 truth); semi-Markov progression; MGMT-dependent PsP; differential error by visit spacing; informative scheduling.
- Replicates: 1000 per cell, seeds pre-registered. All 13 methods on identical simulated data.
- Estimands: progression-date bias and MAE vs truth; landmark sensitivity/specificity/Brier; OS C-index vs an oracle using true progression; for part C, Pareto front of expected detection delay vs false-call rate across d, and regret of d* vs the oracle-best d.
- Compute: est. well under the ~9,500 CPU-h HPC budget (forward-algorithm fits are seconds); exact estimate measured on a 10-replicate pilot before launch and logged.
- Simulation results are never relabelled as real-data confirmation.

## 10. Statistics and power (honest)

- 36 deaths in 83 patients; 33 deaths after the 180 d landmark (data-check file). C-index SE at this size is roughly 0.04-0.05 (rule-of-thumb, to be replaced by bootstrap SE from the simulation at n = 83 before lock). Differences between rules of < ~0.05 are likely not detectable.
- Pre-lock power step (P1): in the simulation at n = 83, report the probability that the paired-bootstrap 95 % CI for Delta C excludes 0 when the true Delta C is 0.03, 0.05, 0.08. This number goes in the lock file before the real run.
- If power for Delta C = 0.05 is < 50 %, the real-data OS comparison is declared underpowered in advance, and the real-data result is reported as "non-inferiority / descriptive", not superiority.
- Multiplicity: one primary comparison set (PsP-HMM vs B4, B3, B10). Others descriptive.

## 11. Missing death data (sensitivity, all reported)

Blank AnonymDeath meaning is not documented (TCIA page says only that death date is available for 78 patients).
- S1 (primary): blank = alive, censored at last imaging visit.
- S2: restrict to patients with last contact > 365 d after RT end or a death date.
- S3: inverse-probability-of-censoring weights from visit count and follow-up length.
- S4 (worst case): blank = unknown; report the range of Delta C over a tipping-point grid assigning deaths to blank patients at their last visit + {90, 180, 365} d.
A conclusion that flips between S1 and S2/S3 is reported as not robust.

## 12. Pre-specified decision rules

Primary success ("beats baselines on OS"): all three hold under S1:
1. Pooled Delta C(PsP-HMM - B4 RANO 2.0) > 0 with 95 % paired-bootstrap CI lower bound > 0;
2. Same for B10 (plain msm);
3. Point estimate Delta C vs B3 (mRANO) > 0;
and the direction holds in S2 and S3.

Capability success (allowed alternative, stated before the run): if 1-3 fail but PsP-HMM is not worse than B4 by more than 0.03 (CI lower bound > -0.03) AND in simulation it reduces progression-date MAE vs B4 and B10 in >= 2/3 of grid cells including at least one misspecified truth AND part C gives d* with lower regret than every fixed interval in >= 2/3 of cells, the result is reported as "adds a capability (calibrated PsP probability + interval policy) with OS non-inferiority", not "beats".

Failure: neither holds. Report as negative, keep files, do not retune on Burdenko (it is then spent for this question), and re-plan.

Ablation reading: if B12 (no RT-time PsP term) does as well as PsP-HMM, the PsP term adds nothing; say so.

No other success definitions may be added after the real run.

## 13. Lock steps (light pre-registration)

- L1: finish the novelty check (full texts of Youssef 2023, Heugenhauser 2026, Ji 2021, STRIDE, Titman & Sharples 2010; Europe PMC + Scholar queries "msm" + "RANO", "hidden Markov" + "pseudoprogression", "confirmation interval" + glioma; locate Cheung 2022, Ramakrishnan 2023, Park 2024). Log queries and hit counts.
- L2: verify every [V] rule detail against primary papers; decide on JM/CT-HMM extra baselines.
- L3: write code; unit-test each rule on hand-made sequences; check PsP-HMM b = 0 case against R msm on simulated data.
- L4: run the simulation (section 9) and the power step P1 (section 10). Write numbers into the plan.
- L5: freeze plan r1 + code; record SHA-256 (LF) of plan, code, CSV; tag public git `prereg-trackB-newmethod-<date>` and push. Same pattern as the existing tag in output/trackB_audit_result_2026-12-13.json (`prereg-light-2026-12-15`).
- L6: only after the tag, run the real Burdenko OS benchmark once. Output JSON under output/ with the hashes and tag URL.

## 14. Exposure disclosure

- The author has seen crude Burdenko counts, including the 96/40/33/78 death-related counts reported in earlier work, the data-check counts above (83 population, 36 deaths, landmark counts), and the locked audit result (12/27, 17/57).
- The author has NOT computed any association between labels or any rule and OS on Burdenko. The data-check script never read a Response_* column together with death (data-check note).
- The locked audit (output/trackB_audit_result_2026-12-13.json) is not re-run or modified.
- Because counts were seen, the analysis is "light pre-registration after exposure to marginals", not blind. Stated in every write-up.

## 15. Weakest points (state next to every result)

1. Small n: 83 patients, 36 deaths. OS comparison likely underpowered for realistic differences.
2. Blank death meaning unknown; censoring may be informative.
3. Labels only: rules B2-B7 are approximations; clinical criteria missing.
4. The interval policy is tested only in simulation; it is a model extrapolation on real data, not a tested clinical policy.
5. Novelty rests on an incomplete search (no full texts, no Europe PMC/Scholar yet). The statistics are not new.
6. No external validation cohort. Single-centre, single-reader-process labels.
7. PFS-type OS validation is partly circular through shared time; landmarking reduces but does not remove this.
8. STRIDE uses images and may outperform any label-only method on classification; we cannot compare scores directly.
9. Simulation is calibrated to the same cohort; good simulation results do not show generality.
10. Not a clinical tool. No claim of patient benefit.
