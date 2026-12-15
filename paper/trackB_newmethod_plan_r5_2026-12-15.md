# Track B new-method plan r5 (2026-12-15)

Status: DRAFT r5. Not locked. No analysis code written. Nothing below is a result. Supersedes r4 (`paper/trackB_newmethod_plan_r4_2026-12-15.md`, kept unchanged). Standalone.
Scope: Track B only. Track C starts only after Track B is finished (user, 2026-12-15).

## Headline (read first)

1. **No verified new method exists at r5.** The user's uniqueness rule is **not met**. r5 does not claim it. Several categories cannot honestly reach 8/10 until actions outside a plan revision are done (section 19 lists each one, its owner and its deadline).
2. **Primary paper = Deliverable A (benchmark), pre-registered with falsifiable hypotheses (section 12A).** A negative Deliverable B still gives a headline finding.
3. **MC-PFS is treated as not new unless N0b fails.** msm `misccovariates` accepts time-dependent covariates, so a spline of assessment time gives time-varying Sp in msm without new code (red team item 1). No novelty credit is given for "spline Sp".
4. **Candidate set frozen at {MC-PFS, 3E} in the L-r5 hash.** No other candidate is admitted on Burdenko or on any truth family already viewed. A later candidate may be tested only on a new cohort or on M10 blind truths, in a newly hashed plan that lists everything already seen (red team item 2).
5. **Informative scan stopping is structural, not a sensitivity.** All 36 POP deaths fall after the last scan (datacheck `POP_death_after_last_fup` = 36, `POP_death_on_or_before_last_fup` = 0). Every real-data output is labelled "conditional on being scanned", and truth family M5c (scan stopping depends on latent state) is in the core (red team item 3).

Abstract-level framing (fixed): *retrospective, curation-only simulation study of progression dating from reader labels, with an exploratory, descriptive application to one public single-centre cohort. No patient-level or treatment claim. Comparators are label rules R1-R9 inspired by RANO 2010 / mRANO / RANO 2.0 / iRANO / iRECIST, not those criteria (table 5.1b lists the elements that labels cannot reproduce). The label-reversal hypothesis was generated on this cohort (audit B1, B2) and cannot be confirmed on it. The author saw survival summaries of the analysis population (section 14).*

## 0. What changed from r4

| r4 problem | r5 change | Section |
|---|---|---|
| Deliverable A had no headline claim | 3 falsifiable benchmark hypotheses HA1-HA3 | 12A |
| 1e-3 log-lik on 3 datasets is not an equivalence proof | Analytic likelihood mapping + 50-dataset MLE/Hessian/S(t) check on common normalising constants | 4 |
| Stopping rule vs reserve candidate = forking paths | Candidate set frozen at {MC-PFS, 3E}; no new candidate on viewed data | top, 12 |
| Informative visits only simulated | M5c core family; "conditional on being scanned" label; visit-intensity / IPW-by-visit sensitivity fit | 9, 11 |
| Identifiability unresolved | Profile likelihood + Fisher-information rank/condition number at n = 83 per model, **before lock**; 3E cancelled for real data if near singular | 3C |
| Audit n = 100 numbers in motivation | Motivation states audit n = 100 numbers explicitly as audit-population; POP n = 83 recomputation is the first L0 output, and section 2/3E sentences are replaced by POP numbers at lock | 2 |
| Comparator flexibility unequal | One hashed config `config/trackB_model_config.json` (knots, df, priors, convergence, failure handling) for every model; MC-PFS gets a penalised/Bayesian twin with B18's priors | 5.4 |
| Single "best competitor" selection | Comparison against **every** competitor, Holm across competitors x families; per-family results with MCSE | 12 |
| H1(b) 7 d tolerance author-set | H1(b) descriptive only; Success depends on H1(a); dating error reported at 7/14/28 d | 12 |
| E1b not computable | Exact definition (calibration, censoring, non-progressors) | 1 |
| E2 under unknown blank-death meaning | E2 dropped unless L1c answers; otherwise tipping-point range only, no point estimate | 7 |
| Missing trialist baselines | Midpoint- and right-endpoint-imputed KM+Cox in core; B16, B17, B15 into core | 5.2, 5.3 |
| Missing prior art | Pires et al. 2020 (PMC9041936) and PMC13004487 added to N1 and to comparators if code exists; oncology PFS assessment-bias and BICR-vs-local literature added to N3 | 4 |
| No external anchor for the benchmark | One published simulation setting from Gu 2015 / icensmis reproduced as a truth family (M14) | 9 |
| No deadlines for outside actions | Dated fallbacks for M10, L1b, L1c, L1d, L2 | 13 |
| No pre-written outcome templates | Abstract + figure templates for 4 outcomes, hashed with L-r5 | 13 |
| Scope too large for 4 weeks | Core reduced (section 5.3); rest in dated appendix | 5.3 |
| Wording overclaims | Rules renamed R1-R9 "inspired by"; titles say "from reader labels, in simulation" | 5.1, 16 |

## 1. Question and estimands

Deliverable A (primary paper): in simulation, how do label rules, interval-censored estimators, imputation baselines and existing misclassification / latent multistate models compare in dating first progression and estimating PFS from reader labels and visit dates, including truth families the author did not design (M10 if obtained, M14 from the literature)? How much do they disagree on one public cohort (descriptive, conditional on being scanned)?

Deliverable B (conditional on N-gate): does MC-PFS or 3E add accuracy that no tool in section 5.2 reaches, in simulation?

Estimands:
- **E1a (model vs model, simulation):** IBS of P(progressed by t), t in [0, 365] d after RT end.
- **E1b (rule vs model, simulation), exact definition:** each method gives a binary call "progressed by 365 d" and a date. Models are thresholded at the posterior-probability cut-off that makes the method's call rate equal to the true progression prevalence in that replicate (prevalence-matched; cut-off found by bisection per replicate). Dating error = |called date - true onset| for **true progressors called progressed**. True progressors not called: error = 365 d - true onset (administrative cap). True non-progressors: enter only the false-call rate. Censored subjects (scan stopping, M5c): the truth is known in simulation, so they enter as above; no imputation. Primary summary: excess MAE over the visit-grid oracle (first scheduled visit at or after true onset). Reported at tolerances 7/14/28 d as proportion within tolerance; no tolerance enters a decision rule.
- **E1-PFS (simulation only):** bias/RMSE of median PFS, PFS(182 d) and log-HR between two simulated arms. Never estimated on real data.
- **E3 (real data, descriptive):** cross-fitted calibration of filtered P(Prog at k) vs label at k+1.
- **E4 (real data, descriptive):** per 100 patients, number of first-progression dates moved across the 6-month (182 d) landmark relative to rule R4 — the quantity that changes PFS6 status in a single-arm phase II design. Bootstrap CI. No margin is used to decide anything unless L2 or L1b supplies one with a citation.
- **E2:** see section 7 (dropped or tipping-range only).

## 2. User, relevance, evidence

Supported use: retrospective label curation and PFS-dating sensitivity analysis (for example, how many PFS6 events depend on the dating rule). Not bedside, not treatment decisions.

Real-data signal (hypothesis-generating, same cohort, **audit population n = 100, not POP**):
- 12/27 first-P labels with a later labelled visit were followed by X (44.4%, Clopper-Pearson 25.5-64.7%, `output/trackB_audit_result_2026-12-13.json` key `B1`). By timing 3/8 at <= 84 d after RT end vs 9/19 after (key `B1_by_timing`). This timing pattern does not support an early-pseudoprogression mechanism; true response after second-line treatment is an alternative (3E/M11).
- PsP share of first suspicious visits 17/57 (key `B2`).
- The POP n = 83 versions (first-P with later visit, reversals, reversals by timing) are the **first L0 output**, computed from labels and dates only. At lock, every analysis sentence quotes POP numbers; audit numbers stay only in this history paragraph. CONSORT 180 -> 100 -> 83 is printed from the datacheck file.

External evidence: **no external number is cited at r5, because none has been read in full.** L2 (deadline in 13) reads with page numbers >= 2 of: Wen et al. 2023 RANO 2.0 (J Clin Oncol); Dodd et al. 2008 and Amit et al. 2011 (BICR vs local PFS); Brandes 2008; Radbruch 2015. Magnitudes enter the motivation only after reading. Fallback at deadline: abstract says "methods study; clinical magnitude of dating error not established from external sources".

End users: not consulted. L1b (user acts, Claude sends nothing): written answers from a trial statistician and a BICR/neuroradiology reader on whether label-only dating / PFS sensitivity is a task they do, plus one multistate biostatistician on msm/nhm/icensmis coverage. Logged verbatim in `paper/trackB_L1b_responses.md`. Fallback at deadline: "user need not externally confirmed" stays in the abstract.

External validation route for label reversal (L1d): check LUMIERE (spent; descriptive transportability only, not a test), UCSF-PDGM, RHUH-GBM, UPENN-GBM, IvyGAP for per-visit dated labels; record n, visit counts, label provenance, access in `output/trackB_second_cohort_check_<date>.json`. Fallback: title states "no external real-data replication".

## 3. Deliverable B candidates (frozen set)

### 3A. MC-PFS (treated as not new unless N0b fails)
Latent first-progression time T_i, S(t|z) = exp(-H0(t) e^{beta z}), H0 monotone spline or piecewise exponential. Labels: logit(1 - Sp(t)) = a + f(t), f a 3-df spline; 1 - Se constant (primary) or spline (sensitivity).

### 3B. Outputs
Corrected S(t), median PFS, PFS(182 d) with sandwich and bootstrap CIs; log-HR in simulation only.

### 3C. Identifiability and power (before lock; written to `output/trackB_L3b_identifiability_<date>.json`)
- For MC-PFS, B10d, B18 and 3E at n = 83 with POP visit-count distribution (27/24/8/10/7/1/3/2/1 for 2..10 visits, datacheck `POP_post_rt_visit_count_distribution`): expected Fisher information rank and condition number; profile likelihoods for Se, each Sp(t) coefficient and baseline; recovery bias/coverage over 500 simulated cohorts.
- Identifying constraints pre-specified: (i) Se fixed at 0.85/0.95; (ii) Se with Beta prior (same as B18); (iii) Se free. Results reported under all three.
- Effective-information count: informative transitions per spline df. **If < 20 per df, f is fixed flat in every real-data fit (frozen now).** The audit count of 27 informative reversals (n = 100) suggests this will happen; the POP count decides.
- Power of LR test for non-flat f. **Power < 50%: Deliverable B is simulation-only in title and abstract. 3E: if condition number indicates near-singular information at n = 83, 3E is cancelled for real data before any real fit.**

### 3D. Dropped
MGMT-on-specificity (POP MGMT positive n = 19, datacheck `POP_mgmt_counts`). Real-data log-HR.

### 3E. Reversible latent state + state-dependent visit timing
States N, P-true, R (response after progression), visit intensity depending on latent state, label misclassification. Likely prior art: Lange, Hubbard, Inoue & Minin 2015 (Biometrics); informative-visit HMM literature. Tested in the same N-gate. Simulation only unless 3C passes.

### 3F. What would count as a formally distinct contribution
Only one of: (a) a model that msm, nhm, icensmis and the Lange framework cannot express, shown by running them and reporting the constraint; or (b) an identifiability result for joint Se(t)/Sp(t) under reversible latent states with state-dependent visits. If neither is shown, no novelty is claimed.

## 4. Novelty: status and N-gate (runs first)

Checked so far (doc level only): nhm CRAN docs; icensmis CRAN manual (scalar Se/Sp in simulator; per-test Se/Sp in fitter not yet checked). Not yet read in full: Gu 2015 (arXiv 1509.04080), Pires et al. 2020 (PMC9041936), PMC13004487, Lange 2015, Balasubramanian-Lagakos, Meier-Richardson-Hughes, Jackson et al. 2003.

N-gate (each search logged with database, query string, date, hit count in `output/trackB_novelty_log_<date>.jsonl`; databases: PubMed, arXiv, CRAN, Stan case studies, Statistics in Medicine, Biometrics):
- **N0b/N0c equivalence (replaces 1e-3 rule):** (1) written term-by-term mapping of MC-PFS likelihood to msm (pci + covariate + misccovariates spline) and nhm, same normalising constants; (2) numerical check on 50 simulated datasets: MLEs within 1e-3 relative, Hessians within 1e-2 relative, fitted S(t) max difference < 1e-3, all at tightened optimiser tolerance. Mapping exists and checks pass -> MC-PFS not new.
- N0d: icensmis with per-test Se/Sp if the API allows; if not, a documented extension validated against a published Gu 2015 table.
- N1 full texts: Gu 2015, Gu 2016, Pires 2020, PMC13004487, Balasubramanian & Lagakos, Meier-Richardson-Hughes, PMC12869679.
- N2: msm, nhm, Titman & Sharples 2010, Lange 2015, flexmsm, smms, hmmTMB, cthmm.
- N3: interval-censored PFS and assessment-time bias (Panageas 2007; Stone 2011; Sun; Zhang & Sun); BICR-vs-local misclassification-corrected PFS (Dodd 2008; Amit 2011); iRECIST pseudoprogression latent models.
- N4: neuro-oncology label-only methods (Youssef 2023 PMID 37027809; Heugenhauser 2026 PMC12986764; Ji 2021 PMC8099465; Neal 2013 PMID 23400596).
- Output: feature table (latent reversibility, time-varying Se/Sp, informative visits, arm effect, interval censoring) x (MC-PFS, 3E, 6 closest), each cell with exact citation and page. Any candidate fully covered -> cancelled. Unread items listed as unverified.

N-gate results are published as a standalone methods note whatever the outcome (e.g. "msm with pci + misccovariate spline reproduces time-varying-specificity PFS models").

## 5. Labels and comparators

### 5.1 Labels
Locked mapping (`paper/trackB_plan_loop5_2026-12-14.md` section 4; `src/trackB_label_lookup.json`). Visits on/before RT end excluded.
**Provenance (to be filled at L0 from the TCIA collection page and file header only):** source columns `Response_1st..10th_fup`, label values and per-label counts in POP, who assigned labels, criteria version, blinding. Any item the source does not state is written "not documented by source".
Rules R1-R9: label rules inspired by RANO 2010 / mRANO / RANO 2.0 / iRANO / iRECIST.

### 5.1b Criterion elements labels cannot reproduce
Bidimensional measurements and % change thresholds; non-enhancing (FLAIR) progression; steroid dose; clinical status; new-lesion size rules; confirmation imaging content. R1-R9 reproduce only label sequence and timing (e.g. confirmation windows).

### 5.2 Comparators (scope: label-only methods; image-based PsP methods tabulated as not runnable)
| # | Model | Core? |
|---|---|---|
| R1, R4 | raw first-P; confirmation-delayed rule | core |
| I1, I2 | midpoint- and right-endpoint-imputed KM + Cox | core (new) |
| B16 | Turnbull NPMLE on (last non-P, first P] | core |
| B17 | icenReg PH/spline interval-censored | core |
| B10d | msm-pci + spline-Sp misccovariate | core |
| E-Gu | icensmis (per-test Se/Sp if API allows; else validated extension) | core |
| MC-PFS / 3E | candidate if alive | core |
| B10e nhm, B15 HSMM, B18 Stan HMM, B10 msm constant, Pires 2020 / PMC13004487 if code exists, B19 | appendix, dated (13) |

B19: located at N1 or coded from the paper and validated against a published table; if neither by the N1 deadline, logged "not located/not validated" with the search log.

### 5.3 Core and budget (fits about 4 weeks)
Core: 9 methods above x 4 truth families (M5c, M11, M12, M14) at n = 83. MCSE target for IBS difference <= 0.002 (pilot-estimated). Budget: N-gate 2 weeks, L3b 1 week, core <= 1,500 CPU-h on HPC. Appendix families and comparators have a dated deadline; cells unfinished by then are reported "not run" and do not affect HA1-HA3.

### 5.4 Fairness config (hashed at L-r5)
`config/trackB_model_config.json`: for every model, knots (quantiles of visit times: 3 df), priors (B18 and the MC-PFS Bayesian twin share Beta(8,2)-type priors on Se/Sp, fixed now as the config values), optimiser, convergence criteria, max iterations, and failure handling (**failed fit = counted as a loss and reported**). Every model gets spline baseline + spline Sp where the software allows; where not, a matched-flexibility table is reported separately. Rules R1/R4 are fixed and need no cross-fitting; fitted models use the full simulated replicate (no tuning on the evaluation replicate beyond the config).

## 6. Data
- `data/external/burdenko_clinical.csv`, 180 rows; POP n = 83 (datacheck `POP_idhneg_rt_ge2_post_rt_visits`); 36 death dates, 47 blank (`POP_blank_death`); all 36 deaths after last scan; reverse-KM median follow-up 502 d.
- Dates shifted per patient (TCIA treatment years 2014-2020 vs file maximum 2008-03-17): calendar-era checks impossible; intervals are unaffected if the shift is per-patient constant (to be stated as assumption).
- Visit columns: file has up to 10, TCIA page says 1-8; 3 POP patients have > 8 visits. Explanation recorded as "page text and file disagree; file used".
- IDH-blank exclusion (66/180 blank, datacheck `idh_counts`): L0 compares age, sex, visit counts, follow-up length (scan dates only) for IDH-negative vs IDH-blank, no outcomes. Pre-specified sensitivity: POP + IDH-blank patients.
- Blank death meaning undocumented: L1c (user asks TCIA/submitters; Claude sends nothing).

## 7. E2
Dropped unless L1c confirms what blank death means. If confirmed: landmark OS association at landmarks from external sources (or a range 90-270 d), CIs only. If not confirmed: tipping-point range over blank-death offsets, no point estimate, labelled "not interpretable as OS association".

## 8. E3 (descriptive)
Cross-fitted calibration vs next label, cluster bootstrap; window set from label-blind pair counts at L0 (>= 30 pairs). In-sample with respect to hypothesis generation; never counts toward any outcome. Plus a within-patient label residual autocorrelation check (diagnostic for M12-type dependence).

## 9. Simulation truth families
- **External:** M10 (literature-curve truth by a named person blind to the candidates; or, fallback, truth curves digitised from a named published GBM trial by a script hashed before L4). **M14: a published simulation setting reproduced from Gu 2015 / icensmis documentation.**
- Core author-designed: M5c (scan stopping depends on latent state), M11 (reversible latent state), M12 (Markov-dependent labels + patient random effect on Sp).
- Appendix: M2, M4, M5b, M7, M8a-d, M13; nested and cohort-calibrated cells sensitivity only.
- PsP rate grid and Sp amplitude: **frozen fallback values written into the lock note now** (PsP rate {0.10, 0.20, 0.30}; Sp decline amplitude {0, 0.10, 0.20} over 0-180 d), labelled author-chosen; replaced only by L2 full-text values read before L4, never after any simulation output.

## 10. Power and precision (before lock)
L3b (3C), E3 pair count, E4 CI half-width, POP B1/B2 recomputation: written to `output/` JSON and cited by key in the lock note. Any uninformative estimand is labelled so in the abstract template before L6. No predicted values are stated in this plan.

## 11. Censoring and visit process
All real-data outputs "conditional on being scanned". Sensitivity fits: joint visit-intensity model and IPW by visit. S1 (censor at last scan) primary for all real-data dating outputs; blank-death offsets only in the E2 tipping range.

## 12. Decision rules (frozen at L-r5; only tightening after any output; changes timestamped)

### 12A. Deliverable A hypotheses (primary paper)
- **HA1:** under M5c and M12, interval-censored estimators (B16, B17) have lower excess dating MAE than raw-label rules (R1, R4), each comparison one-sided at the MCSE CI, Holm across the 4 comparisons.
- **HA2:** under M11, every 2-state misclassification model (B10d, E-Gu, MC-PFS) has higher IBS than under M12 (bias from ignoring true reversal), MCSE CI excludes 0.
- **HA3:** on M14 (external setting), the method ranking by IBS agrees with the ranking on author-designed families (Kendall tau with bootstrap CI reported; agreement = tau CI lower bound > 0).
Each HA is reported as supported / not supported; any outcome is publishable.

### 12B. Deliverable B (only if N-gate passes)
1. H0: candidate not reproduced by any N0 equivalent (section 4 mapping + checks).
2. H1: IBS difference candidate minus **each** competitor < 0, per family, Holm across competitors x families; pooled mean shown but not decisive. H1(b) dating MAE descriptive only.
3. L3b power >= 50% else simulation-only wording.
Outcomes: **Success** = H0 + H1 pass and M10 or M14 truth among the families where H1 holds. **Partial** = H0 passes, H1 fails or holds only on author-designed families. **Failure** = N-gate kills both candidates -> "no new method; uniqueness rule not met". Real data never upgrades an outcome.

## 13. Lock steps, deadlines, fallbacks
- L-r4 and L-r5: commit; SHA-256 (LF) and tags `plan-trackB-r4-2026-12-15`, `plan-trackB-r5-2026-12-15` in `paper/trackB_lock_note.md`; push to the public prereg release; before any N-gate or L0 code. Not done at time of writing.
- Lock note also holds: fallback parameter values (section 9), model config hash, candidate set, abstract/figure templates for (i) both candidates killed (benchmark paper), (ii) simulation-only, (iii) survives, (iv) real data uninformative.
- Order: lock -> N-gate -> L0 (labels/dates only) -> L2 -> L3b/P1 -> lock note numbers -> L4 -> L5 code/CSV hashes -> L6 single real run. The L6 script refuses to load the OS column unless E3/E4 output hashes exist; that check code is in the hashed lock.
- Deadlines (from lock date D): L2 D+14; L1b, L1c D+28; M10 D+28; L1d D+21; B19 D+14. At each deadline the pre-written fallback wording applies automatically.
- One outside person audits application of the decision rules against the lock note (user to name; fallback: logged as "not audited").

## 14. Exposure disclosure
KM median OS 635 d; reverse-KM 502 d; gap 197.5 d; audit B1, B1_by_timing, B2, Ps transitions seen. Single unblinded author.

## 15. Weakest points (stated next to every result)
1. No verified new method; MC-PFS treated as not new; 3E likely covered (Lange 2015).
2. Most truth families author-designed; M14 is one external setting; M10 needs another person.
3. Real data n = 83, 36 deaths, no arm, no reference standard; descriptive and conditional on being scanned.
4. Hypothesis generated on the same cohort.
5. Label rules only inspired by RANO-family criteria.
6. Blank-death meaning unknown.
7. Single centre; no second cohort confirmed.
8. No end-user or statistician input yet; no validated MID; no external magnitude read.

## 16. Titles
- Killed: "Dating glioblastoma progression from reader labels, in simulation: a benchmark of label rules, interval-censored and misclassification models, with a descriptive single-cohort application".
- Simulation-only: "...: a candidate estimator evaluated in simulation".
- Survives: "Misclassification-corrected PFS from reader labels: simulation study and descriptive single-cohort application".

## 17. Diff from r4
See section 0.

## 18. Expected scores
Not stated as predictions. Bias control, statistics, benchmark completeness, presentable result: within author control once r5 is locked and executed. Data feasibility, clinical relevance, novelty: depend on outside actions (19).

## 19. What r5 could not fix (needs action outside a plan revision)
- **Novelty < 8:** requires a candidate surviving N0b-N4 numerically and in full text, or a 3F result. Prior art (Pires 2020, PMC13004487, Gu 2015, Lange 2015) not yet read in full.
- **Clinical relevance < 8:** L1b answers (user must contact people) and L2 full-text reading not done; no external magnitude cited.
- **Data feasibility < 8:** one cohort; second cohort unconfirmed; blank-death meaning unknown; POP recomputations, IDH-blank comparison and label provenance not yet computed (no code run in this step).
- Lock hashes not recorded; L3b identifiability not computed; M10 person not named.
