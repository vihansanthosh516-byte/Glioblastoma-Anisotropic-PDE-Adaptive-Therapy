# Track B new-method plan r3 (2026-12-15)

Status: DRAFT r3. Not locked. No analysis code written. Nothing below is a result. Supersedes r2 (`paper/trackB_newmethod_plan_r2_2026-12-15.md`, kept unchanged). Standalone.
Scope: Track B only. Track C waits until Track B is finished (user, 2026-12-15).

## Headline change in r3 (read first)

**The r2 method claim (RTC-LPE) is withdrawn now, not conditionally.** Reason, verified 2026-12-15 on the CRAN documentation of the `nhm` package (Titman AC, *Flexible nonhomogeneous Markov models for panel observed data*, Biometrics 2011;67:780-787; rdrr.io/cran/nhm/man/nhm.html; CRAN nhm manual): `nhm` "fits non-homogeneous Markov multistate models and misclassification-type hidden Markov models in continuous time to intermittently observed data", supports Weibull and Gompertz time-inhomogeneous intensities, and allows covariates "to the hidden Markov observation process". The RTC-LPE likelihood (Weibull N->P intensity on the RT clock, emission expit(a + b g(t_j)) evaluated only at observation times t_j) is therefore a special case: g(t_j) is an observation-level covariate. This was checked at documentation level, not by fitting; L1 confirms it numerically (section 4, step N0).

Consequence: as of r3 **there is no verified new method**. The user's uniqueness rule is **not met** at r3. r3 does two things:
1. Turns the r2 work into an honest, completable **benchmark + application** (Deliverable A), which stands whatever happens.
2. Names one **new-method candidate** (Deliverable B, "MC-PFS", section 3) with a formal statement of the one likelihood component claimed absent from `nhm`, `msm`, `hsmm` and the error-prone-outcome survival literature, and a hard L1 gate that kills it before any build if that component is found published.

Abstract-level framing (fixed): *single-centre, exploratory, label-only. Comparators are label-only approximations of RANO 2010 / mRANO / RANO 2.0 / iRANO / iRECIST; no claim is made against full clinical RANO assessment (which uses steroid dose, clinical status and measurements not in the file). The pseudoprogression hypothesis was generated on this cohort (locked audit keys B1, B2); the author saw survival summaries of the analysis population (section 14).*

## 0. What changed from r2, and why

| r2 problem (reviewer / red team) | r3 change | Section |
|---|---|---|
| `nhm` (Titman 2011) covers RTC-LPE; not listed | Verified at doc level; method claim withdrawn now; `nhm` is comparator B10e and the reference implementation of the old model | top, 3, 4, 5.2 |
| Novelty only a parameterisation of g(t) | g(t) no longer the claim; new candidate MC-PFS with a formal "missing component" statement | 3, 4 |
| Section 8 misdescribed data ("12/27 early reversals") | Corrected: 3/8 at <= 84 d vs 9/19 after 84 d (audit `B1_by_timing`); timing does **not** favour an early RT-clock PsP effect | 2, 6, 8 |
| g(84) = exp(-84/90) = 0.39, not "near zero" | Math corrected. E3 primary window moved to t >= 270 d (g(270) = 0.050) | 8 |
| B1 CI 26-65% | Corrected to 25.5-64.7% (Clopper-Pearson, audit `B1.ci95_clopper_pearson`); population is the **audit population n = 100** (`data_quality.n_population`), not POP n = 83 | 2 |
| M9 (and M4/M5) not truly misspecified | M9 moved to nested; M4/M5 rebuilt without RT-clock PsP structure | 9 |
| ">= 2/3 of 42 cells" arbitrary, cells correlated | Replaced by an equal-family-weight mean difference with MCSE CI; per-family secondary | 12 |
| H1 vs B10d only | H1 vs best non-candidate comparator per family (oracle best-of) | 12 |
| E1a gameable; +90 d penalty unjustified | Single primary proper score (time-integrated Brier); false-call constraint added; penalty sensitivity {0, 45, 90, 180} d | 9.3, 12 |
| Fixed 0.5 threshold | Prevalence-matched thresholds for every rule-vs-model comparison; 0.3/0.7 sensitivity | 3B, 7 |
| H3 slope margin 0.1 with no precision | Cluster bootstrap CI; H3 "uninformative" if CI half-width > 0.1; expected half-width computed at L4 | 8, 12 |
| Blank death censored at last scan biased by design (all deaths after last scan, gap median 197.5 d) | Primary = censor blanks at last scan + 197.5 d; S1 (last scan), S4 tipping point, exclusion as sensitivities | 11 |
| IPCW unspecified; tau beyond follow-up | Stabilised weights, truncation 1st/99th pct, diagnostics; tau = s + 365 d primary, s + 540 d sensitivity | 7 |
| Simulation calibrated on test cohort | Literature grid is primary for H1/H2; L0-calibrated cells are sensitivity | 9 |
| No home-cell sanity check | Each comparator must win or be within MCSE of best in its own generating cell, else debugged before L5 | 9, 13 |
| Fallback F1/F2 collapse undefined | Moot for RTC-LPE (withdrawn). For MC-PFS: "no new element" declared if fitted model is within 1e-3 log-lik of its reduced form on L3b data | 3A, 12 |
| B12 re-specification after pilot | Frozen; pilot failure reported as a result | 5.2 |
| B15 strawman (no PsP emission); B11 no time order | B15 given same observation-covariate emission; B11 dropped from key set | 5.2 |
| Comparator counts inconsistent (17 vs 18) | One count table (5.3), reused everywhere | 5.3 |
| MGMT on b infeasible (POP MGMT positive 19) | Dropped now | 3 |
| E2 landmark counts from superseded rule | Marked "not yet recomputed"; L0 must print them before lock | 7, 13 |
| Plan not frozen externally | r3 hashed and tagged at commit (L-r3 step); r4 must diff against r3; H-thresholds frozen from r3 | 13 |
| Too complex for a solo author | Minimal frozen core for primary; rest secondary | 5.3 |
| Title wording overclaims | "in simulation", "label-only", "key comparators" wording | 16 |
| Smaller: TCIA treatment 2014-2020 vs `max_date_in_file` 2008-03-17 | Stated: dates shifted, calendar-era checks impossible | 6 |

## 1. Question and estimands

Question (Deliverable A): from reader labels and visit dates alone, how do label-only approximations of published response rules and existing latent multistate models (msm, nhm, HSMM, JM) compare in dating progression, under truths generated by several model families, and how much do they disagree on one public cohort?

Question (Deliverable B, conditional on L1): does MC-PFS (section 3) give less biased cohort-level PFS summaries (median PFS, PFS at 6 months, treatment-group hazard ratio) than (i) rule-derived PFS and (ii) existing error-prone-outcome survival estimators, when assessments have time-varying false-positive rates?

Estimands:
- **E1 (primary, simulation):** time-integrated Brier score (IBS) of P(progressed by t), t in [0, 365] d after RT end, against simulated truth. Single primary score. Secondary: excess dating MAE over the visit-grid oracle (9.3), with the false-call rate among true non-progressors at the same operating point.
- **E1-PFS (primary for Deliverable B, simulation):** bias and RMSE of median PFS, 6-month PFS and log-HR between two simulated arms.
- **E3 (real data, non-OS):** cross-fitted calibration of filtered P(Prog at visit k) vs label at k+1, window t_k >= 270 d.
- **E2 (real data, estimation only):** landmark OS discrimination. Not in any success rule.
- **E4 (descriptive):** reclassification vs B4 per 100 patients at s = 90, 180 d, both directions; median date shift.

MID for dating: still **not validated**. r3 replaces the "28 d = shortest confirmation interval" anchor with a literature-unit anchor to be filled at L2: the PFS bias caused by a given assessment-time shift, computed from the visit interval (audit population median gap 77.5 d, audit `data_quality.population_median_gap_days`). Until L2 verifies a published PFS-interval MID, every E1/E4 number carries "MID unvalidated; 28 d shown for reference only". If end users answer L1b, their stated threshold replaces 28 d before L4 and is logged verbatim.

## 2. User, relevance, and evidence that label noise matters

Supported use: retrospective curation of progression labels and PFS-dating sensitivity analyses. Not bedside, not treatment decisions.

Evidence (corrected):
- Audit population (n = 100, audit `data_quality.n_population`, not POP): 12/27 first P labels with a later labelled visit were followed by X (44.4%, 95% CI 25.5-64.7%, audit `B1`); variant 12/29 under U-as-nonevent (audit `sensitivity_table`, rule `first_named|D_separate|U_nonevent`). "Followed by X" is not proof the P was wrong.
- By timing (audit `B1_by_timing`): 3/8 reversals with first P at <= 84 d after RT end, 9/19 after 84 d. **The observed timing does not favour an early RT-clock pseudoprogression effect.** This is the main reason the RT-clock emission is no longer the claim.
- The reader's own Ps label: 16 of 17 Ps -> next-label transitions were to X (audit `transition_tables_primary_rule.labelled_visits_U_skipped.rows.Ps`). This was already in the locked audit (exposed).
- Denominators: of 46 first-P calls in the audit population (`B1.n_first_p_calls`), 19 had no later visit in rule (`n_first_p_without_later_visit_in_rule_excluded`). POP-level counts are recomputed at L0.

External context, page-level citation pending at L2 [V]: Radbruch 2015 (11.4% of suspected PD, value carried from audit `b2_comparison_section9`), Hoosemans 2025 (29.1%, from reviewer text, not yet opened), Brandes 2008. These show PsP exists; none yet links misdating to a quantified trial cost. L2 must find >= 2 full-text works that (a) quantify PFS bias from assessment error or (b) document re-dating/curation of progression in GBM datasets or trials. Candidate sources to check: Gu et al. 2015 (PMC4729390, error-prone repeated outcomes in time-to-event models, verified to exist), literature on blinded independent central review vs local PFS discordance. If fewer than 2 are found, the abstract drops the "dataset curation" motivation and says "methods study of label-only progression dating".

End users: still **not consulted**. L1b (user contacts >= 2 people; Claude sends nothing). If no answer before lock: "user need not externally confirmed" in abstract. This keeps Clinical relevance below 8 (section 18).

## 3. Deliverable B candidate: MC-PFS (misclassification-corrected PFS with time-varying assessment specificity)

### 3A. Formal statement

Data: per patient i, assessment times t_ij (RT clock) and labels y_ij in {P, X}; optional arm z_i (simulation only; Burdenko has no arm).

Model: latent first-progression time T_i with survival S(t | z) = exp(-H0(t) e^{beta z}), H0 a monotone spline (or piecewise exponential, 5 knots at quantiles of t_ij). Labels conditionally independent given T_i:
- P(y_ij = P | T_i > t_ij) = 1 - Sp(t_ij), logit(1 - Sp(t)) = a + f(t), f a 3-df spline on the RT clock (no fixed decay shape, no fixed 90 d scale);
- P(y_ij = X | T_i <= t_ij) = 1 - Se (constant).
Likelihood: L_i = sum over intervals (t_{i,j-1}, t_ij] and (t_im, inf) of [S(t_{i,j-1}) - S(t_ij)] prod_l P(y_il | interval).

Target output: the corrected marginal PFS curve S(t) and beta, not per-patient states.

**Claimed missing component (to be checked at L1, step N1-N3):** semiparametric (spline) baseline PFS hazard with a treatment-effect parameter, jointly estimated with a **time-varying (assessment-time-dependent) specificity function** for repeated error-prone assessments. Gu et al. 2015 (verified to exist; PMC4729390; Biometrics) handles error-prone repeated self-reports with sensitivity/specificity in a semiparametric time-to-event model; whether it allows Sp to depend on assessment time is **not yet checked at full text**. If it does, or if `nhm`/`msm` with an observation covariate reproduces MC-PFS to 1e-3 log-lik in a two-state model with a covariate on the intensity, **MC-PFS is not new and is dropped** (N-gate). Honest prior: this is an incremental extension at best; probability it survives L1 is judged low and stated as such.

### 3B. Output and thresholds
Corrected S(t), median PFS, 6-month PFS, log-HR with sandwich and bootstrap CIs. Per-patient P(Prog at s) only for E3/E4. For any rule-vs-model binary comparison, model thresholds are **prevalence-matched** to each rule's observed call rate; sensitivity at fixed 0.3/0.5/0.7.

### 3C. Identifiability (L3b, before any real fit)
500 simulated cohorts at n = 83 with the POP visit-count distribution (27/24/8/10/7/1/3/2/1 for 2..10 visits, datacheck `POP_post_rt_visit_count_distribution`) and the TCIA schedule. Truth for the specificity function set to reproduce the observed reversal pattern (3/8 early vs 9/19 late, audit `B1_by_timing`), plus a flat-Sp truth. Report bias, RMSE, coverage for a, f, Se, H0, beta; and the share of cohorts in which f is distinguishable from constant (LR test, 5%). **If that share is < 50% at n = 83, the real-data part is declared descriptive only** (MC-PFS is then a simulation-only method). Expected: f will not be identifiable at n = 83 (about 27 informative first-P reversals in the audit population); stated now.

### 3D. Dropped
MGMT-on-specificity: dropped (POP MGMT positive n = 19, datacheck `POP_mgmt_counts`; >= 15 first-P events per level is not reachable). RT-clock exp(-t/90) emission: retained only as comparator B10e (nhm) and B14.

## 4. Novelty: status and L1 procedure

Status at r3: **no verified new method.** Checked so far: `nhm` CRAN docs (covers RTC-LPE); Gu et al. 2015 existence (PMC4729390); r0 abstract screen ~78 records; two single web searches (r1, red team). No full texts read.

L1 (hard gate, logged: databases PubMed, Europe PMC, Scopus if accessible, arXiv/medRxiv, CRAN, GitHub; query strings, dates, hit counts):
- N0: fit RTC-LPE in `nhm` on simulated W data; confirm log-lik equality with the Python implementation to 1e-4. Documents the withdrawal numerically.
- N1: error-prone outcome survival: Gu et al. 2015; Meier, Richardson & Hughes 2003 (to locate); Balasubramanian & Lagakos (to locate); any extension with time-varying Sp.
- N2: multistate/HMM panel: msm (Jackson 2011, ematrix covariates; Jackson & Sharples 2003), nhm (Titman 2011), Titman & Sharples 2010 (PMID 19654169), flexmsm, smms, continuous-time HMMs with parametric hazards (cthmm literature), screening HMMs (red-team items: ResearchGate 363110854, PMC4821697), Lange et al. joint informative-visit HMMs (to locate).
- N3: iRECIST/immunotherapy pseudoprogression latent-class and mixture-cure models; interval-censored PFS (Sun; Zhang & Sun).
- N4: neuro-oncology: Youssef 2023 (PMID 37027809), Heugenhauser 2026 (PMC12986764), Ji 2021 (PMC8099465), STRIDE (arXiv 2610.08848), Neal 2013 (PMID 23400596). Cheung 2022, Ramakrishnan 2023, Park 2024 dropped unless located.
- Full texts of the 5 closest; for each, a term-by-term likelihood comparison with MC-PFS.
- Gate output: if the missing component exists in any of them, Deliverable B is cancelled and Deliverable A is the final Track B result; the uniqueness rule is reported as not met.
- L1b: written comment from one multistate biostatistician specifically on nhm/Gu coverage; logged or "not obtained".

## 5. Labels and comparators

### 5.1 Label dictionary
Unchanged from locked mapping (`paper/trackB_plan_loop5_2026-12-14.md` section 4; `src/trackB_label_lookup.json`): P, Ps, D (= P primary), X, U (skipped). Codings C1 Ps = P (primary), C2 Ps = X, C3 Ps = P in input, Ps used only as E3 reference. Visits on or before RT end excluded (12 in audit population, `data_quality.visits_on_or_before_RT_end`).

### 5.2 Comparators
Rules (label-only approximations; page-level definitions verified at L2; each implemented and unit-tested against hand-made sequences and against the worked examples in the primary papers where they exist):

| # | Rule | Definition |
|---|---|---|
| B1 | Raw first-P | first P |
| B2 | RANO 2010 approx. | ignore P before RT end + 84 d |
| B3 | mRANO approx. | P confirmed by P >= 28 d later; backdated; reset on X |
| B4 | RANO 2.0 approx. | P before +84 d needs confirming P >= 28 d later |
| B5 | iRANO approx. | P within 182 d needs P >= 84 d later |
| B6 | iRECIST-style | confirmation 28-56 d |
| B7 | imRECIST-style | first P never followed by X (visits <= s) |
| B8 | Last-label | last label <= s is P |
| B9 | Sustained | >50% of visit + next 2 are P |

Rules cannot call before confirmation; they are scored on IBS (their call as a 0/1 probability), MAE and E4, and additionally against a "confirmation-delayed oracle" (oracle date + their own confirmation delay) so they are not penalised for design delay.

Models:

| # | Model | Definition |
|---|---|---|
| B10 | msm | constant hazard, constant misclassification |
| B10b | msm + obs covariate | g(t_j) = exp(-t_j/90) on misclassification |
| B10d | msm-pci | `pci` 84/180/365 d + g(t_j) obs covariate; plus a CV-chosen finer-pci variant |
| B10e | nhm | Weibull intensity on RT clock + g(t_j) obs covariate (= old RTC-LPE) |
| B10f | nhm-spline/Gompertz | flexible intensity + spline obs covariate |
| B11 | Dawid-Skene | secondary only (no time order) |
| B12 | Joint model (JM) | as r2; frozen, no re-specification; pilot failure reported as a result |
| B13 | Landmark ridge logistic | as r2 (label-derived outcome) |
| B15 | HSMM | 7-d grid, Weibull sojourn, **same obs-covariate emission as B10b** |
| E-Gu | Gu et al. 2015 estimator | constant Se/Sp; implemented from the paper at L3 if code unavailable |
| MC-PFS | candidate | section 3 (only if N-gate passes) |

hmmTMB/LMest: run once on W data to show numerically that they reproduce B10/B10b (log-lik within 1e-3), else added as comparators. Image-based PsP methods (STRIDE, radiomics classifiers): listed at L1 in a table (data needed, reported performance, why not runnable: no image access, NIH controlled).

No comparator and no candidate uses death or OS.

### 5.3 Count table (single source for all wording)
Primary core (frozen): B1, B4, B7, B10, B10d, B10e, B15, E-Gu, MC-PFS = 8 comparators + candidate. Secondary: B2, B3, B5, B6, B8, B9, B10b, B10f, B11, B12, B13 = 11. Total 19 comparators + candidate.

## 6. Data

- `data/external/burdenko_clinical.csv`, 180 rows; images not used.
- POP: IDH-negative, RT end present, >= 2 post-RT visits, n = 83 (datacheck `POP_idhneg_rt_ge2_post_rt_visits`); 36 death dates, 47 blank; all deaths after last scan (`POP_death_after_last_fup` = 36); all-cohort last-scan-to-death gap median 197.5 d (IQR 86.75-410.25).
- Dates shifted per patient (datacheck `note_dates`); TCIA says treated 2014-2020 while `max_date_in_file` is 2008-03-17, so calendar-era checks are impossible.
- Visit count: TCIA says 1-8 studies; file has up to 10; 3 POP patients have 9-10 visits. Sensitivity truncates at 8.
- Blank death meaning undocumented (datacheck `blank_death_meaning`, quoting the TCIA page: "death date is available for 78 patients (anonymized with preserved time shift)"); TCIA URL logged at L1c.
- L0 count table (labels/dates only, before lock; no OS cross-tab): first-P calls in POP; first-P at <= 84 d with a later visit; visits at >= 270 d with a usable k+1 label under C1/C2/C3; per-estimand feasibility thresholds: >= 20 informative reversals for any specificity-shape parameter (else shape fixed flat and stated), >= 50 visit pairs in the E3 window (else E3 descriptive).
- L1d second cohort (logged, hit counts): LUMIERE (spent; reported to have per-visit RANO labels + dates; confirm on primary pages), UCSF-PDGM, RHUH-GBM, other TCIA/IvyGAP longitudinal sets. A spent cohort may be used only for transportability of E3/E4 descriptives, never as a success test. If none: "single cohort; generalisation not tested".

## 7. Real-data OS analysis (E2, estimation only) and E4

- Clock RT end; landmarks s = 90, 180 d (chosen after exposure, disclosed); pre-specified sensitivity landmarks 120, 270 d.
- Risk set: >= 1 post-RT visit <= s and no death <= s. **Counts and deaths after s under this rule are not yet computed**; r2/datacheck values 77/60 at risk and 36/33 deaths used a different rule. L0 prints them; E2 runs only if >= 30 deaths after s.
- Censoring: primary blanks censored at last scan + 197.5 d (section 11).
- IPCW: Cox censoring model (visit count to s, imaging span to s); stabilised weights; truncated at 1st/99th percentile; report weight distribution and censoring-model C. IPCW does not address unknown vital status; stated.
- Metrics: Uno C between models on continuous P(Prog at s), tau = s + 365 d primary (below reverse-KM median follow-up 502 d, `POP_reverse_KM_median_followup_days`), s + 540 d sensitivity. Rules vs models: prevalence-matched binary calls only. Paired patient bootstrap, 2000 resamples. CIs only.
- E4 vs B4 per 100 patients, bootstrap CIs.

## 8. Real-data non-OS check (E3)

- Cross-fitted filtered P(Prog at k) vs label at k+1.
- **Window t_k >= 270 d** (g(270) = exp(-3) = 0.050). The r2 claim that the term is "near zero" at 84 d was wrong (g(84) = 0.39). Window < 270 d reported as "consistent with design, not independent evidence".
- Hypothesis-generation note (corrected): the audit showed 12/27 reversals overall, 3/8 at <= 84 d and 9/19 after 84 d (audit `B1_by_timing`).
- Clustering: patient-level cluster bootstrap (2000) for slope, intercept, Brier and for the slope difference vs comparators.
- Precision gate: if the 95% CI half-width of the slope difference exceeds 0.1, E3 is "uninformative" (not pass, not fail). Expected half-width computed at L4 from simulation and printed before lock.
- Reference coding per Ps coding as r2. Weak point: next label is reader agreement, not truth.

## 9. Simulation (E1, E1-PFS)

### 9.1 Truth families (recounted)
- Nested/near-specified: W (RT-clock emission + Weibull), M1 (b = 0), M3 (MGMT-dependent emission), M6 (linear emission decay to 120 d), M9 (protocol schedule with W truth).
- Truly misspecified (no RT-clock emission shape matching any candidate): M2 (step hazard at 6 mo, flat Sp), M4 (two reader types with different Se, flat Sp), M5 (informative scheduling, flat Sp), M7 (emission and hazard on visit index), M8a (msm-pci generated), M8b (HSMM generated), M8c (JM generated), M8d (rule-generated: labels from B4 logic plus noise), M10 (literature-curve truth: PsP incidence and timing set by a person blind to MC-PFS, if obtained at L1b; else omitted and logged "all truths author-designed").
- Each x Se-error in {0.05, 0.15, 0.30} x n in {83, 500}.
- PsP rate: **primary = literature grid {10%, 20%, 30%}** (pending page-level sourcing at L2; if not sourced, the grid is labelled "author-chosen round values"). L0-calibrated values are a sensitivity.
- Home-cell check: B10d must be best or within MCSE of best in M8a; B15 in M8b; B12 in M8c; B4 in M8d. Failure -> implementation debugged before L5, logged.
- 1000 replicates per cell; seeds and code hashed before L3b results are viewed.

### 9.2 MCSE
Replicate SD / sqrt(1000) per cell and estimand.

### 9.3 Formulas
- IBS: mean over replicate patients and over t on a 7-d grid in [0, 365] of (P^(Prog by t) - 1[T <= t])^2, censored at end of simulated follow-up.
- Excess MAE: oracle O_i = first visit >= T_i; err_i = |T^_i - O_i| if called; missed progressors: penalty sensitivity {0, 45, 90, 180} d, and a censored-error version (error censored at last visit). False-call rate among true non-progressors at the same threshold.
- E1-PFS: bias and RMSE of median PFS, PFS(182 d), log-HR (two arms, HR in {1, 0.7}).

## 10. Power and precision (P1, before lock)
At n = 83 with POP visit patterns: SE of C and Delta C; minimum detectable Delta C per primary pair; expected E3 CI half-width; probability that f is identifiable (3C). Printed next to every real-data number.

## 11. Censoring and death data
- **Primary: blank death censored at last scan + 197.5 d** (all-cohort median last-scan-to-death gap; deaths all occur after last scan, `death_on_or_before_last_fup` = 0).
- S1 censor at last scan; S2 restrict to death date or last imaging > 365 d; S3 KM-IPCW; S4 tipping point (blank deaths at last visit + {90, 180, 365} d); S5 exclude blanks. Direction of any E2 statement reported under all.

## 12. Decision rules (frozen from r3; any change in r4 must be listed as a diff with reason)

Deliverable A (benchmark) has no success/failure; it reports the full ranking by family with MCSE.

Deliverable B (only if N-gate passes) hierarchy:
1. **H0 (identifiability/novelty):** fitted MC-PFS not within 1e-3 log-lik of its reduced form (flat f) or of nhm/Gu on L3b data. Else "no new element" -> Partial.
2. **H1 (simulation):** equal-family-weight mean of (IBS_MC-PFS - IBS_best-competitor-in-family) across truly misspecified families, 95% MCSE CI upper bound < 0; **and** E1-PFS |bias| of median PFS lower than the best competitor by >= 14 d (half the 28 d reference; MID caveat applies), **and** false-call rate no higher than that competitor's + max(2 MCSE, 0.02). Per-family results secondary; share of families with improvement >= 28 d reported.
3. **H2 (real data):** E3 slope difference vs B10d/B10e CI excludes worse-than-0.1, or E3 "uninformative" (then H2 is reported as uninformative, outcome capped at Partial).

Outcomes:
- Success (method): H0-H2 pass, novelty survives L1. Wording: "in simulation, MC-PFS gave less biased PFS summaries than the pre-specified key comparators; single cohort; reader-agreement check only".
- Partial: H0 or H1 fails, or H2 uninformative. Deliverable A reported; method claim withdrawn.
- Failure: N-gate kills MC-PFS, or identifiability fails (3C). Deliverable A is the Track B result; uniqueness rule not met.

## 13. Lock steps and gate outputs
- L-r3 (now): commit r3, compute SHA-256 (LF), tag `plan-trackB-r3-2026-12-15`. Thresholds in section 12 frozen from this tag.
- L0: labels/dates-only counts (section 6); then death-column counts only (risk sets, deaths after s under the new rule, S2 n). Printed before lock.
- L1 / N0-N4: novelty search and nhm numerical check. Gate output: Partial/Failure templates.
- L1b: user contacts >= 2 end users and 1 biostatistician; optional blind M10 author. L1c: TCIA query. L1d: second cohort.
- L2: rule definitions, PsP grid sources, MID, curation/PFS-bias literature.
- L3: code, unit tests, msm/nhm agreement, B12 pilot (frozen). L3b identifiability.
- L4: simulation, P1, home-cell checks. Numbers written into r4.
- L5: freeze r4 + code + CSV hashes; tag `prereg-trackB-newmethod-<date>`; L6 script refuses to run on mismatch.
- L6: one real run; OS column loaded only by E2 after E3/E4 are written.

## 14. Exposure disclosure
As r2 (datacheck keys: KM median OS 635 d; reverse-KM 502 d; death-time distribution; gap 197.5 d; landmark deaths 36/33 under dropped rule; visit/MGMT/IDH counts; audit B1, B1_by_timing, B2, Ps transitions). Landmarks 90/180 d, tau values, S4 values and the 197.5 d censoring offset were chosen after exposure; alternative landmarks 120/270 d and tau s+540 d are pre-specified sensitivities. No label/rule/model-vs-OS association computed. Single unblinded author.

## 15. Weakest points (next to every result)
1. No verified new method; MC-PFS novelty unverified and judged likely incremental.
2. E1 is simulation; most truths author-designed.
3. Real data: n = 83, 36 deaths; E2 estimation only; specificity shape likely unidentifiable.
4. E3 is reader agreement, not truth.
5. Label-only rule approximations; no steroids/clinical status.
6. Ps timing and blank-death meaning undocumented.
7. Single centre; second cohort not found yet.
8. No end-user or external statistician input.
9. MID unvalidated.

## 16. Result templates
16.1 Success: "Misclassification-corrected PFS from label-only assessments with time-varying specificity: a simulation study and single-cohort application". Figures: IBS/E1-PFS by family vs best competitor; E3 (>= 270 d); E4.
16.2 Partial (expected): "Label-only methods for dating glioblastoma progression: a pre-registered benchmark of 19 rule approximations and latent models (simulation and one public cohort)". Main sentence form: "across <k> truly misspecified families, no method was best in all; <method> had the lowest mean IBS (diff <x>, 95% MCSE CI <..>)".
16.3 Failure: "Latent-state dating of glioblastoma progression from reader labels: existing multistate tools already cover it, and the specificity shape is not identifiable at n = 83". Contents: nhm equivalence, identifiability, benchmark ranking, locked audit.
Each template has its headline figure and one-paragraph abstract drafted at L4 with blanks only for numbers.

## 17. What r3 changed (diff list from r2)
Withdrew RTC-LPE claim (nhm); new candidate MC-PFS with N-gate; corrected section 8 timing claim and g(84) math; E3 window 270 d; B1 CI and population label; M9/M4/M5 regrouped; aggregate H1 vs best competitor; IBS single primary; penalty and threshold sensitivities; prevalence-matched thresholds; cluster bootstrap + precision gate for E3; censoring primary changed; IPCW spec; tau 365; literature grid primary; home-cell checks; B10e/B10f/E-Gu added; B15 fair emission; B11 secondary; B12 frozen; MGMT dropped; count table; L0 feasibility table; r3 tag step; wording softened.

## 18. What r3 could not fix (honest)
- **Novelty cannot reach 8/10 now.** The only previous element is covered by nhm; the replacement candidate is unverified and probably incremental over Gu et al. 2015. Only the L1 full-text search can change this.
- **Clinical relevance** stays below 8 until real end users answer (needs the user to contact people) and >= 2 full-text works on PFS misdating cost or label curation are found (L2).
- No real-data reference standard (needs images under NIH controlled access + a reader).
- No second cohort confirmed (L1d not run).
- Recomputed landmark risk sets/deaths, L0 feasibility counts, P1 precision and L3b identifiability are not computed (code not written; plan rule forbids running before lock steps).
- Page-level sources for PsP incidence grid, Radbruch/Hoosemans/Brandes values, rule definitions, MID.
- Independent truth author (needs another person).
- nhm coverage verified from documentation only, not by fitting (N0).
