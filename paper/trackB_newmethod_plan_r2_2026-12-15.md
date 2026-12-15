# Track B new-method plan r2 (2026-12-15)

Status: DRAFT r2. Not locked. No analysis code written. Nothing below is a result. Supersedes r1 (`paper/trackB_newmethod_plan_r1_2026-12-15.md`, kept unchanged). Standalone: no section of r1 is needed to read this.
Scope: Track B only. Track C waits until Track B is finished (user, 2026-12-15).
Working name: **RT-clock latent progression estimate (RTC-LPE)**.

Abstract-level framing (fixed): *a single-centre, exploratory, label-only method that estimates when progression occurred from a sequence of reader response labels and visit dates. Intended use: retrospective curation of progression labels in imaging datasets and PFS-dating sensitivity analyses. Not a bedside tool. The pseudoprogression hypothesis was generated on this cohort (locked audit keys B1, B2), and the author saw marginal and survival summaries of the analysis population before writing this plan (section 14).*

Honest position on the uniqueness rule: **as of r2 the method claim is unverified.** It becomes a "new method" only if (i) the L1 prior-art search finds no published equivalent, and (ii) RTC-LPE beats the reducibility baseline B10d (section 5.2) beyond a pre-set margin in truly misspecified simulation cells. Otherwise the deliverable is relabelled "new application plus benchmark", and the user's rule is reported as not met.

## 0. What changed from r1, and why

| r1 problem (reviewer / red team) | r2 change | Section |
|---|---|---|
| "Misspecified" cells overcounted (M1 nested, M3/M6 keep RT-clock PsP) | Families relabelled: nested/near-specified (W, M1, M3, M6) vs truly misspecified (M2, M4, M5, plus new M7 no-RT-clock, M8 competitor-generated, M9 protocol schedule). Win required in the truly misspecified group | 9, 12 |
| Novelty reducible to msm with `pci` + misclassification covariates | B10d added (msm, `pci` cuts at 84/180/365 d on hazard + time-since-RT misclassification covariate) and B15 hidden semi-Markov (Weibull sojourn, no PsP). Pre-set margin: no method claim unless RTC-LPE beats B10d | 4, 5.2, 12 |
| Rules scored unfairly on continuous Uno C | Rules compared to models only on binary-at-landmark metrics (thresholded model call). Continuous C only between models | 7 |
| Risk set used future information | Risk set at s uses only information at or before s | 7 |
| Differential censoring | IPCW with covariates (visit count, imaging span to s) is primary; tipping point S4 co-primary | 7, 11 |
| NI test cannot pass (SE 0.04-0.05 vs margin 0.05) | NI removed. OS analysis (E2) is estimation only and is not in the success rule | 1, 10, 12 |
| E3 partly circular (PsP term built for early reversals) | E3 primary window = visits >= 84 d after RT end; < 84 d window labelled "consistent with design, not independent evidence"; Ps-labelled next visits excluded; reference coding stated per Ps coding | 8 |
| Simulation calibrated on the test cohort | Literature grid of PsP rates run alongside L0 calibration; dependence on L0 reported | 9 |
| Identifiability with 27 two-visit patients | Fallback model fixed now; if fallback collapses to B10b/B14, outcome = Failure, no re-planning | 3A, 12 |
| E1 MAE undefined for non-progressors / missed calls | Formula written (section 9.3); oracle (visit-grid) MAE subtracted | 9 |
| No MCSE / margin on simulation wins | Win needs difference > max(2 MCSE, 7 d) | 12 |
| B12/B13 underspecified, possible OS leakage | B12 event and B13 outcome defined now; label-derived only; no comparator touches OS | 5.2 |
| No multiplicity control | Fixed hierarchy for confirmatory claims; everything else descriptive | 12 |
| Exposure disclosure incomplete | All outcome summaries already seen listed with keys | 14 |
| "44.4% contradicted" overclaim | Reworded with CI, alternative variant noted | 2 |
| Result templates deferred | Three templates written now | 16 |
| No outputs for gate failures | Pre-written outputs per gate | 13 |
| Protocolised visit timing confounds RT-clock | Simulation cell M9 with TCIA protocol schedule independent of state | 9 |
| No search for second cohort | One logged search step (L1d) with named candidates; single-cohort if none qualifies | 6 |

## 1. Question and estimands

Question: from reader labels and visit dates alone, does a latent-state model with a radiotherapy-clock pseudoprogression (PsP) emission and an RT-clock progression hazard date progression more accurately than (a) label-only approximations of published response rules and (b) existing latent, semi-Markov and joint models, including the closest reducible msm specification?

- **E1 (primary, simulation):** excess progression-date error over the visit-grid oracle, plus landmark Brier score of "progressed by s" (co-primary). Formulas in 9.3. Only simulation has a known truth.
- **E3 (primary real-data check, non-OS):** cross-fitted calibration of filtered P(Prog at visit k) against the label at visit k+1, primary window visits >= 84 d after RT end (section 8).
- **E2 (real data, estimation only):** landmark OS discrimination. Not a test, not in the success rule. Reported with CIs and the precision statement "minimum detectable difference at n = 83: <P1 value>".
- **E4 (clinically readable, descriptive):** at s = 90 and 180 d, per 100 patients, how many change progression status vs the RANO 2.0 label-only approximation (B4), in each direction, plus median date shift in days. These are reclassifications, not avoided errors.
- **Minimal important difference for dating (MID):** 28 d, chosen because it equals the shortest confirmation interval in the compared rules (mRANO/RANO 2.0 4-week confirmation). This is an author choice anchored to the rule grid, not a validated clinical MID; stated next to every E1/E4 number. [V at L2: search for a published PFS assessment-interval MID; replace if found, log before L4.]

## 2. User and relevance (re-scoped)

Supported use: retrospective curation of progression labels in imaging datasets, and PFS-dating sensitivity analyses. Evidence that label noise matters in this cohort: in the locked audit, 12/27 first P labels (44%, 95% CI 26-65%) were followed by a non-progression label at the next visit (audit key `B1`; an alternative variant gives 12/29, also in the audit file). "Followed by X" is not proof the P was wrong; the X could be the reader error.

Not supported: bedside decisions, treatment change, prospective scan timing. Part C is hypothesis-generating only.

Not fixed in r2 (stated in every write-up until done):
- No end user has been consulted. L1b (section 13) asks the user to contact >= 2 people (one neuro-oncology reader or trial statistician, one imaging-dataset curator) with three fixed questions: would a label-only date estimate be used; what date shift (days) would change a curation decision; which comparator rule they use. Claude does not send messages. If no answer before lock: "user need not externally confirmed".
- Published use of Burdenko labels as ML ground truth is not yet cited at page level. L1 must name and cite each such paper found (STRIDE, arXiv 2610.08848, abstract-only so far). If <= 1 is found, the "benchmark curation" motivation is reworded to "general label-curation tool" and Burdenko-specific relevance is dropped from the abstract.
- No real-data reference standard (histopathology, second reader) exists in the file. A blinded re-read of contested cases needs image access (NIH controlled) and a reader; listed as future work, not planned.

## 3. Method (RTC-LPE)

### 3A. Model (the one new element, stated as a likelihood)

Hidden state S(t) in {N, P}; P absorbing for imaging. Clock t = days since RT end. Visits at t_1 < ... < t_m; observed labels y_j in {P, X} (coding in 5.1).

- Hazard N -> P: h(t) = (k/lambda)(t/lambda)^(k-1) (Weibull on the RT clock, not on sojourn since an entry time; time-inhomogeneous Markov).
- Emission: P(y = P | N, t) = expit(a + b g(t)), g(t) = exp(-t/90) (primary); P(y = X | P) = c (constant).
- Likelihood per patient: L = sum over the latent first-entry interval j* in {1..m, never} of P(entry in (t_{j*-1}, t_{j*}]) * prod_{j<j*} e_N(y_j, t_j) * prod_{j>=j*} e_P(y_j), with P(entry in (u, v]) = exp(-H(u)) - exp(-H(v)), H(t) = (t/lambda)^k.

What existing tools do: msm fits time-inhomogeneous hazards only as piecewise-constant (`pci`) and emissions with time-varying covariates; hsmm/mhsmm fit semi-Markov sojourns in discrete time on a regular grid. The candidate new element is the **joint continuous parametric RT-clock hazard plus a smoothly decaying RT-clock false-positive emission, fitted to irregular panel data**. Whether this is a methodological contribution or a reparameterisation of msm-`pci` is exactly what B10d tests (section 12). If B10d is within margin, the claim is withdrawn to "application".

Identifiability: with only a first-entry interval and a few labels per patient, b and k both act early on the same clock. Pre-lock gate L3b: 500 simulated cohorts, n = 83, real visit-count distribution (27 with 2 post-RT visits, 24 with 3, 32 with >= 4; datacheck `POP_post_rt_visit_count_distribution`), and the TCIA protocol schedule (first follow-up ~3 weeks, second 2-3 months after RT; datacheck `tcia_notes`). Report bias, RMSE, 95% coverage for (a, b, c, k, lambda), boundary/non-convergence share, and observed Fisher information per parameter; separately for 2-visit and 3-visit patients.

Fallback, fixed now and final:
- If coverage(k) < 0.85 or non-convergence > 10%: k = 1 (model F1).
- If additionally coverage(b) < 0.85: g(t) = 1[t < 84] with b free, k = 1 (model F2).
- Whichever model passes is the only model tested. If F2 also fails, outcome = Failure (template 16.3), no re-planning.
- MGMT on b (secondary): POP MGMT = 37 negative, 19 positive, 27 blank (datacheck `POP_mgmt_counts`); run only if >= 15 first-P events in each non-blank level at L0, else dropped.

Fit: maximum likelihood, forward recursion (Python), checked against R msm on the b = 0, k = 1 case (log-likelihood agreement 1e-4).

### 3B. Output
At landmark s, only visits <= s. Output = filtered P(Prog at s). Binary call at 0.5 used for rule comparisons and E4. Smoothed dates descriptive.

### 3C. Confirmation interval (simulation only, no success weight)
After a first P at t1, choose delay d minimising w * E[detection delay | P] + (1 - w) * P(false call | N), w in {0.25, 0.5, 0.75}; d on a 7-d grid within the 5th-95th percentile of observed post-RT gaps (L0). Compared with 28 d, 4 wk, 4-8 wk, 12 wk. Known close prior art: surveillance-interval optimisation in multistate screening models; this part is not claimed as new.

## 4. Novelty: claim, evidence, limits

Components are standard (msm misclassification HMM, Jackson & Sharples 2003; covariate misclassification, Titman & Sharples 2010, PMID 19654169; semi-Markov misclassification models by Titman & Sharples; hidden semi-Markov packages). Claimed contribution, conditional:
1. the jointly fitted continuous RT-clock hazard + decaying RT-clock PsP emission (3A), **only if** it beats B10d and B15 (section 12);
2. a frozen, fully specified benchmark of 9 label-only rule approximations and 8 latent/joint models on one public cohort, with a full ranking by simulation cell (this stands whatever wins; not a "method");
3. Part C (minor, simulation-only).

Search status, honest: r0 screened ~78 records at abstract level; r1 and the red team each ran one web search (no HMM on RANO labels found; Neal 2013, PMID 23400596, is adjacent kinetic modelling). This is weak evidence. Not fixed in r2: the full L1 search and full-text reads. L1 is a hard gate (section 13) with these required areas and the closest 3-5 papers each, each given a one-line formal difference:
- misclassified multistate/HMM panel models outside neuro-oncology (cervical screening/CIN, dementia staging, CKD);
- Bayesian latent-class "true progression" models for iRECIST/immunotherapy pseudoprogression;
- interval-censored PFS dating (Sun; Zhang & Sun);
- joint latent-class models (lcmm, Proust-Lima) and JM;
- hidden semi-Markov (hsmm, mhsmm, SemiMarkov);
- neuro-oncology: Youssef 2023 (PMID 37027809), Heugenhauser 2026 (PMC12986764), Ji 2021 (PMC8099465), STRIDE (arXiv 2610.08848), Neal 2013, Titman & Sharples 2010; locate or drop Cheung 2022, Ramakrishnan 2023, Park 2024 (not located in r0/r1; dropped from the table if not found at L1).
L1b also asks the user to obtain one written comment from a multistate-model biostatistician on novelty (logged, or "not obtained").

Every novelty sentence in any output carries: "prior-art search completed on <date>, full texts of N papers read; unverified: ...".

## 5. Labels and comparators

### 5.1 Label dictionary (locked audit mapping, `paper/trackB_plan_loop5_2026-12-14.md` section 4; `src/trackB_label_lookup.json`)

| Code | Raw label | Meaning |
|---|---|---|
| P | progression | progression call |
| Ps | pseudo progression | PsP label |
| D | distant progression | progression (P) in primary |
| X | response / stable | non-progression |
| U | blank / other | skipped |

Ps timing is undocumented. Codings: **C1 (primary) Ps = P**; C2 Ps = X (possible leakage, sensitivity); C3 Ps = P in input, Ps visits used only as an E3 reference. Success requires C1 and C2 to agree in direction on E3 (section 12). Visits on or before RT end excluded (12 in audit population, audit `data_quality.visits_on_or_before_RT_end`).

### 5.2 Comparators (identical patients, folds, landmarks, codings; equal tuning budget = same 5-fold patient-level cross-fit, same inner-CV grid size of 10 where a tuning parameter exists, same 20 random starts for likelihood fits)

Rules (label-only approximations, not RANO as practised; [V] details checked at L2 against primary papers, page logged):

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

Models:

| # | Model | Definition |
|---|---|---|
| B10 | Plain msm | constant hazard, constant misclassification |
| B10b | msm + time-since-RT misclassification covariate | g(t) as covariate |
| B10c | Ablation | Weibull hazard, b = 0 |
| **B10d** | **Reducibility baseline** | msm, `pci` cuts at 84/180/365 d on the hazard + g(t) misclassification covariate |
| B11 | Dawid-Skene latent class | no time order |
| B12 | Joint model (JM) | longitudinal: logistic mixed model of label P (C1) on time since RT, random intercept; event: **first P confirmed by P >= 28 d later (label-derived)**, censored at last visit; shared random-effect association; JM defaults; pilot on simulated W data must recover the event-time ordering (C > 0.6) before L4, else re-specified once and logged |
| B13 | Landmark penalized logistic | outcome: **"P at the next visit after s" (label-derived)**; features at s: n P, last label, time since first P, time since RT, visit count; ridge, inner CV |
| B14 | RTC-LPE, k = 1 | isolates Weibull term |
| **B15** | **Hidden semi-Markov** | discrete-time (7-d grid) HSMM, Weibull sojourn from RT end, constant emission, no PsP term (mhsmm) |
| (dropped) | lcmm joint latent class | run only if L1 finds an lcmm application to response-label sequences; else excluded with reason logged |

No comparator and no RTC-LPE step uses death or OS.

Not run (limits): STRIDE and image-based PsP models (no image access); hmmTMB/LMest (functionally covered by B10/B10b/B10d).

## 6. Data

- `data/external/burdenko_clinical.csv`, 180 rows; images not used.
- Analysis population: IDH-negative, RT end present, >= 2 post-RT visits, n = 83 (datacheck `POP_idhneg_rt_ge2_post_rt_visits`); 36 death dates, 47 blank (`POP_deaths_nonblank`, `POP_blank_death`); all deaths after last scan (`POP_death_after_last_fup`), gap median 197.5 d (all-cohort key `gap_last_fup_to_death_days_median_iqr_min_max`).
- Visit count: TCIA page says 1-8 follow-up studies, the file has up to 10 columns and 3 POP patients have 9-10 visits (datacheck `tcia_notes.followup_studies_per_patient`, `POP_post_rt_visit_count_distribution`). Rule: clinical-table visits are used as given; a sensitivity truncates at 8 visits. Not reconciled with TCIA (query L1c).
- Dates shifted per patient; treatment 2014-2020 (datacheck `note_dates`, `tcia_notes.treated`). Second-line therapy unrecorded.
- Blank death meaning undocumented (datacheck `blank_death_meaning`); no follow-up end date.
- L1d second-cohort search (logged, dates and hit counts): check LUMIERE, UCSF-PDGM, RHUH-GBM, and any TCIA/IvyGAP longitudinal set for per-visit response labels + dates + OS. Several of these are on the spent list: a qualifying spent cohort may be used only for **transportability of E3/E4 descriptives**, never as a test of success. If none qualifies: "single cohort; generalisation not tested", and the abstract headline excludes any clinical/OS framing.

## 7. Real-data OS analysis (E2, estimation only) and E4

- Clock: RT end. Landmarks s = 90, 180 d (90 d ~ RANO 2.0 12-week window, 180 d ~ 6-month PFS convention; fixed in r0 after marginals were seen, disclosed in 14).
- **Risk set (information at s only):** >= 1 post-RT visit <= s, no death date <= s. Loss of imaging after s is handled by censoring, not by exclusion. Counts recomputed at L0 under this rule (the r1 counts 77/60 used a different rule and are not used).
- Outcome: OS after s; blank = censored at last imaging visit (S1).
- **Censoring weights (primary):** IPCW from a Cox censoring model with visit count to s and imaging span to s.
- Metrics: between models, per-landmark Uno C on continuous P(Prog at s), tau = s + 540 d. **Rules vs models:** only binary-at-landmark metrics (Uno C of the thresholded call for every method, and E4 reclassification). Paired patient bootstrap, 2000 resamples. No hypothesis test; CIs only.
- E2 is reported only if the number of deaths after s in the risk set is >= 30 per landmark (L0 count); otherwise descriptive counts only.
- E4: reclassification vs B4 per 100 patients, both directions, bootstrap CIs; median date shift. Compared to MID 28 d.

## 8. Real-data non-OS check (E3, primary real-data)

- Cross-fitted filtered P(Prog at k) (visits <= k) vs label at k+1: calibration slope, intercept, Brier; RTC-LPE, B10, B10b, B10c, B10d, B15.
- **Primary window: visits k with t_k >= 84 d.** Here the PsP term should be near zero, so a gain is not built in by design. Pre-set expectation: RTC-LPE slope at least as close to 1 as B10d (no worse by > 0.1).
- Window < 84 d: reported, labelled "consistent with design, not independent evidence" (the author saw 12/27 early reversals).
- Reference coding: under C1 and C3, next-visit Ps labels are **removed** from the reference (not recoded); under C2 Ps = X in the reference, flagged. Visits whose k+1 is U use k+2 if present.
- C3 Ps-reference (descriptive): mean P(Prog) at Ps-labelled visits vs P-labelled visits; pre-set direction: lower at Ps.
- Weak point: next label is reader agreement, not truth.

## 9. Simulation (E1)

### 9.1 Truth families
- **Nested/near-specified:** W (RT-clock PsP + Weibull), M1 (b = 0), M3 (PsP depends on MGMT), M6 (linear PsP decay to 0 at 120 d).
- **Truly misspecified:** M2 (step hazard at 6 months), M4 (two reader types, different c), M5 (informative scheduling: shorter gap after P), **M7 (no RT clock: hazard and false-positive rate depend on visit index, not time)**, **M8 (data generated by a fitted B10d msm-`pci` model and by a B15 HSMM, two sub-cells)**, **M9 (TCIA protocol schedule 3 wk / 2-3 mo / then every ~3 mo, independent of state, with W truth — tests b recoverability under protocol timing)**.
- Each x c in {0.05, 0.15, 0.30} x n in {83, 500}. Nested group: 4 x 6 = 24 cells; misspecified group: 7 families (M8 counts as 2) x 6 = 42 cells.
- PsP rate: (i) L0 calibration on n = 83 (labels and dates only, death column not loaded) and (ii) a fixed literature grid of PsP incidence {10%, 20%, 30%} (the range commonly cited in PsP reviews; [V] page-level source at L2). Conclusions reported for both; "depends on L0 calibration" flagged if they differ.
- OS: omitted from the simulation (no literature OS link located; r1 rule applied now, not deferred).
- Independent truth: the user is asked (L1b) to have one other person set or perturb the parameters of M4 and M7 blind to RTC-LPE results; if nobody does, logged as "all truths author-designed".
- 1000 replicates per cell; seeds and code hashed before L4.

### 9.2 Monte Carlo error
Per cell and comparator: MCSE of every estimand by replicate SD / sqrt(1000).

### 9.3 E1 formulas
For replicate r, patient i, true entry time T_i (or none within follow-up), method call time T^_i (first visit where method calls P; none if never):
- Oracle: O_i = first visit time >= T_i (visit-grid limit).
- Among true progressors with an observed visit after T_i: err_i = |T^_i - O_i| if called; if never called, err_i = (last visit - O_i) + 90 d (penalty).
- Among true non-progressors: false call indicator.
- **E1a excess MAE** = mean err_i among progressors. **E1b** = landmark Brier of P(Prog at s) for s = 90, 180 vs truth. E1a and E1b are co-primary; the false-call rate is reported next to them.

## 10. Power and precision (gate P1, before lock)

In simulation at n = 83 with L0 patterns: SE of per-landmark C and of Delta C between two models; minimum detectable Delta C at 80% power for each pairwise model comparison. Fixed: E2 is estimation only regardless. The P1 values are printed next to every E2 number. No NI margin is used (r1's 0.05 margin had no citation and could not be met).

## 11. Censoring and death data

- S1: blank censored at last imaging visit (with covariate IPCW, primary).
- S2: restrict to patients with a death date or last imaging > 365 d after RT end (n within 83 counted at L0).
- S3: KM-IPCW (r1's primary; now a sensitivity).
- **S4 (co-primary): tipping point**, blank patients assigned death at last visit + {90, 180, 365} d. Any E2 statement must say whether its direction holds under all three.
- Second-line therapy unrecorded; post-progression survival descriptive only.

## 12. Decision rules (fixed; hierarchy; nothing added after L6)

Confirmatory hierarchy (stop at the first that fails; later steps become descriptive):
1. **H1 (simulation, misspecified group):** RTC-LPE (or the fallback model) has lower E1a than **B10d** with difference > max(2 MCSE, 7 d) in >= 2/3 of the 42 misspecified cells, and E1b not worse beyond 2 MCSE in those cells.
2. **H2:** same as H1 against the key set B10b, B10c, B12, B13, B15, B4 (best rule).
3. **H3 (real data):** E3 primary window (>= 84 d), RTC-LPE calibration slope no further from 1 than B10d's by > 0.1, under C1 and C2 in the same direction.

Outcomes:
- **Success (method):** H1-H3 pass. Wording: "in simulation, including truths generated by competing models, RTC-LPE dated progression more accurately than all tested label-only methods; on real data its later-visit calibration was not worse". Still "single cohort, author-designed simulation for some truths".
- **Partial (application + benchmark):** H1 fails but H2 passes, or H1-H2 pass and H3 fails. Wording: the RT-clock structure is not distinguishable from msm with piecewise hazards; benchmark ranking reported. Method claim withdrawn.
- **Failure:** H2 fails, or fallback F2 fails identifiability. Reported as a negative methods-comparison result.
- Always reported, whatever the outcome: full ranking of every comparator by cell with the conditions under which each wins (secondary endpoint), nested-group results separately, E2 estimates, E4, Part C.
- Strict-win table (beats every comparator in a cell) reported separately; not the criterion.

## 13. Lock steps (binding order) and gate outputs

- L0: labels/dates-only marginals on n = 83 (death column not loaded): first-P timing, Ps share, gap percentiles, MGMT first-P events per level. Separately (death column loaded, counts only): risk-set sizes and deaths per landmark under section 7, S2 n.
- L1: prior-art search (section 4), logged query strings, databases (PubMed, Europe PMC, Google Scholar, arXiv/medRxiv, GitHub), dates, hit counts; full texts of the closest 8-12. **Gate output if (1) is found published:** deliver Partial template as "external benchmark of <published method> on Burdenko labels vs rule approximations"; no re-planning.
- L1b: user contacts end users (section 2) and one multistate biostatistician; optional independent perturbation of M4/M7. L1c: user sends TCIA query (blank death, visit count). L1d: second-cohort search (section 6).
- L2: verify [V] rule details and PsP-rate sources; MID literature check.
- L3: code + unit tests per rule on hand-made sequences; msm agreement; B12 pilot. L3b identifiability gate. **Gate output if F2 fails:** Failure template.
- L4: simulation + P1. Numbers written into r3 before L5.
- L5: freeze r3 + code; SHA-256 (LF) of plan, code, CSV; git tag `prereg-trackB-newmethod-<date>`. The L6 script checks the tag hash and refuses to run on mismatch; logs one execution timestamp.
- L6: real run once. The OS column is loaded only by the E2 module, after E3/E4 are written to disk.

## 14. Exposure disclosure (everything already seen)

From `output/trackB_newmethod_datacheck_2026-12-15.json` (POP = analysis population, n = 83):
- KM median OS from RT end 635 d (`POP_KM_median_OS_days_from_RT_end`); reverse-KM median follow-up 502 d (`POP_reverse_KM_median_followup_days`).
- Death time from RT end median 482.5 d, IQR 375.25-676.25, range 122-1725 (`POP_death_days_from_RT_end_median_iqr_min_max`).
- Last scan to death gap median 197.5 d (all-cohort key `gap_last_fup_to_death_days_median_iqr_min_max`).
- Deaths after 90 d and 180 d landmarks: 36, 33 (`POP_landmark_*_deaths_after_landmark`); at-risk 77, 60 under the dropped rule.
- Visit-count distribution, MGMT, IDH, age, sex counts.
- Locked audit: B1 12/27 (variant 12/29), B2 17/57, B2 "possibly exposed" (`b2_exposure_status`; `paper/trackB_exposure_note_2026-12-13.md`).

Choices made after seeing these: landmarks 90/180 d, tau = s + 540 d, S4 values 90/180/365 d. Justification independent of them: 90 d ~ RANO 2.0 12-week window; 180 d ~ 6-month PFS convention; tau and S4 are round values; none is changed in r2. This cannot prove they were not influenced.
Not computed: any association between labels, rules or model outputs and OS. No blinding of analyst exists (single author); the commit-then-run mechanism (L5) is the only safeguard.

## 15. Weakest points (state next to every result)

1. Method novelty unverified until L1 and H1; components are standard.
2. E1 is simulation; nested truths and some misspecified truths are author-designed (M8 is competitor-generated).
3. Real data: 83 patients, 36 deaths; E2 estimation only.
4. E3 is reader agreement, not truth; hypothesis generated on this cohort.
5. Labels only; rules are approximations; no steroids/clinical status.
6. Ps timing and blank-death meaning undocumented.
7. Single centre; second cohort not yet searched.
8. No end-user or external statistician input yet.
9. MID 28 d is author-anchored, not validated.
10. Part C simulation only.

## 16. Result templates (drafted now)

16.1 Success — short methods paper. Title: "A radiotherapy-clock hidden Markov model for dating glioblastoma progression from response labels". Figures: model diagram; E1a by cell heatmap (misspecified vs nested) with B10d delta; E3 calibration (>= 84 d) per Ps coding; E4 reclassification bar per 100 patients. Tables: full comparator ranking; identifiability; E2 C with CIs and MDD. Limits section = section 15.

16.2 Partial — benchmark paper. Title: "Label-only methods for dating glioblastoma progression: a pre-registered benchmark of 17 rules and latent models". Main finding stated as e.g. "an RT-clock pseudoprogression term adds no accuracy over msm with piecewise hazards across 42 misspecified cells". Figures: ranking heatmap; condition map of which method wins where; E3; E4.

16.3 Failure — negative note. Title: "Latent-state dating of glioblastoma progression from reader labels is not identifiable / not better than rule approximations in a public single-centre cohort". Contents: identifiability results, simulation ranking, locked audit as the standalone Track B contribution.

## 17. What r2 could not fix (carried forward)

- Full L1 prior-art search and full-text reads (not done; gate).
- External end-user, curator and biostatistician input (requires the user to contact people).
- Real-data reference standard (needs images + reader).
- Second cohort (search not yet run; may not exist).
- Page-level citations for the PsP 12-week window, PsP incidence range, MGMT-PsP association and published Burdenko-as-ground-truth uses.
- Independent simulation truth author (requires another person).
