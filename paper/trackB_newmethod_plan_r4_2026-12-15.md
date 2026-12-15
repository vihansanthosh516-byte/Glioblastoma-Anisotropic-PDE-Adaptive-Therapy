# Track B new-method plan r4 (2026-12-15)

Status: DRAFT r4. Not locked. No analysis code written. Nothing below is a result. Supersedes r3 (`paper/trackB_newmethod_plan_r3_2026-12-15.md`, kept unchanged). Standalone.
Scope: Track B only. Track C waits until Track B is finished (user, 2026-12-15).

## Headline (read first)

1. **There is still no verified new method.** The user's uniqueness rule is **not met** at r4. r4 does not pretend otherwise. Several reviewer categories cannot honestly reach 8/10 from a plan revision alone; section 19 says which, and what outside action each needs.
2. **r4 runs the kill tests first.** Before any build, MC-PFS must survive two numerical equivalence tests (N0b msm, N0c nhm) and a full-text check of icensmis / Gu 2015. The red team's point is accepted: msm with `pci` (piecewise-constant baseline), an arm covariate on the intensity, and `misccovariates` built from a spline basis of assessment time very probably reproduces MC-PFS. **Prior expectation stated now: MC-PFS is not new.**
3. **Pre-committed stopping rule (red-team item 3):** if MC-PFS fails N0b/N0c/N1, or if L3b gives < 50% power for non-flat Sp at n = 83, Track B reports **"no new method; uniqueness rule not met"** with Deliverable A (benchmark). No new candidate is searched for after seeing L3b or any simulation output. A new candidate may be proposed only in a separate, newly hashed plan (r5) that lists everything already seen.
4. **One candidate component that may survive is named now, before any output (section 3E):** a **reversible-latent-state** model (true progression followed by true response to second-line treatment) jointly with **state-dependent visit timing**. Its novelty is also unverified; Lange et al. 2015 (Biometrics, joint multistate + informative observation times; to be read at L1) is the likely prior art. It is tested in the same N-gate. It is not promoted unless it survives.

Abstract-level framing (fixed): *simulation study of label-only progression dating, with an exploratory, descriptive application to one public single-centre cohort. Comparators are label-only approximations of RANO 2010 / mRANO / RANO 2.0 / iRANO / iRECIST; no claim is made against full clinical RANO assessment. The pseudoprogression/label-reversal hypothesis was generated on this cohort (locked audit B1, B2) and cannot be confirmed on it. The author saw survival summaries of the analysis population (section 14).*

## 0. What changed from r3, and why

| r3 problem (reviewer / red team) | r4 change | Section |
|---|---|---|
| msm (pci + covariate + misccovariates spline) probably equals MC-PFS; never tested | New gate N0b, run first; 1e-3 log-lik; failure cancels Deliverable B before code beyond the fit | 4 |
| icensmis/Gu 2015 not read | icensmis CRAN manual read 2026-12-15 (doc level, section 4); arXiv 1509.04080 full text at N1; icensmis run, not reimplemented | 4, 5.2 |
| No pre-committed stop | Stopping rule in headline item 3 | top, 12 |
| Truths calibrated on same cohort | Cohort-calibrated truths removed from every success rule; labelled "author-designed, cohort-informed" sensitivity only; H1 on misspecified + external families only | 9, 12 |
| P->X assumed to be false P | New truth family M11 (reversible latent state: true P then true response) | 3E, 9 |
| Benchmark unfair (spline Sp only for candidate) | msm, nhm, icensmis-style comparators given the same spline-Sp covariate where software allows; "best competitor" frozen on 50 independent pilot replicates | 5.2, 12 |
| No Turnbull / interval-censored baseline | B16 Turnbull NPMLE; B17 icenReg spline/PH interval-censored regression on (last non-P, first P] | 5.2 |
| No Bayesian latent comparator | B18 Stan 2-state HMM, weakly informative Beta priors on Se/Sp | 5.2 |
| Balasubramanian-Lagakos / Meier-Richardson-Hughes missing | Added to N1 search and as comparator B19 if a usable estimator is located; else logged "not located" | 4, 5.2 |
| Constant Se unjustified | Se(t) spline as sensitivity fit; joint Se(t)/Sp(t) identifiability reported at L3b | 3A, 3C |
| IBS favours probabilistic models | Primary rule-vs-model metric = prevalence-matched excess MAE + false-call rate; IBS primary only model-vs-model | 1, 12 |
| 14 d margin from unvalidated MID | 14 d margin removed. H1 = IBS criterion (model-vs-model) + MAE/false-call (rule-vs-model), intersection-union test | 12 |
| Conditional-independence labels, non-informative visits untested | Families M12 (Markov-dependent labels) and M5b (visit hazard depends on latent state); MC-PFS bias reported under both | 9 |
| Censoring primary uses outcome-derived +197.5 d | Demoted. S1 (censor at last scan) and S4 tipping range co-primary, shown side by side; E2 descriptive only | 7, 11 |
| E3 in-sample with respect to the hypothesis | E3 capped at "descriptive"; cannot count toward Success | 8, 12 |
| Unread external numbers in motivation | Radbruch 11.4%, Hoosemans 29.1%, Brandes removed from motivation until read at L2 | 2 |
| Treatment-HR estimand unsupported by real data | Log-HR is simulation-only and labelled so; dropped from real-data fit and clinical framing | 1, 3B |
| Scope too big | Frozen minimal core (section 5.3) with time budget; unfinished cells reported "not run" | 5.3, 13 |
| L-r3 hash not recorded | L-r3 and L-r4 hashes go in a separate lock note `paper/trackB_lock_note.md`; L6 script checks them | 13 |
| Threshold changes could loosen | Change rule: thresholds can only be tightened after any simulation output; every change timestamped | 12 |
| E3 window may hold few pairs | Pair count from label-blind dates computed at L0 before lock; window moved before any outcome if < 30 | 8 |

## 1. Question and estimands

Deliverable A (stands regardless): in simulation, how do label-only rule approximations, interval-censored survival estimators and existing latent multistate / misclassification models compare in dating progression and estimating PFS from reader labels and visit dates, under truth families including ones not designed by the author; and how much do they disagree on one public cohort (descriptive)?

Deliverable B (conditional on N-gate): does MC-PFS (or the 3E component) add estimation accuracy that no existing tool in section 5.2 reaches, in simulation?

Estimands:
- **E1a (primary, model vs model, simulation):** integrated Brier score (IBS) of P(progressed by t), t in [0, 365] d after RT end.
- **E1b (primary, rule vs model, simulation):** excess dating MAE over the visit-grid oracle at prevalence-matched call rate, paired with false-call rate among true non-progressors. 0/1 IBS for rules is secondary.
- **E1-PFS (simulation only):** bias/RMSE of median PFS, PFS(182 d) and log-HR between two simulated arms. Burdenko has no arm; log-HR is never estimated on real data.
- **E3 (real data, descriptive):** cross-fitted calibration of filtered P(Prog at k) vs label at k+1.
- **E2 (real data, descriptive):** landmark OS association, CIs only, under S1 and S4 side by side.
- **E4 (real data, descriptive):** reclassification vs B4 per 100 patients at s = 90, 180 d; share of first-progression dates moved across the 6-month landmark, with bootstrap CI (the worked "decision changed" example asked for by the reviewer).

MID: no validated MID exists in hand. r4 does not use a MID in any decision rule. E1b/E4 are reported in days with the note "no validated clinical MID; L2/L1b may supply one, reported but not used to decide".

## 2. User, relevance, evidence

Supported use: retrospective curation of progression labels and PFS-dating sensitivity analysis. Not bedside, not treatment decisions.

Real-data signal (hypothesis-generating, same cohort):
- Audit population n = 100 (audit `data_quality.n_population`): 12/27 first-P labels with a later labelled visit were followed by X (44.4%, Clopper-Pearson 25.5-64.7%, audit `B1`). By timing: 3/8 at <= 84 d after RT end, 9/19 after (audit `B1_by_timing`). The timing does not support an early-pseudoprogression mechanism. "Followed by X" is not proof the P was wrong (true response after second-line treatment is an alternative; modelled in 3E/M11).
- Ps -> X in 16/17 Ps transitions (audit `transition_tables_primary_rule...rows.Ps`), already exposed.
- POP n = 83 denominators are recomputed at L0 and replace the audit-population numbers in every analysis sentence (one population; CONSORT flow 180 -> 100 audit -> 83 POP printed at L0).

External relevance: **no external number is used in the motivation at r4.** L2 must read in full, with page numbers, >= 2 sources that quantify PFS dating error or BICR-vs-local discordance (candidates to locate: published BICR-vs-investigator PFS meta-analyses; Wen et al. 2023 RANO 2.0, J Clin Oncol). Radbruch 2015, Hoosemans 2025 and Brandes 2008 are re-admitted only after full-text reading. If < 2 found: abstract says "methods study of label-only progression dating" and drops the curation framing.

End users: not consulted. L1b requires the user (not Claude) to obtain written answers from >= 2 roles (trial statistician; BICR/neuroradiology reader) and 1 multistate biostatistician on msm/nhm/icensmis coverage. Answers logged verbatim in `paper/trackB_L1b_responses.md`. Until then the abstract says "user need not externally confirmed".

## 3. Deliverable B candidates

### 3A. MC-PFS (expected to fail N0b)
Latent first-progression time T_i, S(t|z) = exp(-H0(t) e^{beta z}), H0 monotone spline or piecewise exponential. Labels given T_i: logit(1 - Sp(t)) = a + f(t), f a 3-df spline of assessment time; 1 - Se constant (primary) or spline (sensitivity). Likelihood as r3 section 3A.
Reduced equivalents tested at N0b/N0c: msm 2-state progressive, `pci` at the same knots, arm covariate on the 1->2 intensity, `misccovariates` = B-spline(t_ij, 3 df); nhm with spline intensity and the same observation covariate. If log-lik gap < 1e-3 on 3 simulated datasets: MC-PFS is declared **not new** and Deliverable B's MC-PFS arm is cancelled.

### 3B. Outputs
Corrected S(t), median PFS, PFS(182 d) with sandwich and bootstrap CIs; log-HR in simulation only.

### 3C. Identifiability and power (L3b, before any real fit, now mandatory before lock)
500 simulated cohorts at n = 83 with the POP visit-count distribution (27/24/8/10/7/1/3/2/1 for 2..10 visits, datacheck `POP_post_rt_visit_count_distribution`). Truth for Sp(t): **external or author-designed, not cohort-calibrated**: flat; monotone decline over 0-180 d with amplitude from L2 sources (if none, labelled author-chosen). Cohort-calibrated truth (3/8 vs 9/19) only as a labelled sensitivity. Report power of LR test for non-flat f; joint Se(t)/Sp(t) identifiability. **Rule (frozen): power < 80% -> f fixed flat in any real-data fit; power < 50% -> Deliverable B is simulation-only in title and abstract.** Expected: power < 50% (27 informative reversals in the audit population; reviewer rule of >= 20 per df would need 60).

### 3D. Dropped
MGMT-on-specificity (POP MGMT positive n = 19, datacheck `POP_mgmt_counts`). Real-data log-HR. RT-clock exp(-t/90) emission (kept only inside comparators B10b/B10e).

### 3E. Second candidate component, named before any output
Reversible latent progression (states N, P-true, R = response after progression) plus a visit-intensity model that depends on latent state (suspicion-triggered scans), fitted jointly with label misclassification. Purpose: separate "false-positive P" from "true P followed by true response", which MC-PFS cannot. Likely prior art to check at N2: Lange, Hubbard, Inoue & Minin 2015 (Biometrics; joint multistate and informative observation times), msm with `obstype`/exact-death options, cthmm literature. If any reproduces it to 1e-3 log-lik or term-by-term: cancelled. Identifiability at n = 83 is expected to be poor; same 3C rules apply.

## 4. Novelty: status and N-gate (runs first, before any other build)

Checked so far (doc level only):
- nhm CRAN docs (Titman 2011): covers the r2 RTC-LPE model (r3).
- **icensmis CRAN manual, read 2026-12-15** (cran.r-project.org/web/packages/icensmis/icensmis.pdf): fits baseline survival "in the presence of error-prone diagnostic tests and self-reported outcomes"; data simulator takes scalar `sensitivity` and `specificity`, pre-scheduled `testtimes`, covariates (`betas`, two-group), missingness designs MCAR/NTFP, `negpred`, `time.varying` covariates. At doc level Se/Sp are scalars, not functions of test time. Not yet checked: whether the fitting functions accept per-test Se/Sp. This is the nearest prior art; MC-PFS's only delta at doc level is time-varying Sp (and a spline baseline vs discrete-time baseline).
- Gu et al. 2015 (PMC4729390; arXiv 1509.04080) and Gu 2016 design paper (PMC5012924) exist; full text not yet read.

N-gate steps (logged: database, query string, date, hit count, in `output/trackB_novelty_log_<date>.jsonl`):
- N0b: msm reduced-form fit vs MC-PFS (3A). N0c: nhm reduced-form fit. N0d: icensmis fit with per-test Se/Sp if the API allows.
- N1 full texts: Gu 2015 (arXiv 1509.04080), Gu 2016, Balasubramanian & Lagakos (2001/2003), Meier, Richardson & Hughes 2003 (Biometrics), PMC12869679 (augmented likelihood with repeated error-prone auxiliary outcomes), the most recent semiparametric/Bayesian error-prone-outcome survival estimator found.
- N2: msm (Jackson 2011 J Stat Softw; Jackson & Sharples 2003), nhm, Titman & Sharples 2010, Lange et al. 2015, flexmsm, smms, hmmTMB, cthmm.
- N3: iRECIST pseudoprogression latent-class/mixture-cure; interval-censored PFS (Sun; Zhang & Sun).
- N4: neuro-oncology label-only methods (Youssef 2023 PMID 37027809; Heugenhauser 2026 PMC12986764; Ji 2021 PMC8099465; Neal 2013 PMID 23400596).
- Output: term-by-term likelihood table (candidate vs 5 closest). Any component present -> cancelled.

Honest prior: both candidates are more likely than not to be cancelled. Novelty cannot score 8/10 until one survives N0-N4 and a biostatistician (L1b) agrees.

## 5. Labels and comparators

### 5.1 Labels
Unchanged locked mapping (`paper/trackB_plan_loop5_2026-12-14.md` section 4; `src/trackB_label_lookup.json`). Visits on/before RT end excluded.

### 5.2 Comparators (benchmark scope: **label-only methods**; image-based PsP methods tabulated as not runnable, no image access)
Rules B1-B9 as r3 (label-only approximations). Rules are also scored against a confirmation-delayed oracle.
Models:

| # | Model | Note |
|---|---|---|
| B10 | msm constant | |
| B10d | msm-pci + **spline-Sp misccovariate** | same flexibility as MC-PFS (fairness) |
| B10e | nhm + spline obs covariate | |
| B15 | HSMM, same emission | |
| B16 | Turnbull NPMLE on (last non-P, first P] | new, plain trialist baseline |
| B17 | icenReg PH/spline interval-censored | new |
| B18 | Stan 2-state HMM, weakly informative Beta Se/Sp | new, Bayesian small-n |
| E-Gu | icensmis (CRAN), run as published; plus per-test Se/Sp if API allows | not reimplemented |
| B19 | Balasubramanian-Lagakos / Meier-Richardson-Hughes estimator | if located at N1, else "not located" |
| B12, B13, B11, B10b, B10f | secondary | as r3 |

Validation gate for any comparator implemented from a paper (B19, any E-Gu extension): reproduce one published simulation table or worked example within MCSE before L4; logged.
No comparator or candidate uses death or OS.

### 5.3 Minimal frozen core and budget
Primary core: B1, B4, B10d, B10e, B16, E-Gu (icensmis), B18, MC-PFS/3E if alive = 7 comparators + candidate. Truth families in core: 6 (M2, M5b, M8a, M8d, M11, M12) at n = 83, plus M10 if obtained. Replicates sized so MCSE of IBS difference <= 0.002 (estimated from 50 pilot replicates). Budget: N-gate 2 weeks; L3/L3b 3 weeks; L4 core <= 1,500 CPU-h. Everything else is an optional appendix. Unfinished cells are reported as "not run".

## 6. Data
- `data/external/burdenko_clinical.csv`, 180 rows; POP n = 83 (datacheck `POP_idhneg_rt_ge2_post_rt_visits`); 36 death dates, 47 blank; all 36 deaths after last scan; reverse-KM median follow-up 502 d.
- Dates shifted per patient; TCIA treatment years 2014-2020 vs file max 2008-03-17: era checks impossible.
- Visit columns: file has up to 10, TCIA page says 1-8. L0 reports per-visit-index missing and U rates and the count of patients with > 8 visits (3 in POP).
- Blank death meaning undocumented. L1c: user asks TCIA/submitters what blank means and for a data-cutoff date (Claude sends nothing).
- Second cohort (L1d): search LUMIERE (spent; descriptive transportability only), UCSF-PDGM, RHUH-GBM, IvyGAP. Record access and whether per-visit dated labels exist. If none usable: "single cohort; generalisation not tested", and no real-data superiority claim is made.

## 7. E2 (descriptive)
Landmarks 90/180 d (chosen after exposure, disclosed); 120/270 d sensitivity. Risk sets and deaths after s computed at L0 before lock. **S1 (censor blanks at last scan) and S4 (blank deaths at last scan + {90, 180, 365} d) shown side by side; neither called primary. The +197.5 d offset (derived from this cohort's death data) is sensitivity only.** Minimum detectable Delta C (P1) printed beside every C. Not in any success rule.

## 8. E3 (descriptive)
Cross-fitted calibration vs next label, cluster bootstrap. **In-sample with respect to hypothesis generation; cannot count toward Success.** Window: t_k >= 270 d if L0 (label-blind dates) gives >= 30 pairs with a usable k+1 label; otherwise the shortest window >= 180 d giving >= 30 pairs, fixed before lock; if none, E3 dropped.

## 9. Simulation
Truth families:
- External/blind: **M10 (literature-curve truth by a person blind to the candidate) is required for a Success outcome**; if not obtained, Success wording must say "all truth families author-designed".
- Misspecified (author-designed): M2 step hazard, flat Sp; M4 two readers; M5b visit hazard depends on latent state; M7 Sp depends on visit index; M8a msm-pci, M8b HSMM, M8c JM, M8d rule-generated; **M11 reversible latent state (true P then true response)**; **M12 Markov-dependent labels (y_ij depends on y_i,j-1) and patient random effect on Sp**; M13 Se time-varying.
- Nested (W, M1, M3, M6, M9) and cohort-calibrated cells: sensitivity only, excluded from H1.
- Se error {0.05, 0.15, 0.30}; n = 83 core, 500 appendix. PsP rate grid from L2 sources or labelled "author-chosen round values".
- Home-cell check as r3 (B10d in M8a, B15 in M8b, B12 in M8c, B4 in M8d).

## 10. Power and precision (P1, before lock)
L3b power (3C); SE and minimum detectable Delta C for E2; E3 pair count and CI half-width; E4 CI half-width. All printed in the lock note. If any real-data estimand is uninformative, it is labelled so in the abstract template before L6.

## 11. Censoring
S1 and S4 co-reported; S2 (restrict), S3 KM-IPCW, S5 exclude blanks, +197.5 d offset: sensitivities. IPCW cannot fix unknown vital status; stated.

## 12. Decision rules (frozen at L-r4 hash; only tightening allowed after any simulation output; every change timestamped in the lock note)
Deliverable A: no success/failure; full ranking with MCSE per family.
Deliverable B (only if N-gate passes):
1. H0: fitted candidate not within 1e-3 log-lik of its reduced form or any N0 equivalent.
2. H1 (intersection-union, each component one-sided alpha 0.05 via MCSE CI): (a) equal-family-weight mean IBS difference vs the best competitor (frozen on 50 independent pilot replicates) < 0 across misspecified + external families; (b) excess MAE at prevalence-matched call rate not worse than best rule by > 7 d (one week, the simulation 7-d grid unit; not a clinical MID) and false-call rate not higher by > max(2 MCSE, 0.02).
3. L3b power >= 50% (else simulation-only wording).
Outcomes: **Success** = H0+H1 pass, N-gate survived, M10 present; wording "in simulation". **Partial** = H0 or H1 fails, or M10 absent (wording "author-designed truths"). **Failure** = N-gate kills candidates or L3b < 50% with H0 failing -> "no new method; uniqueness rule not met". Real-data parts never upgrade an outcome.

## 13. Lock steps
- L-r3/L-r4: commit r3 and r4; SHA-256 (LF) and tags `plan-trackB-r3-2026-12-15`, `plan-trackB-r4-2026-12-15` recorded in `paper/trackB_lock_note.md` (not inside the plan). Not done yet at time of writing.
- Order: N-gate (N0b first) -> L0 counts (labels/dates only; then death-column counts only) -> L2 -> L3/L3b/P1 -> lock note with all numbers -> L4 simulation -> L5 freeze with code/CSV hashes -> L6 single real run, OS column loaded only after E3/E4 written.
- Pre-written abstract + figure set for: (i) MC-PFS/3E killed at N-gate (benchmark paper); (ii) simulation-only; (iii) survives. Written at L3, blanks only for numbers.

## 14. Exposure disclosure
As r3 (KM median OS 635 d; reverse-KM 502 d; gap 197.5 d; audit B1, B1_by_timing, B2, Ps transitions). Single unblinded author.

## 15. Weakest points (next to every result)
1. No verified new method; both candidates likely covered (msm/icensmis/Lange).
2. Simulation truths author-designed unless M10 obtained.
3. Real data n = 83, 36 deaths, no arm, no reference standard; all real-data outputs descriptive.
4. Hypothesis generated on the same cohort.
5. Label-only rule approximations.
6. Blank-death meaning unknown.
7. Single centre; no second cohort confirmed.
8. No end-user or statistician input yet; no validated MID.

## 16. Titles
- Killed: "Label-only dating of glioblastoma progression: a simulation benchmark of rule approximations, interval-censored and misclassification models, with an exploratory application to one public cohort".
- Simulation-only: "...: a candidate estimator evaluated in simulation".
- Survives: "Misclassification-corrected PFS from label-only assessments: simulation study and exploratory single-cohort application".

## 17. Diff from r3
msm N0b gate; icensmis doc read and used as comparator; stopping rule; 3E candidate named pre-output; Turnbull, icenReg, Stan HMM, B-L/MRH comparators; spline-Sp for comparators; pilot-frozen best competitor; M10 required for Success; M5b, M11, M12, M13 families; cohort-calibrated truths out of success rules; E1b rule metric; 14 d margin removed, 7 d grid tolerance with intersection-union; S1/S4 co-reported, +197.5 d demoted; E3/E2 descriptive; external numbers removed from motivation; real-data log-HR dropped; minimal core with budget; lock note file; threshold tighten-only rule; E3 window set from label-blind counts.

## 18. Expected scores if fully executed (honest)
Bias control, statistics, benchmark, likelihood of a presentable result, data feasibility: can reach 8 by executing r4 as written (all within author control except M10). Clinical relevance and novelty: **cannot reach 8 by plan revision**; see 19.

## 19. What r4 could not fix
- **Novelty < 8**: requires a candidate surviving N0b-N4 numerically and in full text. Expected outcome is that none survives; then the uniqueness rule is reported as not met.
- **Clinical relevance < 8** until L1b answers (user must contact people) and L2 finds >= 2 full-text sources.
- No real-data reference standard (images under NIH controlled access).
- No second cohort confirmed; no treatment arm anywhere.
- M10 blind truth needs another person.
- L0 counts, L3b power, P1, E3 pair count not computed (no code written in this step; computing them is the next action).
- icensmis checked at manual level only; full text of Gu 2015 not read; Lange 2015, B-L, MRH, PMC12869679 not read.
- Lock hashes not yet recorded.
