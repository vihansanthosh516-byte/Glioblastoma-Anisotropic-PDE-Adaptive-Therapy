# Integration plan, loop 3 (2026-12-13): how large a study, and how accurate a CDKN2A label, would be needed to tell measurement error from real heterogeneity in published CDKN2A hazard ratios for IDH-wildtype glioblastoma?

**Status:** draft for scored review. Not locked. No real input loaded into any bias model. Replaces `integration_plan_loop2_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[H]** Track A handoff: `C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json` and `...\paper\trackA_HANDOFF_2026-12-13.md` (Codex owns Track A; only its locked counts are used)
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`
- **[D]** `output/trackB_dates_only_prelock_2026-12-13.json` (dates/covariates only)
- **[S2]**, **[S3]** search logs: loop-2 plans section 10; this plan section 10 and the loop-3 B and C plans section 10
- Track plans: `paper/trackB_plan_loop3_2026-12-13.md`, `paper/trackC_plan_loop3_2026-12-13.md`

## 0. What changed from loop 2
1. **Headline moved from Q2 (tipping) to Q3 (decidability).** Q2 had no measured input on differential error and OS rows could not be tipped by pseudoprogression (PsP). Q3 needs no track inputs and gives a design answer.
2. **Q2 split by endpoint.** PFS rows: tipping by differential false-progression ratio k. OS rows: tipping by differential exposure misclassification. Both reported as 2-D surfaces, not one value with other inputs at medians.
3. **TCGA PFI false-event share re-derived with the full ratio;** primary prior widened to Uniform(0, 0.30).
4. **Onset model:** piecewise-constant with 3 bins and Dirichlet uncertainty (Weibull dropped).
5. **Between-centre SD** recomputed from same-denominator studies only: 0.65 (was 1.31). Brandes kept as a separate scenario.
6. **ADEMP cut** to a one-at-a-time design (41 mechanisms, 1000 repetitions, analytic variance), with a compute estimate.
7. **One primary correction** (probabilistic bias analysis); MC-SIMEX is sensitivity only. Wider-interval rule removed.
8. **Covariate structure made explicit** in the summary-level correction; "adjusted-HR estimand preserved" claim dropped.
9. **No TCGA overlap** in any reference value (Track C rule carried over). Kim OS excluded.
10. **Published-row inclusion rule frozen**, null and inconsistent rows listed, both Hsu rows shown, citation tags fixed.
11. **R5 demoted now** to a concordance-only result; equivalence margin defined if ever reinstated.
12. **Track A role renamed** "separate label-accuracy study"; input-flow table added; exposure-definition harmonisation table added.
13. **Direction table reworded** to "expected in an unadjusted binary-exposure model"; sign flips under adjustment become findings.
14. **Prior-art search logged [S3-4]** and a benchmark against existing bias-analysis methods added.
15. **Lock moved earlier:** the analysis grid and sentences are tagged **before** the simulator is built.

## 1. Questions

> **Q3 (headline, decidability).** For a CDKN2A prognostic study in IDH-wt GBM, how many events and what label accuracy are needed so that a bias-corrected HR interval would separate a true HR of 1.0 from 1.5, and 1.5 from 2.0, under stated error models?
> **Q1 (forward, simulation).** How far, and in which direction, do exposure-label error and false early progression calls move a Cox HR, in an unadjusted model and in a model adjusted for a correlated MGMT?
> **Q2 (inverse, tipping; secondary).** For each published row: PFS rows — what differential false-progression ratio k; OS rows — what differential exposure sensitivity/specificity, would move the row to each TCGA-free reference value?

## 2. Users and what they would do

- **Meta-analysts pooling mixed-assay CDKN2A HRs** (Noack 2024 IPD of 4 studies [S2-1]). Output in their units: expected log-HR shift from caller or proxy choice (C1 + Q1), and the events × accuracy needed before between-study differences can be called real (Q3).
- **Trial teams using CDKN2A/MTAP for eligibility (co-primary output now).** Verified: NCT05275478 accepts MTAP deletion by NGS **or** MTAP loss by IHC; NCT05094336 accepts homozygous CDKN2A/MTAP loss in tissue or blood or lost MTAP expression [C Round 4 items 2 and 4]. Output: **misclassified patients per 100 screened, per assay**, at prevalence 0.40 / 0.57 / 0.65.
  - Sourced assay accuracy available now: **p16 IHC** vs deletion, sensitivity 80.8%, specificity 68.3% [C Round 4 item 2]. Arithmetic at prevalence 0.57: 0.57 × 0.192 + 0.43 × 0.317 = 0.246, about 25 per 100.
  - **MTAP IHC** accuracy in IDH-wt GBM: **not sourced** (could-not-fix 3). The trials accept MTAP IHC, not p16 IHC, so the p16 row is labelled "p16 IHC (not the trial assay)". The MTAP IHC row is left empty until a source is found.
  - NGS and methylation-array CNV rows: only a log2 R = 0.82 (n = 29) agreement is available [C Round 4 item 3]; shown as a grid.
- **Prevalence (sourced):** 0.57 from Noack 2024 IDH-wt (abstract [S2-1]); range 0.40-0.65 as a sensitivity. A second independent IDH-wt prevalence source was not extracted this loop.
- **Concrete decision Q3 informs:** before pooling HRs across assays, whether the pooled studies have enough events to make the comparison meaningful. Q3 states, for example, "a study needs about [E] events with label accuracy ≥ [a]"; a meta-analyst compares this with each row's events. A published call for CDKN2A assay harmonisation was **not found** this loop (could-not-fix 4); the ICCR dataset page lists CDKN2A/B homozygous deletion as a non-core reporting element ([S3-3] snippet), which shows the marker is reported but not that harmonisation is requested.
- **Not claimed:** grading or treatment change.

## 3. Direction of bias (analytic; scope stated)

The signs below are **expected in an unadjusted Cox model with a binary exposure** (Lash, Fox and MacLehose 2021, **not re-read**). They are not guaranteed for an adjusted HR: the Cox HR is non-collapsible, and exposure misclassification with a covariate correlated with the exposure (MGMT) can push the adjusted HR either way.

| Error | Expected sign (unadjusted) | Can correction lower a high published HR? |
|---|---|---|
| Exposure misclassification, non-differential | toward 0 | No |
| False early events, non-differential by X | toward 0 | No |
| False early events more common in deleted tumours | away from 0 | Yes |
| False early events more common in non-deleted tumours | toward 0 | No |
| Exposure error differential by outcome or centre | either | Possibly |
| PsP linked to MGMT, MGMT associated with CDKN2A | either; this is differential by CDKN2A whenever the association is non-zero | Possibly |

ADEMP reproduces each sign in the unadjusted model (a gate) and reports the adjusted-model signs with a correlated MGMT **as findings**, not gate failures.

## 4. Input-flow table (what each track measures and where it enters)

| Track | Measured quantity | Population / assay | Enters | Does not enter |
|---|---|---|---|---|
| A [H] | RNA-label vs AscatNGS-WGS 2 × 2: TP 29, FN 1, TN 24, FP 8 | CPTAC GBM, RNA vs WGS | forward scenarios (Q1) for RNA-labelled designs; enrolment table "RNA" row | Q2, Q3 headline, TCGA correction |
| B (loop-3 plan) | B2: PsP share at first suspicious visit; B2 by MGMT (descriptive) | Burdenko, IDH-negative, one centre | p_FP scenario for PFS rows **only if** row criteria match; MGMT-differential scenario | OS rows; TCGA PFI (uses literature prior) |
| C (loop-3 plan) | C1 between-caller label shift; flipper counts | TCGA, SNP6 callers | caller-shift input to Q1; one measured exposure-disagreement point in Q2-OS surface | any "truth" claim |
| Literature | per-row HR, n, events, prevalence | per row | Q2 targets; Q3 row comparison | — |

**Track A's role, stated plainly:** A is a separate label-accuracy study. It does not touch the published spread (no published HR used an RNA label [R]) and is not part of an A→B→C causal chain. The three tracks feed **parallel** inputs to one bias model; there is no chain.

## 5. Inputs (frozen at lock)

### 5.1 Track A [H]
Locked counts only: sensitivity 29/30, specificity 24/32 (exact 95% CI 56.6-88.5% [H]). Mixed calls (13/75: 8 prioritised, 5 deferred) [H] carried as **unresolved**: the main result is the partial-identification range over all assignments (follows [H]). The worst-case assignment is shown only as one end of that range, because the reference status of the mixed calls is not known.

### 5.2 Track B
- Input: **B2** (frozen in loop 2, unchanged).
- **Circularity note (red team 8):** "pseudo progression" labels are usually assigned in hindsight from later scans, so B2 and B1 partly measure the same retrospective adjudication. B1 is **not** used anywhere in this plan.
- **Measured anchor for differential PsP (new, descriptive):** B2 cross-tabulated by MGMT status in Burdenko (MGMT known for 64 of 100 [D]). Burdenko has no CDKN2A; MGMT-differential PsP combined with the TCGA CDKN2A-MGMT association (from TCGA covariates, no outcomes) gives the only measured route to differential PsP by CDKN2A. Labelled indirect.
- **Transport (same denominator only: PsP among suspected progression):** Radbruch 9/79 [C], Kong 23/73 [R], Linhares 10/42 (Macdonald) [R]. Logits −2.05, −0.78, −1.16; mean −1.33; SD **0.65** (arithmetic). Uncertainty in the SD is propagated with a half-normal prior, scale 0.65. Burdenko B2 is added as a fourth row at lock.
- **Brandes scenario (separate):** Brandes 32/50 is early-progression among all treated patients [C] — a different denominator — so it is a scenario, not a transport row.
- **TMZ-unknown scenario:** p_FP scaled by the Brandes MGMT split (21/23 vs 11/27 [C]).
- **PsP incidence meta-analyses** named by the red team (Abbasi 2018, Brandsma 2008, Thust 2018) are **not verified** this loop; Abbasi 2017 36% (33-40) [R] is the only one in the evidence files.

### 5.3 TCGA PFI false-event share (re-derived)
Full ratio: false-event share = P(flag) × P(PsP | flag) × P(flag recorded as PFI event) / P(PFI event).
- P(PsP | flag) = 9/79 = 0.114 (Radbruch [C]).
- mRANO second anchor: about 50% show early changes, about half PsP (Ellingson 2017, snippet [S2-2]); P(flag) × P(PsP | flag) ≈ 0.25 under that anchor.
- P(flag recorded as event) and P(PFI event) are not known; the share can exceed 0.114 when flagging is common.
- **Primary prior: Uniform(0, 0.30), labelled assumed.** 0.114 is a named scenario only.

### 5.4 Onset of false events
Piecewise-constant onset with 3 bins: ≤ 12 weeks, 12-26 weeks, > 26 weeks after RT. Dirichlet prior with pseudo-counts from Radbruch per-month PsP counts among flagged (6, 2, 1+0 = 1 [C]) plus 1 per bin. These are conditional shares among flagged patients, not onset times; the parameters are **weakly identified** and this is stated.

### 5.5 DNA-label accuracy
Grid {0.90, 0.95, 0.99} for sensitivity and specificity; C1 between-caller agreement shown beside it. A published NGS-vs-FISH/MLPA 2 × 2 for CDKN2A was **not found** (could-not-fix 5).

### 5.6 Exposure-definition harmonisation

| Source | Definition | Homozygous only? | Mapping to CDKN2A-only HD |
|---|---|---|---|
| A [H] | CDKN2A, AscatNGS all-zero, WGS | yes | direct |
| C (TCGA) | ASCAT3 zero / ABSOLUTE HD / GISTIC −2, SNP6 | yes | direct |
| Hsu 2022 | CDKN2A + CDKN2B + MTAP deletion (2.192) | unclear | **definition-mismatch scenario**: extra misclassification 5-15% (assumed) |
| Ma 2020 | F1CDx CDKN2A | per F1CDx | direct (assumed) |
| Kim 2026 | NGS | not extracted | mismatch scenario |

When an error rate is moved across definitions, the mismatch scenario adds non-differential misclassification of 5%, 10% and 15% (assumed grid, not sourced).

### 5.7 Published rows (inclusion rule frozen now)
**Rule:** IDH-wt GBM; CDKN2A homozygous deletion (or stated composite); adjusted HR for OS or PFS; any direction; reported with CI. Rows meeting the population rule but lacking an HR are **listed** as null/inconsistent evidence. Applied at lock to all loop-1 PubMed hits (including the ~20 unscreened) and [S3] hits.

| Study | Endpoint | HR (95% CI) | n / events | Contains TCGA | Source tag | Use |
|---|---|---|---|---|---|---|
| Ma 2020 | OS | 1.57 (1.003-2.46) | 367 reported, 150 tested; events not extracted | no | [C] | Q2-OS; TCGA-free reference |
| Ma 2020 | PFS | 1.57 (1.04-2.36); RT+TMZ subset 2.02 (1.20-3.41) | as above | no | [C] | Q2-PFS |
| Hsu 2022 | OS | 2.192 (1.343-3.578), composite exposure | 167 | no | Table 3 via [C] | Q2-OS with mismatch scenario |
| Hsu 2022 | OS | 1.500 (1.018-2.212), CDKN2A, model not identified | 167 | no | [C] line 58 | shown; used only if the model is identified at lock |
| Kim 2026 | OS | 1.38 (1.05-1.80) | includes 234 TCGA [R] | **yes** | [C] | **excluded** from references; tipping shown only as context |
| Kim 2026 | PFS | 1.40 (1.05-1.85) | Asan; n not extracted | no | [C] | Q2-PFS if criteria extracted |
| Noack 2024 | OS | 1.5 (1.1-2.1) | IPD, 4 studies | unknown | abstract [S2-1] | context; prevalence |
| Funakoshi 2021 | OS | no overall HR; significant only in MGMT-unmethylated | 100 | no | abstract [S2-1] | null/inconsistent list |
| Kim 2026 external cohorts (TCGA/MSKCC/GLASS/CPTAC) | OS | "inconsistent … modest trend" | — | partly | [R] | null/inconsistent list |
| Liu 2022 | OS | p = 0.032, no HR | 72 | unknown | [R] | null/inconsistent list |

**The spread is reported with the null and inconsistent rows beside it**, so the positive HRs are not presented alone.
**References for Q2 (no TCGA overlap):** 1.0; Ma OS 1.57 (OS rows); Ma RT+TMZ PFS 2.02 or full 1.57 (PFS rows); the corrected TCGA estimate (cross-endpoint for PFS rows). A pooled leave-one-out reference is computed **only if ≥ 3 non-overlapping rows** remain per endpoint; at present there are 2 OS rows (Ma, Hsu) and 2 PFS rows (Ma, Kim-Asan), so **no pooled reference is used**. Tipping is shown toward each reference's CI bounds as well as its point.

## 6. Method

### 6.1 Simulation model
True X; observed X* by sensitivity/specificity (optionally differential by outcome or centre); covariates age, MGMT, KPS with the CDKN2A-MGMT and CDKN2A-age correlation taken from TCGA covariates (no outcomes); true progression time; false events with probability p_FP (by MGMT, optionally differential by X) at times from the 3-bin onset model; death as a competing event; censoring as in each source.

### 6.2 Correction of published rows (summary level)
The attenuation factor is simulated **conditional on the covariate structure in 6.1**, at each row's n, prevalence and events, and reported over a range of CDKN2A-MGMT correlation (TCGA value, half, zero). The corrected quantity is described as **an approximately covariate-conditional HR under the stated covariate model**; the claim that the reported adjusted-HR estimand is exactly preserved is dropped.

### 6.3 Correction of TCGA (individual level)
- **Primary:** record-level probabilistic bias analysis (PBA): Beta priors from the C1 agreement table (widened for shared segmentation, Track C section 6) and the RNA orthogonal check; false-event reassignment from the onset model.
- **Sensitivity only:** MC-SIMEX (quadratic extrapolant); outcome SIMEX (Oh 2017/2018, PMC5810403 [S3-4]).
- **Variance (final real-data runs only):** bootstrap over patients, B = 1000, with m = 5 imputations per bootstrap sample; percentile intervals; bootstrap MCSE of the interval limits reported.

### 6.4 Validation (ADEMP, Morris et al. 2019; one-at-a-time design)
- **Base case:** n = 150, events 110, prevalence 0.57, Se/Sp (0.95, 0.95), p_FP 0.11, no differential, death competing, true HR 1.5, CDKN2A-MGMT correlation at TCGA value.
- **One-at-a-time variations:** n {370}; events {80, 250}; prevalence {0.40, 0.65}; Se/Sp {(0.97, 0.75), (0.81, 0.68)}; p_FP {0, 0.30}; differential {+50%, −50%} for false events and for exposure error (4); death {off}; true HR {1.0, 2.0}; correlation {0, half}; onset misspecified {1}; plus the unadjusted model at base case and the 4 differential settings (5). Total: 1 + 1 + 2 + 2 + 2 + 2 + 4 + 1 + 2 + 2 + 1 + 5 = **25 core** + **16 pairwise** interaction checks (Se/Sp × p_FP × differential corners) = **41 mechanisms**.
- **Repetitions:** 1000 per mechanism (coverage MCSE ≤ √(0.95 × 0.05 / 1000) = 0.007).
- **Inside ADEMP:** analytic (sandwich) variance for the PBA draws; no nested bootstrap. Bootstrap-MI coverage is checked on a 10% subset of repetitions at the base case only.
- **Compute estimate (to be timed at lock, not measured):** 41 × 1000 = 41,000 repetitions; at an assumed ~0.5 CPU-seconds each (PBA with 200 draws of a Cox fit on ≤ 370 rows), about 6 CPU-hours, plus the bootstrap-MI subset. If the timed estimate exceeds 48 CPU-hours, repetitions drop to 500 and MCSE (0.010) is reported.
- **Gates:** unadjusted signs reproduced; coverage 95% ± 2%; bias within ±2 MCSE when correctly specified. Adjusted-model sign flips are reported as findings.
- **If a gate fails:** report Q3 and Q1 from the simulation, and state the failure; no Q2.

### 6.5 Q2 tipping (secondary)
- **PFS rows:** surface over differential false-progression ratio k ∈ [0.5, 4] × exposure Se/Sp grid point, at each p_FP prior quantile (10th, 50th, 90th). Contours where the corrected HR reaches each reference (point and CI bounds).
- **OS rows:** PsP cannot change OS. Surface over differential exposure misclassification: Se in deaths vs Se in survivors (each 0.80-1.00), at each Sp grid point. Equation: observed X* | X, death status ~ Bernoulli(Se_d) or Bernoulli(1 − Sp_d), d ∈ {death, no death}.
- **Reported as contours, with no verdict.** Every Q2 sentence says: "under the error models and grids stated".

### 6.6 Q3 decidability (headline; fully specified)
- **Analysis model:** Cox with age, MGMT, KPS; exposure measured with error per the grid; PBA correction as in 6.3 (analytic variance).
- **True HR pairs:** (1.0 vs 1.5), (1.5 vs 2.0).
- **Error prior:** Se/Sp grid {0.80, 0.90, 0.95, 0.99}; p_FP ~ Uniform(0, 0.30) for PFS, 0 for OS; non-differential (main) and ±50% differential (sensitivity).
- **Events:** {50, 100, 150, 250, 400, 600}; prevalence 0.57 (0.40, 0.65 sensitivity).
- **Criterion:** "decidable" = probability ≥ 80% that the 95% corrected-HR interval under the lower true HR excludes the higher true HR (and vice versa), estimated from 1000 simulations per cell.
- **Output:** minimum events × accuracy table per endpoint, then each published row placed on it by its events (where extracted).

### 6.7 Winner's curse (descriptive)
For each row: expected conditional bias of a significant estimate, via the truncated-normal conditional mean of log HR given |z| > 1.96, under truth = the TCGA-free reference for that endpoint. **Circularity flag:** for Ma itself the reference is Ma; that cell is left blank.

### 6.8 R5 (TCGA RNA-label check): demoted now
At 80.8 planning events ([F2] `strict_ASCAT3_RNA.A_3mo_landmark`) and with about 108 RNA patients [F2], the difference of two correlated log HRs is expected to be imprecise. R5 is **demoted now** to the RNA-vs-ASCAT3 2 × 2 (concordance only). If it is ever reinstated, "agree" requires the band to lie within ±0.2 on log HR (equivalence); otherwise "uninformative".

### 6.9 Benchmark against existing bias-analysis methods (new)
On the same simulated base case and on TCGA (Tier 2), with the same Q3 score (probability of separating the HR pair):
1. simple deterministic QBA (fixed Se/Sp);
2. probabilistic bias analysis (Lash/Fox/MacLehose);
3. E-value for the observed HR (VanderWeele and Ding 2017, **not re-read**);
4. single-parameter tipping (loop-2 method);
5. this plan's 2-D endpoint-specific tipping plus decidability.
Reported honestly: if 1-4 give the same design answer, the contribution is called "application and presentation", not a method.

## 7. Outputs and pre-written sentences

| Output | Tier | Needs |
|---|---|---|
| Q3 decidability table | 1 (headline) | simulation |
| Q1 forward bias (unadjusted and adjusted); enrolment-misclassification table | 1 | simulation, sourced accuracies |
| Benchmark table (6.9) | 1-2 | simulation (+ TCGA) |
| C1-informed caller shift; corrected TCGA HR | 2 | Track C |
| Q2 contours | 3 | literature extraction |

**Minimum deliverable (stands even if extraction and Track C fail):** Q1 sign/attenuation table, enrolment-misclassification table for the NCT05275478/NCT05094336 assay mix (p16 row labelled not-the-trial-assay), and Q3 against fixed HR pairs (1.0/1.5, 1.5/2.0). None depends on row-specific tipping.

Sentences (fixed now):
- **Q3:** "Under the error models stated, separating an HR of [a] from [b] with 80% probability needs about [E] events at label accuracy ≥ [s]. Published rows report [e1…ek] events."
- **Q2-PFS:** "Under the stated grids, a differential false-progression ratio of [k] would move [row] to [reference]; no data measure this ratio."
- **Q2-OS:** "Under the stated grids, a difference in label sensitivity between deaths and survivors of [Δ] would move [row] to [reference]; no data measure this."
- **Benchmark:** "Existing method [m] gave [the same / a different] design answer."
- **Selection:** every Q2 sentence is followed by "Null and inconsistent reports ([list]) are not in the tipping table because they give no HR."

## 8. Exposure table

| Data | Outcome columns seen? | Evidence | Rule |
|---|---|---|---|
| CPTAC (A) | A's own reference labels | [H] | — |
| Burdenko | crude progression/reversal counts, all 180 rows (author) | B loop-3 section 13 | B not confirmatory |
| TCGA-GBM | not by this integration ([F2] loaded no outcome columns) | [F2] `rules` | — |
| TCGA public portals | unknown | to ask the user | **if not confirmed "none" before lock, corrected-TCGA outputs are labelled exploratory by default** |
| Published papers | all HRs read | [C], [S2], [S3] | the analysis is not blind to published values; stated |

## 9. Population table
As loop 2 section 9, plus: Burdenko first post-RT visit median 20.5 days after RT end, visit gap median 77.5 days [D]; TCGA 3-month landmark from diagnosis; these anchors differ and are not adjusted.

## 10. Novelty: claim and search log
- **[S3-4] Firecrawl web, 2026-12-13,** "misclassification of progression events bias hazard ratio progression-free survival Dodd 2008 measurement error simulation": 8 results. On topic: Oh et al. 2017/2018 (SIMEX extension for event-time error in Cox, PMC5810403); STRATOS measurement-error guidance (Keogh et al. 2020); Edwards et al. 2026 risk functions with outcome measurement error; Yale CMIPS measurement-error software page. **None** applied event and exposure misclassification jointly to a biomarker HR in GBM, at snippet level. Dodd 2008 itself did not appear.
- [S2-4] (loop 2): 8 results; none modelled PsP bias on a biomarker HR.
- **Not run (could-not-fix 1):** PubMed/Europe PMC with counts for MC-SIMEX survival, Meier 2003, Balasubramanian-Lagakos, Dodd 2008, Stone 2011, iRANO PFS reanalyses, Young 2023 (seen as a title in [S3-1]), CDKN2A IDH-wt meta-analyses; full text of doi 10.1111/stan.70028; re-reads of Lash/Fox/MacLehose 2021, Fox 2005, Greenland 2005.

**Prior-art comparison (from what is read or snippet-seen):**

| Method | Exposure error | Outcome / PsP error | Sign-aware by endpoint | Decidability (events × accuracy) | Same-patient caller check |
|---|---|---|---|---|---|
| QBA / PBA (Lash et al.) | yes | yes (general) | user-specified | no | no |
| SIMEX / MC-SIMEX; Oh 2017 | yes | event-time error | no | no | no |
| E-value | no (confounding) | no | no | no | no |
| STRATOS guidance | review | review | — | — | — |
| This plan | yes | PsP-specific | yes | **yes** | yes (via C1) |

**Claim (narrow):** "An application of existing bias-analysis methods to CDKN2A prognostic HRs in IDH-wt GBM, split by endpoint, with a decidability table and a benchmark against standard QBA, PBA, E-value and tipping." The decidability table is the only candidate for a methodological addition; whether it is new is **unverified** until the searches above are done. Under the uniqueness rule, the project does **not** yet have a clearly unique new method; this is stated, and the benchmark (6.9) is how that will be decided.

## 11. Weakest points
1. Published set is small: 2 OS and 2 PFS TCGA-free rows; events mostly not extracted.
2. No track measures differential error by CDKN2A; the only anchor (B2 by MGMT × TCGA CDKN2A-MGMT association) is indirect.
3. TCGA PFI false-event share is a wide assumed prior.
4. DNA-label accuracy and definition mismatch are grids, not measurements.
5. MTAP IHC accuracy (the trial assay) not sourced.
6. Track A does not reach the published spread.
7. Novelty unverified; may reduce to "application".

## 12. Order
1. **Lock now (before building the simulator):** tag `integration-prereg-loop3` with this plan, the inclusion rule, the grids, the ADEMP design, Q3 criterion and all sentences; SHA-256 manifest; OSF-style deviation log thereafter.
2. Run and log the remaining searches; narrow section 10.
3. Build simulator; time it; pass ADEMP gates.
4. Tier 1 (Q3, Q1, enrolment table, benchmark on simulation).
5. Extract literature rows; Tier 2 (Track C inputs); Tier 3 (Q2 contours).

## 13. Could not fix this loop
1. Systematic PubMed/Europe PMC searches and full-text reads (section 10).
2. Full-text extraction of n, events, prevalence and criteria for Kim, Ma, Hsu (and an Asan-only Kim OS HR).
3. MTAP IHC accuracy in IDH-wt GBM.
4. A published call for CDKN2A/MTAP assay harmonisation, or a guideline/protocol that would use a decidability table.
5. A published NGS-vs-FISH/MLPA 2 × 2 for CDKN2A.
6. Blinded TCGA event count (Track C pre-lock item 6 not run).
7. User answer on TCGA portal viewing (default rule applied instead).
8. Verification of the PsP meta-analyses named by the red team (Abbasi 2018, Brandsma 2008, Thust 2018).
