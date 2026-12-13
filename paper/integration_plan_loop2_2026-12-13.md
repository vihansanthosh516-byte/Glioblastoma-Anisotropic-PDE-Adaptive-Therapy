# Integration plan, loop 2 (2026-12-13): which differential label and event errors would be needed to reconcile published CDKN2A hazard ratios in IDH-wildtype glioblastoma, and when could that question be decided?

**Status:** draft for scored review. Not locked. No real input loaded into any bias model. Replaces `integration_plan_loop1_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[H]** Track A handoff: `C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json` and `...\paper\trackA_HANDOFF_2026-12-13.md`. Track A's question and numbers are owned by Codex; only locked counts are used.
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`
- **[S2]** searches this loop (logged in the Track B and C loop-2 plans, sections 10)
- Track plans: `paper/trackB_plan_loop2_2026-12-13.md`, `paper/trackC_plan_loop2_2026-12-13.md`

## 0. What changed from loop 1
- **Direction stated first (red-team item 1).** Non-differential errors pull a Cox HR toward 1. Correcting published HRs for them makes them **larger**, so they cannot bring high published HRs down to a weaker TCGA value. The loop-1 R2 question ("is the needed error plausible?") was nearly fixed in advance. R2 is recast as a **tipping analysis of differential error**, with no plausibility verdict.
- **No TCGA "truth".** The inverse analysis runs toward a fixed set of reference values {1.0, the leave-one-out pooled estimate, the bias-corrected TCGA estimate}, all reported.
- **Other explanations added** that point the right way: small-study effects, winner's curse and adjustment-set differences.
- **Aggregate rows use summary-level correction of the reported adjusted HR** (no Guyot pseudo-IPD), so the estimand stays the adjusted HR.
- **One variance method** (bootstrap with nested imputation). **Primary correction** is record-level probabilistic bias analysis; MC-SIMEX is secondary.
- **Track B input frozen now as B2.** TCGA PFI false-event prior derived from published counts, not from "30-40%".
- **Track A's role stated honestly:** it does not touch the published spread. It contributes the TCGA transport table and forward scenarios for RNA/IHC-labelled designs.
- **New Tier-1-plus deliverable:** a decidability analysis that needs no B or C inputs.
- Sobol restricted to data-grounded priors; τ² dropped; R5 made three-valued with a pre-computed power check.

## 1. Questions

> **Q1 (forward, simulation).** How far do exposure-label error and false early progression calls move a CDKN2A Cox HR, alone and together, and in which direction?
> **Q2 (inverse, tipping).** For each published HR, what **differential** error (by CDKN2A status) would be needed to move it to each reference value? Reported as tipping values, not as plausible or implausible.
> **Q3 (decidability).** For each published row, how many events and what label accuracy would a study need before Q2 could separate "error" from "true heterogeneity"?

Published spread used throughout (from Track C loop-2 table): OS 1.38-2.19; full-cohort PFS 1.40-1.57; RT+TMZ subset PFS 2.02.

## 2. Users, units and what they would do

- **Meta-analysts pooling CDKN2A HRs across assays and endpoints** (Noack 2024, Lu 2020 [S2-1]). Output in their units: the shift in log HR expected from caller or proxy choice (Track C C1 plus Q1), and the tipping differential error per row (Q2).
- **Trial statisticians using CDKN2A/MTAP for eligibility or stratification.** Verified: NCT05275478 accepted MTAP deletion by NGS **or** MTAP loss by IHC; NCT05094336 accepts homozygous CDKN2A/MTAP loss in tissue or blood or lost MTAP expression [C Round 4 items 2 and 4]. These are **predictive, eligibility** uses. For them the relevant output is **not** prognostic-HR bias but misclassification in enrolment units: misclassified patients per 100 enrolled, by assay, at stated prevalence. This is reported in Q1 as a separate table.
- **Quotable scenario (simulation, labelled as such).** An IHC-p16 label with sensitivity 80.8% and specificity 68.3% [C Round 4 item 2] at prevalence 0.57 (Noack IDH-wt figure [S2-1]) misclassifies about 0.57 × 0.192 + 0.43 × 0.317 = 0.246, i.e. about 25 of every 100 enrolled patients (arithmetic). The attenuated HR it would produce from a true HR of 1.6 is a Q1 output, to be filled from the simulation, not guessed here.
- **Precedent for accuracy thresholds:** whether CAP/ASCO, cIMPACT-NOW or FDA companion-diagnostic concordance statements set thresholds in the same form as a tolerance curve was **not checked** this loop (could-not-fix 4). No claim is made that a protocol would cite the curve.
- **Not claimed:** grading or treatment change.

## 3. Direction of each bias (analytic, written before any simulation)

| Error | Sign of bias in log HR (non-differential) | Can correction bring a high published HR **down** toward a weaker TCGA HR? |
|---|---|---|
| Exposure misclassification, non-differential | toward 0 (attenuation) | No. Correction makes it larger. |
| False early events (PsP), non-differential by X | toward 0 (dilution) | No. |
| False early events more common in deleted tumours | away from 0 (inflation) | Yes. |
| False early events more common in non-deleted tumours | toward 0 | No. |
| Exposure error differential by outcome | either sign | Possibly. |
| PsP linked to MGMT methylation, MGMT linked to CDKN2A | sign depends on the sign of the CDKN2A-MGMT association | Possibly; measured from TCGA covariates. |

These are textbook results (Lash, Fox and MacLehose 2021, **not re-read**), not new findings. Consequence: Q2 can only be answered by differential error, and Track B, C and A give **no data** on differential error by CDKN2A. Q2 is therefore a tipping analysis. ADEMP (section 6.3) checks that the simulator reproduces every sign in this table.

## 4. Other explanations of the spread (reported beside Q2)
- **Small-study effects and winner's curse.** With 3-5 rows, funnel plots and PET-PEESE are not interpretable; they are **not** run. Instead: for each row, the expected inflation of a significant estimate given its SE (winner's-curse calculation under a true HR equal to the leave-one-out pooled value). Descriptive.
- **Adjustment-set differences.** Listed per row from the literature JSON; not corrected.
- **Label-caller differences.** From Track C C1 (measured on TCGA).
- **Population and era differences.** From the population table (section 9).

## 5. Inputs (frozen at lock)

### 5.1 Track A [H] (role: transport and forward scenarios only)
- Locked counts: TP 29, FN 1, TN 24, FP 8 (sensitivity 29/30; specificity 24/32, exact 95% CI 56.6-88.5% [H]).
- Mixed calls (13/75: 8 prioritised, 5 deferred) [H], three scenarios:
  1. excluded (as reported);
  2. worst case: prioritised → FP, deferred → FN (sensitivity 29/35, specificity 24/40). **This departs from the [H] instruction to carry mixed calls as unresolved; it is a bound, labelled as a deviation.**
  3. unresolved: a partial-identification range over all assignments of the 13 mixed calls (follows [H]).
- **For TCGA, A's error rates come only from the TCGA RNA-vs-ASCAT3 2 × 2 (5.5), not from [H].** [H]'s reference is AscatNGS on WGS; [H] says an ASCAT3 comparison would change cohort and reference.
- **No published HR in scope used an RNA label** [R]. So A does not enter Q2.

### 5.2 Track B (frozen now: B2)
- Input: **B2** (share of first suspicious visits labelled PsP), whatever B1 or B2 turn out to be. Reason: same denominator type as Radbruch and Linhares. Fixed before any B value is seen.
- Applied **only** to imaging-PFS rows whose progression criteria are extracted and match "first suspicious visit after RT" closely enough to state. Kim and Ma criteria are "not extracted" [C]; if they remain unextractable at lock, B is **not** transferred to that row, and the row gets the literature-only scenario below.
- **Transport model (replaces loop-1 halving).** Random-effects prior on logit p_FP. Between-centre SD from published flagged-patient shares: Brandes 32/50, Kong 23/73 [R], Radbruch 9/79 [C]. Logits 0.58, −0.78, −2.05; SD about 1.31 (arithmetic). This SD is large; it is stated as such. Denominators differ across these studies, so this is an approximate heterogeneity figure.
- **Literature-only sensitivity:** p_FP from Radbruch 9/79 alone, in place of Burdenko.
- **TMZ unknown in Burdenko:** a scenario with p_FP scaled by the Brandes MGMT split (21/23 vs 11/27 [C]) is reported as the "TMZ-effect" scenario.

### 5.3 TCGA PFI false-event share (derived, assumed)
- RANO 2.0's "30-40%" is a share of **patients** with early PsP, not a share of PFI events [C item 13].
- Derivation: false-event share = P(PsP | flagged) × P(event recorded within 12 weeks of RT | event). Radbruch gives P(PsP | flagged) = 9/79 = 0.114 [C]. The second factor is ≤ 1 and is not opened (it is outcome timing). So the share is ≤ 0.114 under this derivation.
- Prior: Uniform(0, 0.114) primary, labelled **assumed**; sensitivity up to 0.30.

### 5.4 DNA-label accuracy
- No 2 × 2 for NGS vs FISH/MLPA was extracted (could-not-fix 5). Methylation-array vs DNA-seq log2 R = 0.82, n = 29 [C Round 4 item 3].
- Therefore Q2 is reported **conditional on a grid** of DNA sensitivity and specificity {0.90, 0.95, 0.99}, not on a Uniform prior. The DNA accuracy at which each tipping value is reached is the headline.
- Track C C1 (ASCAT3 vs ABSOLUTE vs GISTIC on the same patients) gives one measured between-caller disagreement; it is reported beside the grid.

### 5.5 Prevalence
Per source, CDKN2A deletion prevalence is an explicit input: TCGA from Track C pre-lock JSON; published rows from the literature JSON; default 0.57 (Noack IDH-wt [S2-1]). All tolerance curves are shown at prevalence 0.40, 0.57 and 0.65.

### 5.6 Literature table (frozen at lock, script-written to `output/integration_literature_extraction_2026-12-13.json`)

| Study | Endpoint | Reported adjusted HR (95% CI) | Analysed n | Label | Criteria | Use |
|---|---|---|---|---|---|---|
| Kim 2026 | OS | 1.38 (1.05-1.80) [C] | Asan n not extracted; includes TCGA 234 [R] | NGS | n/a | tipping only; never compared with TCGA unless Asan-only extracted |
| Kim 2026 | PFS | 1.40 (1.05-1.85) [C] | Asan, n not extracted | NGS | not extracted | tipping only until criteria and n extracted |
| Ma 2020 | OS / PFS | 1.57 / 1.57; RT+TMZ PFS 2.02 [C] | 367 reported, 150 tested | F1CDx | not extracted | **tipping only** until handling of untested patients is extracted (red-team 6) |
| Hsu 2022 | OS | 2.192 (1.343-3.578) [C] | 167 IDH-wt (abstract read [S2-1]) | NGS (abstract) | n/a | included; exposure is combined CDKN2A/CDKN2B/MTAP deletion (stated) |
| Noack 2024 | OS | 1.5 (1.1-2.1) (abstract [S2-1]) | IPD 4 studies | mixed | n/a | excluded from correction (overlap with Hsu likely [C]); used for prevalence |

Each row gets its source location (table or figure) at lock. Rows without n, prevalence and events stay tipping-only. **Stated plainly:** at present only Hsu qualifies beyond tipping-only, so Q2 is mostly a tipping table.

## 6. Method

### 6.1 Simulation model
True X; observed X* by sensitivity/specificity; true progression time T; observed T*: with probability p_FP (by MGMT, ± differential by X) a false event occurs at a time from a **parametric** onset model (Weibull fitted to Radbruch per-timepoint counts 6/45, 2/17, 1/9, 0/8 [C], no exposure involved); death as a competing event; censoring as in each source.

### 6.2 Correction
- **Aggregate rows:** summary-level correction of the reported adjusted log HR, using an attenuation factor computed by simulation at that row's n, prevalence and event count, over the error grid. This keeps the adjusted-HR estimand (no pseudo-IPD).
- **Individual-level (TCGA):**
  - Primary: record-level probabilistic bias analysis (Beta priors on Se/Sp from the TCGA 2 × 2s; false-event reassignment from the parametric onset model, not from the cohort's own event distribution).
  - Secondary: MC-SIMEX (Küchenhoff et al. 2006, **not re-read**), quadratic extrapolant primary, log-linear sensitivity; SIMEX for outcome error (Oh 2017, PMC5810403 [S1-c]).
  - Disagreement rule: if primary and secondary differ by > 0.10 in log HR, both are shown and the wider interval is the headline.
- **Variance (one method):** nonparametric bootstrap over patients (B = 500) with the imputation nested inside each bootstrap sample (boot-MI). No Rubin step on top.

### 6.3 Validation (ADEMP, Morris et al. 2019), before any real input
- **Data-generating mechanisms:** n ∈ {150, 370}, events ∈ {80, 110, 250}, prevalence ∈ {0.40, 0.57, 0.65}, Se/Sp ∈ {(0.97, 0.75), (0.81, 0.68), (0.95, 0.95)}, p_FP ∈ {0, 0.11, 0.30}, differential ∈ {none, +50%, −50%}, with and without death as a competing event, true HR ∈ {1.0, 1.5, 2.0}.
- **Repetitions:** n_sim = ceil(0.25 / 0.01²) = 2500 per mechanism for coverage MCSE ≤ 0.01 (worst-case variance of a proportion).
- **Gates:** every sign in section 3 reproduced; coverage 95% ± 2%; bias within ±2 MCSE when correctly specified; bias under misspecified onset model reported.
- **If the primary fails a gate:** report forward results (Q1), Q3 and tipping tables only, and state the failure.

### 6.4 Q2 tipping rule
For each row, each reference value r ∈ {1.0, leave-one-out pooled estimate, corrected TCGA estimate}, and each DNA-accuracy grid point: the smallest differential p_FP ratio (deleted vs non-deleted) that moves the corrected log HR to r. Distance is measured along that one parameter, with all others fixed at their prior medians; the path is the single equation p_FP,deleted = k × p_FP,non-deleted, k ≥ 1. Reported as k. **No "explained / not explained" label.** For PFS rows the TCGA reference is PFI, a cross-endpoint value; those cells are marked "cross-endpoint, descriptive".

### 6.5 R5: TCGA same-patient check (three-valued, power pre-computed)
- Before outcomes: A's RNA label vs ASCAT3 2 × 2 in the 108 with STAR RNA [F2]. **Minimum cell rule:** ≥ 15 ASCAT3-deleted and ≥ 15 non-deleted; otherwise R5 = "not estimable".
- Before lock: simulate the 95% prediction-band width for (observed RNA-label log HR − predicted) at 80.8 planning events ([F2] `strict_ASCAT3_RNA.A_3mo_landmark`), with a joint patient bootstrap carrying both the shared-patient correlation and the uncertainty of the TCGA-measured error rates.
- If the expected band is wider than 1.0 on log HR, **R5 is demoted now to a concordance-only result** (the 2 × 2) and kept out of the abstract.
- Otherwise: "agree" only if the band excludes the no-bias value and contains the observed value; "disagree" if it excludes the observed value; else "uninformative".

### 6.6 R4 variance decomposition
Sobol indices over **data-grounded priors only** (A's TCGA 2 × 2, B2 counts, Radbruch counts, C1 counts). Assumed inputs (DNA accuracy grid, PFI share, differential k) are fixed scenario grids, not Sobol inputs. τ² is dropped.

### 6.7 Q3 decidability (Tier-1-plus, needs no B or C)
For each published row: the event count and the DNA label accuracy at which a study would have 80% probability that the corrected-HR interval excludes the row's tipping value from 6.4. Output: a table of minimum events × accuracy. This turns a likely "cannot tell" into a design result.

## 7. Pre-declared outputs and take-home sentences

| Output | Tier | Needs |
|---|---|---|
| Q1 forward bias, enrolment-misclassification table | 1 | simulation only |
| Q3 decidability table | 1+ | simulation + literature JSON |
| C1-informed caller shift; R3 corrected TCGA HR | 2 | Track C |
| R5 | 2 | Track A + C |
| Q2 tipping table | 3 | literature JSON (+ B2 for PFS rows) |

Pre-written sentences:
- **Q2 tipping k ≤ 2 for every row:** "Modest differential false-progression (ratio ≤ 2) would reconcile each published HR with the reference values; whether such differential error exists is unmeasured."
- **Q2 k > 2 or unreachable for every row:** "Measurement error of the kinds modelled is unlikely to explain the spread; small-study effects or population differences are the remaining candidates."
- **Mixed:** "Error could reconcile [rows] but not [rows]."
- **Q3 always:** "Deciding this would need about [E] events with label accuracy ≥ [a]."

## 8. Exposure table (who has seen what)

| Data | Outcome columns seen? | By whom / when | Evidence |
|---|---|---|---|
| CPTAC (Track A) | A's own reference labels only | Codex, before [H] | [H] |
| Burdenko | crude progression/reversal counts, all 180 rows | author, before Track B v2 | Track B loop-2 section 13 (author-reported) |
| TCGA-GBM | not by this integration; [F2] never loaded outcome columns | — | [F2] `rules` |
| TCGA public portals | unknown whether viewed | to be asked of the user | Track C section 5 item 6 |
| Published papers | all HRs read | this project, 2026-12 | [C], [S2] |

If TCGA outcome exposure is found, R3 and R5 are labelled exploratory.

## 9. Population table

| Source | IDH | Treatment | Timing anchor | Mismatch |
|---|---|---|---|---|
| A: CPTAC [H] | GBM | not used | specimen | label study only |
| B: Burdenko [R] | IDH-negative (101 of 114 tested) | RT; TMZ not recorded | RT end | TMZ unknown; one centre |
| C: TCGA [F2] | IDH-wt by mutation calls | RT + TMZ | 3-month landmark from diagnosis | PFI not imaging-based |
| Kim, Ma, Hsu [C] | IDH-wt | RT (Ma); others not extracted | diagnosis or RT | assays, adjustment |

## 10. Novelty: claim and search log
- **Claim (application only):** a sign-aware, tipping-style bias analysis of CDKN2A prognostic HRs in IDH-wt GBM, separated by endpoint, with a decidability table and a same-patient caller comparison from TCGA. Joint exposure-plus-outcome bias analysis is an existing method family (Lash/Fox/MacLehose 2021; Fox 2005; Greenland 2005; **not re-read**). The direction results in section 3 are textbook.
- **Searches this loop:** [S2-4] Firecrawl web, 2026-12-13, "pseudoprogression misclassification bias progression-free survival hazard ratio simulation glioblastoma biomarker": 8 web results, 5 paper abstracts; titles were PsP predictor, blood biomarker and ML-distinction studies; **none** modelled PsP bias on a biomarker HR. One shallow search; it does not establish novelty.
- **Not run (could-not-fix 1):** PubMed/Europe PMC for MC-SIMEX survival, Meier 2003, Balasubramanian-Lagakos, Dodd 2008, Stone 2011, GBM PFS-OS surrogacy reanalyses, iRANO PFS reanalyses, Young 2023, full text of doi 10.1111/stan.70028, same-patient validations of misclassification models. Lock step; the claim narrows to whatever survives.

## 11. Weakest points
1. Published set: 3 OS and 2 PFS rows, most tipping-only until extracted.
2. Q2 depends on differential error that no track measures.
3. TCGA PFI false-event share is derived from one study and assumed.
4. A does not touch the published spread; R5 is likely underpowered.
5. B is one centre with undocumented labels; transfer only where criteria match.
6. DNA-label accuracy is a grid, not a measurement.

## 12. Order
1. Run and log remaining searches; update section 10.
2. Build simulator; pass ADEMP gates; compute R5 band width and Q3.
3. Script-write and freeze the literature JSON with overlap matrix.
4. Lock: tag `integration-prereg-loop2`; SHA-256 manifest of every input; B2 choice already frozen here.
5. Tier 1 and 1+; then A 2 × 2 (no outcomes) and Track C (Tier 2); then Q2 (Tier 3).
