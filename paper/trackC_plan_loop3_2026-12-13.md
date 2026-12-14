# Track C plan, loop 3 (2026-12-13): does the copy-number caller change the CDKN2A hazard ratio on the same TCGA-GBM patients?

**Status:** draft for scored review. Not locked. No TCGA outcome column opened for this plan. Replaces `trackC_plan_loop2_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (IDs, covariates, planning power only)
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (unverified items stay unverified)
- **[S2]** loop-2 searches (loop-2 plan section 10); **[S3]** this loop's searches (section 10)
- Arithmetic in this plan is shown inline so it can be checked.

## 0. What changed from loop 2
1. **One measurement-error framing.** C1 is now purely *between-caller instability* on the same patients. ABSOLUTE is **not** treated as a gold standard (the red team showed ASCAT3, ABSOLUTE and GISTIC share the same SNP6 segmentation, so their errors are correlated). The quantitative bias analysis is renamed "between-caller agreement analysis" and an orthogonal check (RNA expression) is added.
2. **C1 decision rules are now exhaustive, mutually exclusive, in a fixed order, with Holm correction and a margin justified from the published spread.**
3. **C1 has minimum sizes** (subset ≥ 100, discordant ≥ 10) and a **secondary result that is always informative**: how many patients flip label, and how many events they carry.
4. **C1 formally defined:** same subset, same covariates, log ratio, cluster (TSS) bootstrap with BCa.
5. **Small-cluster variance rule**, Firth + MICE combination, 3-covariate cap.
6. **C2 benchmark fixed now** to a TCGA-free, CDKN2A-only value (Ma 2020 OS 1.57). The old U = 1.38 came from a pool containing TCGA patients and is dropped.
7. **Hsu 2022 rule** (composite exposure) and a **population-matching rule** applied to all studies.
8. **PFI role fixed now** (co-primary always; no event-count trigger).
9. **MGMT delta adjustment moved to the imputed values.**
10. **PH-failure fallback fixed** (RMST difference).
11. **Prior-art search for C1 run and logged** [S3-3]. Novelty claim narrowed.
12. **Clinical population stated explicitly**; hypothetical trial user dropped.
13. **External registration made required**, or the title says it is not.

## 1. Questions

> In TCGA-GBM, IDH-wildtype by mutation calls, diagnosed ≥ 2005, RT and TMZ both recorded, ASCAT3 available (n = 143 [F2]), alive and event-free at a 3-month landmark from diagnosis:
> **C1 (primary).** On the same patients and the same model, by how much does the CDKN2A hazard ratio change when the deletion label comes from ABSOLUTE homozygous deletion, or GISTIC −2, instead of ASCAT3 whole-gene zero copy? For OS and PFI.
> **C2 (secondary).** What is the adjusted ASCAT3-label HR for OS and PFI, and where does it sit against a TCGA-free published value?

C2 is demoted to secondary: Noack 2024 (IPD meta-analysis, HR 1.5, 95% CI 1.1-2.1, abstract [S2-1]) and others already estimate it.

## 2. Users and the clinical population

- **Primary user: meta-analysts pooling CDKN2A HRs from different assays and callers** (Noack 2024; Lu 2020 [S2-1]). C1 tells them whether caller choice alone can move an HR by about the between-study spread.
- **Verified precedent for pooling across platforms:** Noack 2024 is an IPD meta-analysis of 714 participants from 4 studies with mixed assays (abstract [S2-1]). Whether it reports I² or τ for the IDH-wt HR was **not** read (could-not-fix 2). So the margin in section 6 is taken from the published HRs themselves (arithmetic, below), not from a reported τ.
- **Trial-stratification user: dropped.** No newly diagnosed IDH-wt trial stratifying on CDKN2A was found ([S2], loop 2), and the worked example showed only a 2-5% shift in a treatment HR per SD of imbalance. The audience is methodological; this is stated.
- **Clinical population the HR applies to:** IDH-wt GBM patients who received both RT and TMZ and were alive and event-free 3 months after diagnosis. For an all-comers population at diagnosis, the HR is expected to be **larger in magnitude**, if early deaths before treatment are more common in deleted tumours; this is a direction statement, not an estimate.

## 3. Published record and fixed pooling rules

| Study | Status | Exposure | Endpoint | HR (95% CI) | Contains TCGA? | Use |
|---|---|---|---|---|---|---|
| Ma 2020 | read [C] | CDKN2A (F1CDx) | OS | 1.57 (1.003-2.46) | no | **C2 benchmark (primary)** |
| Ma 2020 | read [C] | CDKN2A | PFS, RT+TMZ subset | 2.02 (1.20-3.41) | no | PFS comparison (population-matching rule) |
| Hsu 2022 | Table 3 via [C]; abstract [S2-1] | **CDKN2A + CDKN2B + MTAP deletion** | OS | 2.192 (1.343-3.578) | no | sensitivity only (composite exposure) |
| Hsu 2022 | via [C] line 58 | CDKN2A (model not identified) | OS | 1.500 (1.018-2.212) | no | not used until the model is identified |
| Kim 2026 | read [C] | NGS | OS | 1.38 (1.05-1.80) | **yes (234 TCGA [R])** | excluded from every comparison |
| Kim 2026 | read [C] | NGS | PFS (Asan) | 1.40 (1.05-1.85) | no | PFS comparison, if full-cohort only |
| Noack 2024 | abstract [S2-1] | mixed | OS | 1.5 (1.1-2.1) | unknown | context only |
| Funakoshi 2021 | abstract [S2-1] | HD | OS | no overall HR; p = 0.0129 in MGMT-unmethylated only | no | listed as null/inconsistent |
| Lee 2024, Li 2025 (PMC12143045), Lu 2020, Nakasu 2025, Liu 2022, Kim 2013 | abstract/snippet/not retrieved | | | not extracted | | listed, not used |

**Rules fixed now (before any TCGA fit):**
- **No TCGA overlap** in any reference value.
- **Exposure rule:** CDKN2A-only rows are primary; composite CDKN2A/B/MTAP rows are sensitivity only.
- **Population-matching rule (applies to every study):** use the RT+TMZ subset HR whenever a study reports one; otherwise the full-cohort HR. This was written as a rule, and it selects Ma PFS 2.02 because Ma is the only study with such a subset.
- **Like endpoints only.** OS with OS. TCGA PFI is compared with imaging PFS only as "cross-endpoint, descriptive".
- **No random-effects pooling** with k < 3. With current rows the OS reference is a single study (Ma); this is stated: "the literature comparison is a single-study comparison".
- Sensitivity reference: fixed-effect Ma + Hsu(composite) OS = exp[(0.451×19.07 + 0.785×16.0)/35.07] = **1.83**, SE 0.169 (SEs from CIs as (ln U − ln L)/3.92: Ma 0.229, Hsu 0.250; arithmetic).

## 4. Estimands

- **Model (identical for every label):** Cox, covariates age (linear), MGMT (methylated vs not), KPS (≥ 80 vs < 80). **Cap of 3 covariates.** Time origin = 3-month landmark.
- **C1, formal.** For alternative label a ∈ {ABSOLUTE, GISTIC} and endpoint e ∈ {OS, PFI}: on the complete-label subset S_a (patients with both label a and ASCAT3), fit the same model twice, once with each label. Estimand: Δ_{a,e} = log HR_a − log HR_ASCAT3 on S_a. Reported as ratio exp(Δ).
- **Inference for Δ:** cluster bootstrap resampling whole tissue-source sites (TSS), B = 2000, seed 20261213, BCa intervals. Both models are refitted inside each resample, so the within-patient correlation of the two HRs is carried. **Degenerate resample rule:** a resample where either fit fails or a label has < 5 events in a group is redrawn; the number redrawn is reported; if > 5% are redrawn, percentile intervals replace BCa and this is flagged.
- **C1 secondary (always reported, always informative):** per alternative label, the 2 × 2 against ASCAT3, the number and share of patients whose label flips, and the number of OS and PFI events among flippers. This is a measurement-error result whatever the HR ratio shows.
- **Orthogonal check (new, descriptive):** CDKN2A RNA expression (Track A's RNA label where available, 108 with STAR RNA [F2]) cross-tabulated against each DNA caller's label. RNA does not share the SNP6 segmentation, so it shows whether caller disagreements are random or track a biological signal. No outcome is used.
- **C2:** adjusted HR of ASCAT3 zero copy, OS and PFI.

## 5. Pre-lock data checks (no outcome values)

Script writes `output/trackC_prelock_counts_2026-12-13.json`:
1. ASCAT3 zero-copy prevalence in the 143 and 187.
2. ABSOLUTE, GISTIC, purity, KPS, MGMT coverage in the 143; complete-case n for the 3-covariate model.
3. 2 × 3 label cross-table; kappa; discordant counts per alternative label.
4. ASCAT QC drop: SNP6 cases without ASCAT3, and among those with ABSOLUTE, how many have 9p21 homozygous deletion.
5. Treatment-field counts (strict vs lenient).
6. **Total** OS deaths and PFI events in the 143 after the landmark, **without** the exposure split; and the total excluded before the landmark for any reason (event or censoring), per endpoint.
7. Number of TSS clusters and their sizes.

**Rules fixed now that use these counts:**
- **C1 per label is "not estimable — discordance table only"** if |S_a| < 100 or discordant patients < 10.
- **KPS > 40% missing** → KPS dropped from the primary model (sensitivity covariate).
- **Effective complete-case n** is reported beside every adjusted HR.
- **Pre-landmark exclusions:** if > 15% of the 143 are excluded before the landmark, the delayed-entry analysis (section 6) is promoted to co-primary for C2.
- **Planning events** (107, [F2] `power.strict_ASCAT3.A_3mo_landmark`, from published PFS shapes) are replaced by the item-6 totals in the lock file. The totals contain no exposure-outcome link.
- **C1 precision projection (lock step):** using the item-3 discordant counts and the item-6 totals, a simulation (2000 runs) at true HR 1.5 with the flippers' labels permuted gives the expected width of the Δ interval. The most likely C1 case (section 7) is written down **before** any outcome code runs.

## 6. Analyses

**Variance.** Primary: cluster-robust sandwich by TSS with the CR2 small-sample correction; sites with < 3 patients are merged into one "small sites" cluster. Number of clusters reported. **If < 20 clusters remain, model-based variance is primary** and the TSS cluster bootstrap is the sensitivity. Sensitivity: Cox stratified by TSS (sites ≥ 10 patients, rest pooled), with the number of strata reported.

**Sparse data.** Any exposure-by-event cell < 5 → Firth-penalised Cox. With MICE, the penalised model is fitted in each imputed dataset and the penalised log HRs and their variances are combined by Rubin's rules.

**Missing MGMT.** MICE, m = 20, imputation model with exposure, covariates, event indicator and Nelson-Aalen cumulative hazard. **Delta adjustment (corrected target):** the imputed MGMT log-odds of methylation is shifted by δ ∈ {−1, 0, +1} for the missing patients (a shift of 1 on the log-odds scale is assumed, not sourced). Hegi 2005 was not re-read, so no sourced value is claimed.

**Proportional hazards.** Schoenfeld global test, α = 0.05. **If PH fails, the C2 headline becomes the RMST difference at τ = 18 months** (τ = 12 if < 10 per group at risk), fixed now. The time-split HRs (6 and 12 months) are shown beside it. C1 under PH failure uses the RMST-difference ratio in the same way.

**Endpoints.** OS and PFI are both reported in every case (fixed now; the loop-2 "< 80 PFI events" trigger is removed). The C1 Holm family covers both.

**Time origin sensitivity.** Delayed entry at 3 months from diagnosis (left-truncated Cox).

**Between-caller agreement analysis (replaces the loop-2 QBA).** For each pair of callers, Beta priors on positive and negative agreement from the item-3 table, with a widening factor (priors' effective sample size halved) for correlated errors from shared segmentation. A record-level probabilistic analysis shows how much the C2 HR moves under label resampling. It is **not** called a correction toward truth.

**Supportive (reported, no test):** 6-month landmark; expanded cohort n = 187; purity-adjusted; purity ≥ 0.4.

## 7. C1 decision rule (fixed now; exhaustive; applied in this order)

Margin: 0.80-1.25 on the ratio (±0.223 on log scale). **Justification (arithmetic):** the SD of the two TCGA-free published OS log HRs (Ma 0.451, Hsu 0.785) is |0.785 − 0.451|/√2 = 0.236; including Kim (0.322) the SD of three is 0.239. A caller-induced shift smaller than about one between-study SD is judged not material for pooling.

Family: 2 labels × 2 endpoints = 4 ratios. Holm correction (family-wise α = 0.05).

1. **Not estimable** (per label): subset < 100 or discordant < 10 → discordance table and flipper counts only.
2. **Material difference:** any Holm-adjusted CI excludes 1 **and** its point estimate lies outside 0.80-1.25.
3. **Statistically detectable but small:** any Holm-adjusted CI excludes 1 with the point estimate inside 0.80-1.25.
4. **Equivalent:** for every ratio, the 90% CI (two one-sided tests) lies inside 0.80-1.25.
5. **Uninformative:** any CI extends below 0.67 or above 1.5, and none of 2-4 applies.
6. **Imprecise, no material difference shown:** everything else.

## 8. C2 description (fixed now)

**L** = lower 95% bound > 1.0. **U** = upper bound < 1.57 (Ma 2020 OS, TCGA-free, CDKN2A-only). Sensitivity: U at 1.83 (Ma + Hsu composite).

| L | U | Label |
|---|---|---|
| yes | no | Harmful, consistent with the TCGA-free published value |
| yes | yes | Harmful but smaller than the TCGA-free published value |
| no | yes | Excludes the published value (sub-label "protective" if upper < 1.0) |
| no | no | Inconclusive |

**Planning (no data):** at SE(log HR) ≈ 0.195 (E = 107, p = 0.57; 1/√(107 × 0.57 × 0.43) = 0.195), the 95% CI spans a factor of exp(2 × 1.96 × 0.195) = 2.15. Each bound sits a factor exp(1.96 × 0.195) = 1.47 from the point estimate. L holds only if the estimate exceeds 1.47; U holds only if it is below 1.57/1.47 = 1.07. Any estimate between about 1.07 and 1.47 is "Inconclusive". Published values cluster near 1.4-1.6, so "Inconclusive" is likely. This is stated before the run.

## 9. Abstract shells (fixed now)
- **Not estimable:** "Callers disagreed for [d] of [n] patients ([e] events); too few to estimate a caller effect on the hazard ratio."
- **Material difference:** "Among SNP6-based callers in TCGA, switching from ASCAT3 to [caller] changed the CDKN2A hazard ratio by a factor of [r] (Holm-adjusted 95% CI); NGS callers were not assessed."
- **Detectable but small:** "… changed the hazard ratio by [r], inside the ±0.22 log-HR margin set from the published spread."
- **Equivalent:** "Among SNP6-based callers in TCGA, caller choice changed the CDKN2A hazard ratio by at most [x]%; NGS callers were not assessed."
- **Uninformative / imprecise:** "The caller effect could not be estimated precisely; [d] patients changed label."
- **C2:** "[Label]. TCGA adjusted HR [h] (95% CI) for OS and [h'] for PFI, in RT+TMZ-treated patients event-free at 3 months; the TCGA-free published OS value is 1.57 (one study)."
- **Prefixes:** "Confirmatory-unblinded:" if exposure is found or unresolved (section 11); "Not externally pre-registered:" if section 13 step 4 is not done.

## 10. Prior art and search log

### 10.1 Search log
- [S2-1] (loop 2) CDKN2A IDH-wt OS meta-analysis HR: 8 web + 5 abstracts.
- **[S3-3] Firecrawl web, 2026-12-13,** "CDKN2A homozygous deletion copy number caller comparison ASCAT GISTIC ABSOLUTE concordance prognosis glioma": 8 results. On topic: Li 2025 (PMC12143045) assessment of homozygous vs heterozygous CDKN2A deletion; Appay 2019 (IDH-mutant); Lu 2020 (IDH-mutant meta-analysis); Lee 2024 (Biomedicines 12:2256, homozygous deletion vs grade); a DepMap forum thread on GISTIC −2/−1 discrete calls; ICCR dataset page; a J Cancer 2026 review. **None of the snippets compared callers on the same patients for a prognostic HR.** Snippet level only.
- **Not run (could-not-fix 1):** PubMed and Europe PMC with hit counts for `CDKN2A AND (ASCAT OR GISTIC OR ABSOLUTE OR "copy number caller") AND ("hazard ratio" OR survival)`; bioRxiv/medRxiv; full reads of Li 2025, Kocakavuk 2023, Lu 2020, Kim 2013, Noack 2024 (for I²/τ and TCGA overlap); screening of the ~20 remaining loop-1 PubMed hits.

### 10.2 Closest prior art and what C1 adds

| Work | What it does | What C1 adds |
|---|---|---|
| Li 2025 (PMC12143045) | compares homozygous vs heterozygous deletion calls and prognosis (snippet) | same patients, three callers, frozen rule, HR-ratio size; IDH-wt GBM only |
| Lee 2024 | homozygous deletion vs grade as predictor, NGS panel | caller comparison, not grade comparison |
| Kocakavuk 2023 (named by reviewer; **not retrieved**) | hemizygous deletion prognosis | unknown until read |
| Noack 2024; Lu 2020 | pool HRs across assays | measures one source of their between-study spread |

**Claim (narrow, conditional):** "A pre-registered, same-patient quantification of how much the CDKN2A hazard ratio in TCGA-GBM changes across three SNP6-based callers." Novelty is **unverified** until the PubMed/Europe PMC search is done. **Fallback framing written now:** if a same-patient caller comparison for GBM survival is found, C1 is described as "a pre-registered replication of [paper] with a frozen decision rule".
**Not a new method.** Under the project's uniqueness rule, Track C alone does not meet the "new method" bar. Its role is to supply a measured between-caller shift to the integration plan.

## 11. Exposure (bias control)
- **Repo/git-history check for earlier TCGA CDKN2A survival analyses: not run this loop** (the attempted command was blocked by the session's permission system; could-not-fix 3). It is lock step 1.
- **User question** on viewing cBioPortal CDKN2A survival curves: to be asked and written into the lock file.
- **Rule for unresolved exposure:** if either check is not completed as "none found" before lock, the analysis is labelled "confirmatory-unblinded" by default.
- H-2/H-3 TCGA-related tests in this project are already spent (CLAUDE.md); C does not reuse them.

## 12. Weakest points
1. About 107 planning events; C2 has wide intervals and "Inconclusive" is the most likely cell.
2. C1 may be "not estimable" if callers agree closely (likely, since they share segmentation).
3. Callers share SNP6 segmentation; C1 measures between-caller instability only, not accuracy.
4. Landmark from diagnosis; treatment flags are post-baseline; no extent of resection [R].
5. PFI is not adjudicated imaging PFS.
6. TCGA-free OS literature reference is one study.
7. Exposure checks not yet run.

## 13. Lock (order binding)
1. Exposure checks (section 11).
2. Pre-lock JSON (section 5), item 6 last and timestamped; C1 precision projection.
3. Finish searches; freeze literature table and overlap matrix.
4. **External timestamped registration (OSF or similar) is required before any outcome code runs.** If the user does not create it, every title says "not externally pre-registered".
5. Freeze script; SHA-256 of script and inputs; tag `trackC-prereg-loop3`; push.
6. Run once; deviations log.

## 14. Could not fix this loop
1. Full PubMed / Europe PMC / bioRxiv search with counts, and full reads of Li 2025, Kocakavuk 2023, Lu 2020, Kim 2013, Noack 2024, Liu 2018 Table 3, Hegi 2005, Kim 2026 supplement.
2. Noack 2024 I²/τ (needs full text).
3. Repo/git exposure check (command blocked by permissions this session).
4. Pre-lock coverage counts (ABSOLUTE, GISTIC, KPS, MGMT, discordance): need TCGA data files not opened this pass; [F2] does not contain them.
5. Hsu 2022 CDKN2A-only row's model: not identified; row unused.
