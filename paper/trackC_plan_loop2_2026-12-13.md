# Track C plan, loop 2 (2026-12-13): how much does the CDKN2A copy-number label choice move the TCGA-GBM hazard ratio, and where does the TCGA estimate sit against the pooled literature?

**Status:** draft for scored review. Not locked. No outcome analysis run. No TCGA outcome column opened for this plan. Replaces `trackC_plan_loop1_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (IDs and covariates only)
- **[C]** `paper/integration_citation_check_2026-12-13.md`
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (UNVERIFIED items stay unverified)
- **[S2]** searches for this loop, logged in section 10 (snippet level unless marked "read")

## 0. What changed from loop 1
- **Reframed.** The CDKN2A-outcome association in IDH-wt GBM is well studied, including an IPD meta-analysis (Noack 2024, HR 1.5, 95% CI 1.1-2.1 [S2-1]). A new TCGA HR alone is a replication. The **co-primary product is now the label-choice effect**: how much the HR moves when the same patients are labelled by ASCAT3, ABSOLUTE or GISTIC. This is the part most likely to add something, and it feeds the integration plan directly.
- OS is now co-primary with PFI. The pooled update leans on OS.
- The cohort switch rule is removed. Strict n = 143 is primary whatever the counts; expanded n = 187 is a sensitivity.
- Pool rules: no pooled study may include TCGA patients; like endpoints only; fixed-effect and Hartung-Knapp side by side; descriptive only.
- One primary variance (cluster-robust by site); MGMT delta range justified; KPS missingness rule; delayed-entry sensitivity; complete-label subsets; quantitative bias analysis for exposure.
- A worked trial-planning example and a value-of-information figure are added, with an honest statement that the gain is small.
- Prior-art table widened from a logged search.

## 1. Questions

> In TCGA-GBM patients with IDH-wildtype tumours treated with RT and TMZ (n = 143 [F2]):
> **C1 (co-primary, label choice).** For OS and PFI, what is the ratio of the CDKN2A hazard ratio under ABSOLUTE homozygous deletion, and under GISTIC −2, to the hazard ratio under ASCAT3 whole-gene zero copy, on the same patients?
> **C2 (co-primary, estimate).** What is the adjusted HR of ASCAT3 zero copy for OS and for PFI from a 3-month landmark, and where does it sit against the pooled published HR that excludes TCGA patients?

Both are **estimation**. C2 also carries the four-way label in section 6 as a description, not a test of a new claim.

## 2. Users and decision

- **Meta-analysts updating Noack 2024 or Lu 2020.** They pool HRs made with different copy-number callers. C1 tells them whether the caller choice alone can move an HR by an amount comparable to the between-study spread. This is the one community expected to cite the number.
- **Trial statisticians deciding whether to stratify randomisation on CDKN2A in newly diagnosed IDH-wt GBM.** The worked example below shows the size of the stakes. The cited CDKN2A-selected trials (NCT02981940 abemaciclib; NCT05094336 AMG 193 [C Round 4 item 4]) are **recurrent-setting, eligibility** uses. They show the marker is used in trials; they are **not** users of a newly diagnosed prognostic HR. No newly diagnosed trial stratifying on CDKN2A was found in this loop's search (not exhaustive).
- **The integration plan** uses C1 as a measured between-caller label error and C2 as one reference value.

**Worked planning example (arithmetic, not data).** Prevalence p = 0.57 (Noack 2024 IDH-wt figure 57.07% [S2-1]). In a 1:1 trial with 100 per arm, the SD of the chance between-arm difference in deleted share is √(2 × 0.57 × 0.43 / 100) = 0.070. To first order, an imbalance Δ shifts the log treatment HR by about Δ × log HR_CDKN2A. At one SD of imbalance:

| Assumed HR_CDKN2A | Shift in log treatment HR | Shift in treatment HR (multiplicative) |
|---|---|---|
| 1.4 | 0.070 × 0.336 = 0.024 | about 2.4% |
| 1.7 | 0.070 × 0.531 = 0.037 | about 3.8% |
| 2.0 | 0.070 × 0.693 = 0.049 | about 5.0% |

So stratification protects against a bias of a few percent per SD of imbalance. A TCGA HR near 1.0-1.4 makes stratification low-priority; near 2.0 it is a reasonable choice. This is a small decision, stated as such. It is an approximation (first-order, ignores non-collapsibility).

**What does NOT follow:** no change to grading, no treatment selection, no patient-level prognosis.

## 3. Published record (prior-art table)

Rows marked [R] or "snippet" are **unverified**; they are not mixed with verified rows in any pooled number until read.

| Study | Status | Population | Label | Endpoint | HR (95% CI) | Contains TCGA? |
|---|---|---|---|---|---|---|
| Noack 2024, Acta Neuropathol Commun, doi 10.1186/s40478-024-01889-7 | abstract read [S2-1] | IPD from 4 studies, 714 participants; IDH-wt subset | mixed | OS | 1.5 (1.1-2.1) | unknown; likely overlaps Hsu [C] |
| Kim 2026 | [C] read | Asan + 840 external (TCGA 234) [R] | NGS | OS | 1.38 (1.05-1.80) | **yes** (external) |
| Kim 2026 | [C] read | Asan only | NGS | PFS | 1.40 (1.05-1.85) | no |
| Ma 2020 (Neuro-Oncol Adv, vdaa126 per reviewer) | [C] read | single institution, 367 (150 tested) | F1CDx | OS; PFS from RT | OS 1.57 (1.003-2.46); PFS 1.57 (1.04-2.36); RT+TMZ subset PFS 2.02 (1.20-3.41) | no |
| Hsu 2022, Discover Oncol, doi 10.1007/s12672-022-00590-2 | abstract read [S2-1] | 167 IDH-wt GBM, one institution | NGS | OS | 2.192 (CI from [C]: 1.343-3.578); exposure is "CDKN2A, CDKN2B, and MTAP deletion" | no |
| Funakoshi 2021, Cancer Med, doi 10.1002/cam4.3860 | abstract read [S2-1] | 100 IDH-wt GBM | homozygous deletion | OS | no overall HR in abstract; significant only in MGMT-unmethylated (p = 0.0129) | no |
| Lu 2020 meta-analysis (PMID 32385699) | snippet [S2-1] | LGG and GBM | mixed | PFS, OS | multivariable shorter PFS and OS; HR not extracted | unknown |
| Nakasu 2025, Neuro-Oncol Adv vdaf171 | title only [S2-1] | | | | not extracted | unknown |
| Lee 2024, Biomedicines 12:2256 | abstract read [S2-1] | 107 IDH-wt GBM among 136 grade 4 | NGS panel | OS | HR not in abstract | no |
| Liu EM 2022 | [R] | 72 | HD | OS | p = 0.032, no HR | unknown |
| Kim 2013 TCGA-based (PMC3688008, named by reviewer) | **not retrieved** | | | | | yes |

**Corrected range sentence.** Published adjusted OS HRs in this table run from 1.38 to 2.19. Full-cohort PFS HRs run from 1.40 to 1.57; the RT+TMZ subset PFS HR is 2.02.

## 4. Estimands

- **Population (fixed, primary whatever the counts):** TCGA-GBM, IDH-wt by IDH1/2 mutation calls, diagnosed ≥ 2005, RT = TRUE and TMZ = TRUE, ASCAT3 available: n = 143 [F2]. Event-free and under follow-up at 3 months from diagnosis.
- **Treatment fields:** the exact TCGA clinical files and field names, and counts of unknown/NA, are written into the lock file from the code that produced the 143. Strict (both flags TRUE) vs lenient (RT TRUE and TMZ not FALSE) counts are reported. **Immortal-time note (red team):** RT and TMZ flags record treatment that started after diagnosis, so patients who died or progressed before treatment are selected out. The landmark handles part of this. The pre-lock script reports, from clinical fields only, how many IDH-wt ASCAT3 patients are excluded by the treatment requirement; whether those excluded had early events is **not** looked at.
- **Exposure labels (same patients):** (a) ASCAT3 gene-level total copy number = 0 vs ≥ 1 (reference label); (b) ABSOLUTE homozygous deletion; (c) GISTIC −2. Each alternative label has a **complete-label subset** (patients with both that label and ASCAT3). C1 HR ratios are computed on that subset only, with the ASCAT3 HR refitted on the same subset.
- **Outcomes (co-primary):** OS and TCGA-CDR PFI (Liu 2018 recommends OS and PFI for GBM [R]; the reliability rating text for GBM PFI is quoted at lock from Liu 2018 Table 3, **not yet re-read**). Time origin reset to the 3-month landmark. The same exclusion applies to both: patients with the relevant event or censoring before 3 months are excluded for that endpoint.
- **Model:** Cox, covariates age (linear), MGMT (methylated vs not), KPS (≥ 80 vs < 80). Purity is not in the primary model (it drives exposure measurement, not outcome).
- **C1 summary:** ratio HR_alt / HR_ASCAT3 with a patient-level bootstrap CI (B = 2000, seed 20261213), per endpoint, per alternative label.

## 5. Pre-lock data checks (no outcome values)

Script writes `output/trackC_prelock_counts_2026-12-13.json`:
1. ASCAT3 zero-copy count and prevalence in the 143 and 187.
2. Coverage of ABSOLUTE, GISTIC, purity, KPS, MGMT in the 143.
3. 2 × 3 label cross-table and kappa (no outcomes); this gives sensitivity and specificity of ASCAT3 against ABSOLUTE for the bias analysis (5.5).
4. ASCAT QC filter: TCGA-GBM SNP6 cases with GDC ASCAT3 (511 [F2]) vs all SNP6 cases; for cases missing ASCAT3, the count with ABSOLUTE 9p21 homozygous deletion (quantifies what the large-homdel filter may drop).
5. Treatment-field counts (section 4).
6. **Data-exposure check:** search this repo and its git history for earlier TCGA-GBM survival analysis by CDKN2A, and record paths and commits. Also record: TCGA CDKN2A survival curves are viewable in public portals (cBioPortal); whether anyone on this project viewed them is asked of the user and recorded.
7. **Landmark exclusions:** a script writes only the total number excluded at 3 months, per endpoint, with a timestamp. The stop rule below is fixed before it runs.

**Rules fixed now (before item 7 runs):**
- **Exposure found (item 6):** the analysis is titled "confirmatory-unblinded" and the abstract says so.
- **Expected events after landmark:** [F2] already applies the landmark in its planning figure: strict cohort at-risk 125.8, events 107.0, minHR 1.719 (`power.strict_ASCAT3.A_3mo_landmark`), from published PFS shapes (88% event-free at landmark, 85% of those progress; [F2] `power_assumptions`). These are planning estimates.
- If fewer than 80 PFI events are observed, C2-PFI is reported as point estimate and CI only. **C1 and C2-OS remain co-primary in every case**; there is no fallback to "descriptive only" for the whole study.
- Any exposure-by-event cell < 5 → Firth-penalised Cox.

## 6. Analyses

**Variance (one primary).** Cluster-robust variance by tissue source site (TSS), no stratification. Number of clusters reported. Sensitivity: Cox stratified by TSS (sites ≥ 10 patients, rest pooled).

**Proportional hazards.** Schoenfeld global test, α = 0.05; if it fails, time-split HRs at 6 and 12 months after the landmark. RMST difference at τ = 18 months (12 if < 10 per group at risk) is always reported.

**Missing data.**
- KPS: if > 40% missing in the 143, KPS is dropped from the primary model and kept as a sensitivity covariate.
- MGMT: MICE, m = 20, imputation model with exposure, covariates, event indicator and Nelson-Aalen cumulative hazard. Rubin's rules.
- Delta adjustment for MGMT-missing: log-HR shifts of −0.7, 0, +0.7 on the MGMT effect. Basis: a range about as wide as the MGMT log HR itself (the reviewer's 0.5-0.8 figure); the source MGMT HR (Hegi 2005) is **not re-read**, so the range is labelled assumed.

**Time-origin sensitivity.** Time origin at diagnosis with delayed entry at 3 months (left-truncated Cox), to show what the landmark exclusion changes.

**Quantitative bias analysis for exposure.** Using sensitivity and specificity of ASCAT3 vs ABSOLUTE from the item-3 table (treating ABSOLUTE as reference only for this purpose), a record-level probabilistic bias analysis with Beta priors from those counts. Reported as a sensitivity result.

**Supportive (all reported, no test):** 6-month landmark; expanded cohort n = 187; purity-adjusted; purity ≥ 0.4.

**Pooled update (descriptive only).**
- Rule: **no pooled study may include TCGA patients.** Kim 2026 OS includes 234 TCGA patients [R], so Kim OS is pooled only if an Asan-only OS HR can be extracted; otherwise Kim OS is excluded from any pool that contains TCGA. Noack is excluded (overlap with Hsu likely [C]). An overlap matrix is written to the literature JSON.
- OS pool: Ma OS, Hsu OS, (Kim Asan-only OS if available), TCGA OS. PFS pool: Kim PFS (Asan), Ma PFS **RT+TMZ subset 2.02** (matches the population; frozen now), TCGA PFI, with a note that PFI and PFS have different origins. Ma full-cohort 1.57 is a sensitivity swap.
- Report fixed-effect and Hartung-Knapp random-effects side by side, with and without TCGA. No τ² interpretation. With k = 2-4 the random-effects interval is expected to be very wide; that is stated.

**Value of information (planning, computed now from published CIs).** SE(log HR) from each CI as (ln upper − ln lower)/3.92: Ma OS 0.229, Hsu OS 0.250, Kim OS 0.138; placeholder TCGA SE 0.19 (section 7).
- Fixed-effect pool of Ma + Hsu: SE 0.169; adding TCGA: SE 0.126 (about 25% narrower).
- If Kim OS (with TCGA patients) were used instead: Ma + Hsu + Kim SE 0.107; adding TCGA SE 0.093 (about 13% narrower) — but this pool double-counts and is not used.
- So the pooled update narrows the interval modestly. **The pooled update is not called the main product.** C1 is.

## 7. Precision (planning)
- SE(log HR) ≈ 1/√(E × p(1 − p)). At E = 107: p = 0.40 → 0.197; p = 0.57 → 0.195; p = 0.65 → 0.203. Minimum detectable HR at 80% power ≈ exp(2.80 × SE) ≈ 1.73-1.77, matching [F2] 1.719 at p = 0.5.
- Most published HRs (1.38-2.19) sit at or below this. C2 alone is underpowered as a test; it is treated as estimation.
- C1 precision depends on label discordance: if labels agree for almost all patients, the HR ratio is close to 1 with a narrow CI, which is itself a reportable result ("caller choice does not matter in TCGA").

## 8. Description of C2 (2 × 2, fixed now)

**L** = lower 95% bound > 1.0; **U** = upper bound < 1.38.

| L | U | Label |
|---|---|---|
| yes | no | Harmful, consistent with published size |
| yes | yes | Harmful but smaller than published |
| no | yes | Excludes published size (sub-label "protective" if upper < 1.0) |
| no | no | Inconclusive |

## 9. Pre-written abstract shells (one per case)
- **C1, labels agree (all ratio CIs within 0.8-1.25):** "On the same TCGA patients, the CDKN2A hazard ratio changed by at most [x]% across three copy-number callers; caller choice does not explain the published spread."
- **C1, labels disagree (any ratio CI excludes 1):** "On the same patients, switching from ASCAT3 to [caller] changed the CDKN2A hazard ratio by a factor of [r] (95% CI); caller choice alone can move the estimate by an amount comparable to the published spread."
- **C1, uninformative (ratio CI wider than 0.67-1.5):** "Label-choice effects could not be estimated precisely in 143 patients."
- **C2, each 2 × 2 cell:** "[Label]. TCGA adjusted HR [h] (95% CI) for OS and [h'] for PFI; pooled published HR excluding TCGA [g]."
- **Exposure found:** every shell is prefixed with "Confirmatory-unblinded:".

## 10. Search log (this loop)
- [S2-1] Firecrawl web, 2026-12-13, "CDKN2A homozygous deletion IDH-wildtype glioblastoma overall survival meta-analysis hazard ratio": 8 web results + 5 paper abstracts (Noack 2024, Hsu 2022, Lee 2024, Funakoshi/Cancer Med 2021, a Colombian WHO-CNS5 cohort off topic). Nakasu 2025 and Lu 2020 appeared as titles/snippets only.
- [R] loop-1 PubMed strings (24 + 1 hits; 4 read).
- **Not done (could not fix this loop):** screening of the remaining ~20 PubMed hits; Europe PMC, bioRxiv/medRxiv and Scholar runs with counts; PRISMA table; reading Lu 2020, Nakasu 2025, Kim 2013 and the Kim 2026 supplement. These are lock steps. Until then the statement is: "Within the searches logged, no TCGA-GBM HR with CI for this exact estimand was found; screening is incomplete."
- **Novelty search for C1 (label-choice effect):** not yet run. Before lock, search "copy number caller" OR "ASCAT" OR "GISTIC" AND "hazard ratio" AND (concordance OR sensitivity) AND CDKN2A. If C1 is already published for GBM, the contribution narrows to a pre-registered re-estimate.

**Contribution (conditional).** A pre-registered TCGA re-estimate with a same-patient measurement of how much caller choice moves the CDKN2A HR. Not new biology. Not a new method. C1's novelty is **unverified**.

## 11. Weakest points
1. About 107 planning events; C2 underpowered as a test.
2. Landmark from diagnosis; RT dates absent; treatment flags are post-baseline.
3. PFI is not adjudicated imaging PFS.
4. ASCAT QC may drop large deletions; quantified only for cases with ABSOLUTE.
5. No extent of resection [R].
6. Prior viewing of public TCGA CDKN2A curves not ruled out.
7. Pooled update has k = 2-4 and modest information gain.

## 12. Lock
1. Pre-lock JSON (section 5), with item 7 last and timestamped.
2. Finish the screen; freeze the pooled-study list and overlap matrix.
3. Freeze script; SHA-256 of script and inputs; tag `trackC-prereg-loop2`; push.
4. External timestamped registration (OSF) if the user approves; otherwise "self-registered by git tag only".
5. Run once. Deviations log.
