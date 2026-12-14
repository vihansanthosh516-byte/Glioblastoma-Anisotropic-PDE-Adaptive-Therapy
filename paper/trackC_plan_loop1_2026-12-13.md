# Track C plan, loop 1 (2026-12-13): CDKN2A zero-copy loss and outcome after RT+TMZ in TCGA-GBM, a precision re-test

**Status:** draft for scored review. Not locked. No outcome analysis has been run. Replaces `trackC_plan_v2_2026-12-13.md` (kept unchanged).

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (IDs and covariates only; outcome columns never loaded, per its `rules` field)
- **[C]** `paper/integration_citation_check_2026-12-13.md` (primary sources opened)
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl` (research notes; UNVERIFIED items stay unverified)
- **[S1]** searches in this fix round (logged in section 9)

## 0. What changed from v2
- The interpretation rule is now a 2 × 2 partition that is exclusive and exhaustive.
- The main product is a **precision statement plus a pooled update** with the published estimates, so an inconclusive TCGA result still adds information.
- A same-cohort GISTIC-style comparison and a label-concordance table are added, so the label refinement is measured, not asserted.
- Tissue-site stratification, the landmark, the PH rule, missing data and the purity role are fixed.
- Study descriptions are corrected (Noack is a 4-study IPD analysis; Kim includes 840 external patients). Hsu 2022 (the 2.19 value) is added.

## 1. Question, user and decision

> In TCGA-GBM patients with IDH-wildtype tumours treated with RT and TMZ, what is the adjusted hazard ratio for the progression-free interval (PFI) of whole-gene CDKN2A zero-copy loss (ASCAT3), from a 3-month landmark, and how precisely does it narrow the published range?

**Users and decision.**
- *Trial designers using CDKN2A/B as a DNA eligibility or stratification marker.* Verified examples: NCT02981940 (abemaciclib, recurrent GBM) requires CDKN2A/B homozygous deletion or CDK4/6 amplification by DNA copy-number report; NCT05094336 (AMG 193) lists homozygous CDKN2A or MTAP loss [C, Round 4 item 4]. Their decision: whether CDKN2A deletion is a prognostic imbalance that must be stratified in randomised designs or adjusted in single-arm comparisons. A precise TCGA estimate informs the expected prognostic effect used in that planning.
- *Meta-analysts* who pool CDKN2A HRs from heterogeneous labels.
- **Not claimed:** a change to WHO grading. In IDH-wildtype GBM, CDKN2A deletion does not change the grade.

**What each result would mean** (see section 6): a "harmful, consistent" result supports keeping CDKN2A as a stratification factor; "excludes published size" suggests the single-cohort HRs are inflated; "inconclusive" adds weight only through the pooled update.

## 2. Why: the published record (all numbers from [C] unless marked)

| Study | Design | Label | Endpoint | n | Adjusted HR (95% CI) |
|---|---|---|---|---|---|
| Kim 2026 | Asan cohort + 840 external (TCGA 234, MSKCC 410, GLASS 106, CPTAC 90) [R] | NGS homozygous | OS | Asan + 840 | 1.38 (1.05-1.80); external checks "inconsistent" [R] |
| Kim 2026 | Asan only | NGS | PFS | Asan | 1.40 (1.05-1.85) |
| Ma 2020 | single institution | F1CDx NGS (150 of 367 tested) | OS / PFS from RT | 367 | OS 1.57 (1.003-2.46); PFS 1.57 (1.04-2.36); RT+TMZ subset PFS 2.02 (1.20-3.41) |
| Hsu 2022 | single institution | not extracted | OS | 167 | 2.192 (1.343-3.578) |
| Noack 2024 | IPD from digitised KM curves, 4 studies, 212 IDH-wt GBM; likely overlaps Hsu | mixed | OS | 714 (all grades) | 1.5 (abstract) or 1.6 (results), 1.1-2.1 |
| Funakoshi 2021 | single institution [R] | homozygous deletion | OS | 100 | significant in MGMT-unmethylated only; "could not be validated" in TCGA [R] |
| Liu EM 2022 | single institution [R] | HD | OS | 72 | p = 0.032 multivariable, no HR in abstract [R] |

So the published adjusted HRs run from 1.38 to 2.19 (OS) and 1.40 to 2.02 (PFS), mostly single-institution, and external TCGA checks are weak or null. **Only three PFS HRs exist in this table**; most evidence is OS.

**What this study adds over Funakoshi and Kim.** Both report TCGA as weak or null but give no TCGA HR with CI in the text read ([R]; Kim's per-cohort TCGA HR is in a supplement not extracted). Neither restricts to RT+TMZ, uses a landmark, or uses a whole-gene zero-copy label. This study gives the CI, and measures how much the label choice itself moves the HR (section 5).

## 3. Estimand

- **Population:** TCGA-GBM, IDH-wildtype by IDH1/2 mutation calls, diagnosed ≥ 2005, RT = TRUE and TMZ = TRUE, ASCAT3 available: **n = 143** [F2]. Must be event-free and under follow-up at 3 months from diagnosis.
- **RT/TMZ fields:** the exact TCGA clinical table, field names and the handling of "unknown"/NA are written into the lock file from the code that produced the 143. Concurrent vs adjuvant TMZ is not distinguishable and is stated as a limit.
- **Exposure:** ASCAT3 gene-level total copy number = 0 for CDKN2A vs ≥ 1. Measured at diagnosis (baseline).
- **Outcome:** TCGA-CDR PFI (Liu 2018, which recommends OS and PFI for GBM [R]). Time origin reset to the 3-month landmark. Patients with a PFI event or censoring before 3 months are excluded.
- **Summary:** conditional Cox HR, 95% CI, two-sided α = 0.05.
- **Covariates (fixed, from a DAG in the lock file):** age (linear; restricted cubic spline as sensitivity), MGMT (binary, methylated vs not), KPS (binary, ≥ 80 vs < 80). Purity is **not** in the primary model (see below).
- **Intercurrent events:** death without progression is a PFI event per the CDR definition. Loss to follow-up is censored.
- **Secondary estimand (supportive, not tested):** OS from the same landmark. It is reported beside PFI because most published HRs are OS.

**Purity role.** Purity affects whether ASCAT calls a zero copy, so it is a driver of exposure measurement, not a confounder of the CDKN2A-outcome link. Primary: unadjusted for purity. Sensitivity: purity-adjusted, and restricted to purity ≥ 0.4.

## 4. Data checks before the lock (no outcome values)

Written by script to `output/trackC_prelock_counts_2026-12-13.json`:
1. **Purity source:** open `summary.ascatv3TCGA.penalty70.hg38.tsv` (VanLoo release) and report GBM rows, purity column name, and match count to the 143. Fallback: PanCanAtlas ABSOLUTE purity, with coverage.
2. **ASCAT QC pre-filter:** the public release keeps only "Pass" and "Likely normal" and drops profiles with homdel_largest ≥ 20 Mb or homdel_size ≥ 40 Mb [R]. Excluded samples are absent and cannot be compared. Report: TCGA-GBM SNP6 cases with GDC ASCAT3 (511 [F2]) versus all TCGA-GBM SNP6 cases, and say that the large-homdel filter may preferentially remove large 9p21 deletions. This bias is listed as a limit; it is checked against ABSOLUTE calls (item 5).
3. **Covariate missingness** in the 143: age, KPS, MGMT, purity; and patients per tissue source site (TSS).
4. **Zero-copy prevalence** in the 143.
5. **Label concordance (no outcomes):** ASCAT3 zero-copy vs ABSOLUTE homozygous deletion vs GISTIC -2 thresholded calls on the same patients. Cohen's kappa and the 2 × 3 cross-table.
6. **Landmark exclusions:** count of patients without follow-up through 3 months, using presence of a follow-up record before 3 months only. This reveals partial outcome structure and is disclosed as such.
7. **Data-exposure statement:** search this repo and older project outputs for any earlier TCGA-GBM survival analysis by CDKN2A. Record what was found and who saw it. At the time of writing this is **unknown**; Track A left TCGA untouched (Track A handoff), and [F2] never loaded outcome columns.

**Stop and switch rules (fixed now).**
- Recompute the minimum detectable HR with the item-4 prevalence and 107 planned events ([F2] `power.strict_ASCAT3.A_3mo_landmark`: events 107.0, minHR 1.719, both planning estimates from published PFS shapes, not data). If the recomputed minHR > 2.0, the expanded cohort (n = 187 [F2]) becomes primary, and the strict cohort becomes supportive.
- If fewer than 80 PFI events are expected after the landmark (from item 6), the study is reported as descriptive (point estimate and CI, no category).
- If any exposure-by-event cell has < 5 events, use Firth-penalised Cox.

## 5. Analyses

**Primary:** Cox model in section 3 on n = 143.

**Site handling:** stratify by TSS only for sites with ≥ 10 patients; pool the rest into one stratum. Sensitivity: robust cluster variance by TSS without stratification. Report the number of informative strata.

**Proportional hazards:** global Schoenfeld test at α = 0.05 (no "trend" trigger). If it fails, report time-split HRs at fixed cuts 6 and 12 months after the landmark. The HR stays primary. RMST difference at τ = 18 months after the landmark is a fixed **sensitivity** result, always reported (if the risk set at 18 months has fewer than 10 patients per group, τ drops to 12 months; this rule is fixed now).

**Missing data:** multiple imputation by chained equations, m = 20, imputing MGMT and KPS; the imputation model includes the exposure, all covariates, the event indicator and the Nelson-Aalen cumulative hazard. Rubin's rules. Sensitivity: complete case; delta adjustment for MGMT-missing with log-HR shifts of −0.5, 0, +0.5 on the MGMT effect.

**Supportive (no formal test; all reported regardless of agreement):**
- 6-month landmark.
- ABSOLUTE homozygous-deletion label and GISTIC -2 label on the same patients. The ratio of each HR to the primary HR is reported with a bootstrap CI. This directly measures the effect of the label choice.
- Expanded cohort, n = 187.
- OS as outcome.
- Purity-adjusted and purity ≥ 0.4 restriction.

The v2 "same side of 1" concordance rule is dropped. Supportive results are shown as point estimates, CIs and HR ratios only.

**Pooled update (pre-specified).** Random-effects meta-analysis (REML, Hartung-Knapp CI) of log HRs, run separately for OS (Kim OS, Ma OS, Hsu OS, TCGA OS) and PFS (Kim PFS, Ma PFS, TCGA PFI). Noack is excluded from the pool because its IDH-wt data likely overlap Hsu [C]. Report the pooled HR, τ², and the 95% prediction interval, with and without TCGA. With 3-4 studies, τ² is poorly estimated; this is stated. Study set frozen at lock after the full screen (section 9).

## 6. Interpretation rule (fixed now; exclusive and exhaustive)

Two checks on the primary 95% CI: **L** = lower bound > 1.0; **U** = upper bound < 1.38 (1.38 is the smallest published adjusted HR in section 2).

| L | U | Label |
|---|---|---|
| yes | no | **Harmful, consistent with published size** |
| yes | yes | **Harmful but smaller than published** |
| no | yes | **Excludes published size** (sub-label "protective" if upper bound < 1.0) |
| no | no | **Inconclusive** |

Worked examples: CI 1.1-1.8 → consistent; 1.05-1.35 → smaller than published; 0.9-1.35 → excludes published size; 0.6-0.95 → excludes, protective; 0.9-1.7 → inconclusive.

## 7. Precision (planning)

- With 107 events and prevalence 0.5, SE(log HR) ≈ 1/√(107 × 0.25) ≈ 0.19. At a true HR of 1.5 the expected CI is about 1.03 to 2.20. So "harmful, consistent" and "inconclusive" are about equally likely if the published effect is real. The study can rule out HR ≥ 1.38 only if the true HR is near 1.0.
- This is stated up front: the main value is the CI and the pooled update, not a yes/no answer.

## 8. Fixed outputs
Flow diagram (143 → landmark → analysed); KM curves by exposure from the landmark; primary model table; Schoenfeld plot; label cross-table; forest plot of TCGA primary, supportive and published estimates with the pooled estimate and prediction interval.

## 9. Prior art and search log

- [R] PubMed 2026-12-13: CDKN2A + homozygous + deletion + glioblastoma + survival + TCGA: 4 hits (read). CDKN2A + glioblastoma + landmark + temozolomide: 0. CDKN2A + IDH-wildtype + glioblastoma + homozygous + deletion + survival: 24 (4 read, **20 unscreened**). Landmark/immortal-time query: 1 hit, unopened. TCGA + glioblastoma + "progression-free interval" + CDKN2A: 0.
- Reviewer-named items **not yet verified by us**: Lu 2020 meta-analysis (PMID 32385699), Nakasu 2025 meta-analysis (Neuro-Oncol Adv), Lee 2024 (PMC11505494; abstract snippet only [R]). They are added to the screening list, not to the table, until read.
- Before lock: screen all 24 + 1 hits, read Lu 2020, Nakasu 2025, Lee 2024 and Kim 2026 supplementary TCGA results; run the same strings in Europe PMC and bioRxiv; log counts and the closest 5 studies.

**Contribution (conditional).** No published TCGA-GBM HR with CI was found for this estimand (treated, landmarked, whole-gene zero-copy) in the queries above; 21 hits and the Kim supplement are unscreened, so this is **not yet verified**. It is a precision re-test with a measured label-choice effect. It is not new biology and not a new method.

## 10. Weakest points
1. About 107 events (planning estimate): the CI will be wide (section 7).
2. Proxy landmark from diagnosis; RT dates absent.
3. PFI is not RANO PFS; it is not adjudicated from imaging.
4. ASCAT QC pre-filter may remove large deletions; cannot be fully checked.
5. Extent of resection not available [R].
6. Prior TCGA outcome exposure in older projects not yet ruled out (section 4 item 7).

## 11. Lock
1. Write `trackC_prelock_counts_2026-12-13.json` (section 4).
2. Apply the switch and stop rules; record which cohort is primary.
3. Finish the screen; freeze the pooled-study list.
4. Freeze script and record SHA-256; hash inputs; tag `trackC-prereg-loop1`; push. External timestamped registration (OSF) if the user approves.
5. Run once. Deviations log.
