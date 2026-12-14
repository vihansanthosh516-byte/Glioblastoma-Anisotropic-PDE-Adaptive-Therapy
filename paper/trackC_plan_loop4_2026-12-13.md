# Track C plan, loop 4 (2026-12-13): how much do SNP6 copy-number callers disagree on CDKN2A deletion in TCGA-GBM, and does the disagreement move the hazard ratio?

**Status:** draft for scored review. Not locked. No TCGA outcome column opened. Replaces `trackC_plan_loop3_2026-12-13.md` (kept unchanged).

**Framing (fixed):** a methods note quantifying one known source of measurement error (copy-number caller choice) for one biomarker in one dataset. It is **not** a new statistical idea (misclassification of a binary exposure biases a Cox HR; Carroll et al., *Measurement Error in Nonlinear Models*, 2006; Gustafson 2003 — both cited from memory, **not re-read**). Its value is an empirical, same-patient size of that bias.

**Evidence keys**
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json` (SHA-256 `146557a5…8690`).
- **[C]** `paper/integration_citation_check_2026-12-13.md`. **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`.
- **[S3]** loop-3 searches; **[S4]** this loop's searches (section 10).

## 0. What changed from loop 3
1. **Primary deliverable is now the concordance study (C0)**, which needs no outcomes and is always presentable. The HR-shift aim (C1) is conditional on a pre-lock precision gate.
2. **Margin set a priori as a judgement** (0.80-1.25, the conventional equivalence range), no longer from the SD of published HRs (red-team 2; Bias fix 3). Hsu composite and Kim (TCGA overlap) used nowhere.
3. **One inference frame** for C1 (bootstrap test-inversion p-values, Holm on p-values, Holm-TOST).
4. **No redraw rule:** Firth fit in every resample.
5. **Precision-based estimability** replaces "discordant ≥ 10".
6. **PH failure:** average HR (Xu-O'Quigley weighted Cox) keeps the HR-scale margin.
7. **Computation order** for bootstrap × MICE fixed; CR2-for-Cox dropped.
8. **MGMT ±1 log-odds replaced** by a tipping-point analysis.
9. **Landmark/treatment selection** bounded by two pre-specified sensitivity estimands (all-comers; delayed entry) with an interpretation rule.
10. **Clinical-assay bridge** stated, with MTAP IHC accuracy now sourced (snippet) for context.
11. **New prior-art rows**: Roy 2016, Smith & Sheltzer 2018 / tcga-survival.com, measurement-error literature.
12. **External registration is a hard gate**; no outcome code runs without it.
13. Pre-lock item 6 (total event counts) labelled **limited outcome access**.

## 1. Questions

> Population: TCGA-GBM, IDH-wildtype by mutation calls, diagnosed ≥ 2005, ASCAT3 available. Main analysis subset: RT and TMZ recorded and event-free at a 3-month landmark (n = 143 before landmark [F2]).
> **C0 (primary, no outcomes).** Agreement on CDKN2A homozygous deletion between ASCAT3, ABSOLUTE and GISTIC2 (−2), and between each and RNA expression: 2 × 2 tables, kappa, flipper counts.
> **C1 (conditional primary).** On the same patients and model, Δ = log HR(label a) − log HR(ASCAT3), for OS and PFI — run only if the precision gate (section 5) passes.
> **C2 (secondary).** ASCAT3-label adjusted HR for OS and PFI, against Ma 2020 OS 1.57 (TCGA-free, CDKN2A-only [C]).

## 2. Users and clinical relevance (stated narrowly)
- **Meta-analysts pooling CDKN2A HRs across assays** (Noack 2024 IPD, 4 studies, HR 1.5 (1.1-2.1), abstract [S2-1]). Whether Noack reports I²/τ is **unread** (could-not-fix 1); so no claim is made that caller-driven Δ exceeds published heterogeneity.
- **Clinical guidance context (from knowledge, not re-read this loop):** WHO CNS5 (Louis 2021) uses CDKN2A/B homozygous deletion for grading IDH-mutant astrocytoma, not for IDH-wt GBM diagnosis. So in IDH-wt GBM the only decisions a CDKN2A call affects are prognostic counselling and trial eligibility/stratification (e.g. MTAP-targeted trials NCT05275478, NCT05094336 [C Round 4]). No treatment decision is claimed.
- **Clinical-assay bridge.** Clinics use NGS panels, methylation-array CNV (e.g. conumee) or MTAP/p16 IHC, not SNP6. C0/C1 do not transfer to those assays; this is **the main limit**. For context only: MTAP IHC vs CDKN2A HD in IDH-wt glioma, sensitivity 94.1%, specificity 98.3% (Pichardo-Rojas 2025, Neurology meta-analysis, https://www.neurology.org/doi/10.1212/WNL.0000000000212425, snippet [S4-1]); Dono 2025 (PMC12199257) 92.3% / 97.5% (snippet [S4-1]). If SNP6 callers disagree more than these clinical-assay error rates, caller choice is a larger error source than the clinical surrogate; this comparison is descriptive.
- **Worked example (assumed numbers, exponential survival):** with a non-deleted median OS of 15 months (assumed), HR 1.5 gives a deleted-group median of 15/1.5 = 10 months; a caller shift at the margin (×1.25, HR 1.875) gives 15/1.875 = 8 months. A 2-month difference in a counselling median is what the margin represents.

## 3. Published references (fixed rules)
| Study | Exposure | Endpoint | HR (95% CI) | TCGA? | Use |
|---|---|---|---|---|---|
| Ma 2020 | CDKN2A (F1CDx) | OS | 1.57 (1.003-2.46) | no | C2 benchmark [C] |
| Ma 2020 | CDKN2A, RT+TMZ subset | PFS | 2.02 (1.20-3.41) | no | cross-endpoint context [C] |
| Hsu 2022 | CDKN2A+CDKN2B+MTAP | OS | 2.192 | no | context only (composite) [C] |
| Kim 2026 | NGS | OS | 1.38 | yes | excluded [C][R] |
| Noack 2024 | mixed | OS | 1.5 (1.1-2.1) | unknown | context [S2-1] |
The population-matching rule (prefer RT+TMZ subset HRs) was written **after** the literature values were known; it is stated as post hoc relative to the literature. Single-study benchmark: stated in every C2 sentence. A second TCGA-free CDKN2A-only OS HR was **not found** (could-not-fix 2).

## 4. Label definitions (operational; frozen at lock)
- **ASCAT3:** GDC gene-level copy-number file (ASCAT3 workflow); deleted = copy number 0 for CDKN2A in the gene-level table (whole-gene minimum). Partial-gene deletions count as deleted only if the gene-level minimum is 0.
- **ABSOLUTE:** PanCanAtlas ABSOLUTE gene-level calls (release to be named with date at lock); deleted = homozygous deletion call.
- **GISTIC2:** Firehose/GDAC `all_thresholded.by_genes` (run date named at lock); deleted = −2.
- **RNA:** CDKN2A STAR expression; low-expression label per Track A's locked rule (Codex owns it); descriptive only.
- **Endpoints:** OS and PFI per TCGA-CDR (Liu et al. 2018, Cell; cited from memory, **not re-read**), including its caveat that PFI in GBM is record-abstracted, not imaging-adjudicated.
Coverage of ABSOLUTE and GISTIC inside the 143 is **unknown** ([F2] counts only ASCAT3 and RNA); counted at pre-lock (section 5).

## 5. Pre-lock checks (no outcome–exposure link)
Script `output/trackC_prelock_counts_<date>.json` (to be written):
1. ASCAT3 zero-copy prevalence in the 143 (replaces the planning 0.57).
2. |S_a| for ABSOLUTE and GISTIC; overlap with the RNA n = 108 [F2].
3. ASCAT3 vs ABSOLUTE and ASCAT3 vs GISTIC 2 × 2 tables; kappa; discordant n. **This is C0 and is reported whatever happens next.**
4. MGMT, KPS, TSS coverage; number and size of TSS clusters; complete-case n.
5. **Limited outcome access (labelled so):** total post-landmark OS deaths and PFI events, no exposure split, timestamped, logged as a deviation-class step.

**C1 precision gate (fixed now).** Simulate 2000 datasets with the observed 2 × 2 tables, total events, prevalence and true HR 1.5 (non-differential flips at the observed discordance). C1 runs for label a only if (i) the projected 95% CI half-width of Δ ≤ 0.223 on the log scale and (ii) expected events among discordant patients ≥ 10. Otherwise C1 is "not estimable" and only C0 is reported. The projected outcome is written into the lock file before any outcome code.

**Feasibility stop.** If |S_a| < 100 for both alternative labels, C1 is dropped at pre-lock and the paper is C0 + C2.

## 6. Analysis
- **Model:** Cox; age (linear), MGMT (methylated vs not), KPS (≥ 80 vs < 80); cap 3 covariates. KPS dropped if > 40% missing.
- **Computation order:** cluster bootstrap over TSS (B = 2000, seed 20261213) → inside each resample, MICE m = 5 (imputation model: all three caller labels, TSS indicator, covariates, event indicator, Nelson-Aalen hazard) → Firth-penalised Cox on each imputed set for both labels → Rubin pooling within resample → Δ per resample. Software: R `mice`, `coxphf` (Firth), `coxphw` (average HR). No redraws: Firth handles sparse cells. If < 20 TSS clusters (after merging sites < 3 patients), patient-level bootstrap is used instead (C1 and C2 alike), because a cluster bootstrap with few clusters under-covers; this is stated.
- **C1 inference (one frame):** two-sided bootstrap p-value for H0: Δ = 0 by test inversion (smallest α at which the percentile interval excludes 0). Holm step-down on the 4 p-values (2 labels × 2 endpoints), family-wise α = 0.05; simultaneous CI for the rank-j hypothesis at level 1 − α/(k − j + 1). **Equivalence:** TOST p-value = max of the two one-sided bootstrap p-values against ±0.223; Holm on the 4 TOST p-values.
- **PH failure** (Schoenfeld global p < 0.05): Xu-O'Quigley average HR (`coxphw`) for both labels; margin unchanged.
- **MGMT missing:** tipping-point analysis — shift imputed log-odds of methylation by δ over [−3, +3] in steps of 0.5 and report the δ at which C2's label (section 8) changes. No δ is claimed as plausible.
- **Selection sensitivity (pre-specified estimands):** (a) all IDH-wt with ASCAT3, no treatment restriction, time zero at diagnosis; (b) delayed entry at 3 months. **Rule:** if either differs from the main C2 log HR by more than 0.223, every C2 sentence adds "the estimate depends on the treated-landmark population".
- **Agreement analysis (descriptive):** for each caller pair, Beta(a + 1, b + 1) priors on positive and negative agreement, where a, b are the 2 × 2 counts divided by 2 (effective sample size halved for shared segmentation, a judgement). Each of 2000 draws reassigns labels of discordant patients with the drawn probabilities and refits C2; the 2.5-97.5 percentiles of the HR are reported as "HR range under caller uncertainty", not a correction.

## 7. C1 decision rules (exhaustive, in order)
Margin ±0.223 log-HR (0.80-1.25): **a judgement**, the conventional equivalence range, matching the worked example (section 2). Sensitivity margin ±0.105 (0.90-1.11).
1. Not estimable (gate failed) → C0 only.
2. Material: Holm-significant and point estimate outside the margin.
3. Detectable but small: Holm-significant, point inside margin.
4. Equivalent: all Holm-TOST significant.
5. Imprecise: everything else. (Loop-3 cell 5 with unsourced 0.67/1.5 cut-offs is dropped.)

## 8. C2 labels
L = lower bound > 1.0; U = upper bound < 1.57. Cells as loop 3 (Harmful-consistent / Harmful-smaller / Excludes published / Inconclusive). Planning: SE ≈ 1/√(107 × 0.57 × 0.43) = 0.195 (planning events 107 [F2], prevalence 0.57 placeholder); replaced by pre-lock counts. "Inconclusive" is the likely cell; stated now.

## 9. Presentable outputs (fixed outline)
- **Figure 1 (always):** three-caller + RNA concordance (UpSet or 2 × 2 panels) with flipper counts.
- **Table 1 (always):** kappa, discordant n, events among flippers.
- **Figure 2 (if C1 runs):** Δ with Holm CIs and margin bands.
- **Table 2:** C2 and both selection-sensitivity estimates.
Abstract shells as loop 3 section 9, with the C0 sentence first: "SNP6 callers disagreed on CDKN2A deletion for [d] of [n] IDH-wt GBM patients (kappa [k])."

## 10. Prior art
### 10.1 Search log
- [S3-3] (loop 3): 8 web hits, no same-patient caller comparison for a prognostic HR (snippet).
- [S4-1] Firecrawl web 2026-12-13, "MTAP immunohistochemistry surrogate CDKN2A homozygous deletion glioma sensitivity specificity": 6 results (Dono 2025; Satomi 2021; Pichardo-Rojas 2025; Maragkou 2023; Gundogdu 2024). Context for the assay bridge.
- [S4-2] Firecrawl web 2026-12-13, "Roy 2016 CDKN2A copy number expression survival TCGA": 4 results; Roy 2016 (PMC4864611) reconciles OS differences between CDKN2A copy number and expression in TCGA (snippet); tcga-survival.com; Smith & Sheltzer 2018 eLife (pan-cancer CNA/survival).
- **PubMed/Europe PMC hit counts:** attempted via E-utilities; **blocked by the session permission system** (could-not-fix 1). Strings for lock: `CDKN2A AND (ASCAT OR GISTIC OR ABSOLUTE OR "copy number caller") AND (survival OR "hazard ratio") AND glioblastoma`; `"copy number" AND caller AND concordance AND TCGA`.

### 10.2 Closest prior art
| Work | What it did | What C0/C1 add |
|---|---|---|
| Roy 2016 (PMC4864611) | CDKN2A copy number vs expression and OS in TCGA (snippet) | three DNA callers on the same patients; frozen rule; HR ratio |
| Smith & Sheltzer 2018; tcga-survival.com | pan-cancer CNA–survival with one pipeline | caller as the varied factor |
| Li 2025 (PMC12143045) | homo- vs heterozygous deletion and prognosis (snippet) | caller, not zygosity |
| Kocakavuk 2023 | **not retrieved** | unknown |
| Measurement-error theory (Carroll 2006; Gustafson 2003) | known attenuation under misclassification | empirical size for one biomarker |
**Claim:** "A pre-registered same-patient quantification of CDKN2A deletion disagreement among three SNP6 callers in TCGA-GBM and its effect on the HR." Unverified: database searches, Kocakavuk/Li/Noack/Roy full texts, conference abstracts, non-English work. **Not a new method.**

## 11. Exposure and registration
- Lock step 1: repo/git-history search for earlier TCGA CDKN2A survival fits (command and output pasted into the lock file); the user's answer on viewing cBioPortal CDKN2A curves recorded. Unresolved → "confirmatory-unblinded".
- **External registration (OSF/AsPredicted) is a hard gate:** no outcome code runs without the URL and timestamp in the lock file. The "not externally pre-registered" fallback is removed.

## 12. Weakest points
1. SNP6 callers share segmentation; C0/C1 measure instability, not accuracy, and do not transfer to clinical assays.
2. C1 likely gated out; C2 likely Inconclusive; single-study benchmark.
3. Treated-landmark population; post-baseline treatment flags.
4. PFI not imaging-adjudicated.
5. Margin is a judgement.

## 13. Lock order
1 exposure checks → 2 pre-lock JSON incl. C0 and precision gate → 3 searches → 4 external registration (hard gate) → 5 freeze script, SHA-256, tag `trackC-prereg-loop4` → 6 run once; deviations log.

## 14. Could not fix
1. PubMed/Europe PMC counts (E-utilities blocked) and full reads (Noack I²/τ, Kocakavuk, Li, Lu, Roy).
2. Second TCGA-free CDKN2A-only OS HR.
3. ABSOLUTE/GISTIC coverage and discordant counts: need TCGA label files not opened in this pass.
4. Exposure check: needs the user and a repo search run at lock.
5. Exact ABSOLUTE/GISTIC release identifiers: named at lock.
