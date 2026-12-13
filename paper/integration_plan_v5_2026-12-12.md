# Integration plan, Tracks A, B, C: v5 (2026-12-12)

This version replaces v4. Status: DRAFT for scored review. No model has been fit and no outcome statistic has been computed.

**Evidence files**
- Feasibility counts (IDs and covariates only):
  - `output/integration_feasibility_2026-12-12.json`
  - `output/integration_feasibility_v2_2026-12-12.json`
  - The matching `.md` files.
- Logged prior-art search, rounds 1 and 2: `paper/integration_priorart_log_2026-12-12.md`.

A ✔ mark means a primary source was checked and recorded in the log. Items without ✔ are not claimed as verified.

## Exposure record (frozen)
- On 2026-12-12 a design-level Burdenko label inventory was run. It counted only these patient-level totals:
  - 756 labels;
  - 96 patients with ≥1 "progression";
  - 40 of those patients with a later non-progression label;
  - 33 patients with "pseudo progression";
  - 78 death dates.
- No time-resolved, bin-level or covariate-level statistic was computed.
- **B2's bounds use the same kind of counts, so B2 is partly exposed.** This is stated in every B2 report.
- This plan is committed and tagged `integration-prereg-v5` before any model is fit.

## The 7 gates (every track)
1. A real problem, with a named user.
2. A full prior-art search, logged.
3. One-meaning truth or estimand.
4. n and power/precision set before analysis.
5. Baselines first.
6. Split or validation fixed.
7. A pushed lock before scoring.

---

## 0. Integration: a modular decision model with transported inputs

**Named user:** the neuro-oncologist and tumor board who see the first new or enlarging enhancement after chemoradiation in IDH-wildtype GBM. They must decide: act now (re-resection, second-line therapy, stop TMZ), or rescan, and if so when. This decision happens in 20-30% of patients in the first months (Hoosemans 2025: PsP 51/175 ✔; Radbruch 2015: 9/79 ✔). RANO 2.0 sets a 12-week confirmation window by consensus, not from a quantitative derivation (Wen 2023 ✔, per the log).

**Core mechanism (one principled formula)**
- New enhancement at time t after RT end comes from two competing processes:
  - true progression, with hazard λ_TP(t);
  - pseudoprogression onset, with hazard λ_PsP(t).
- So: **P(TP | new enhancement at t) = λ_TP(t) / (λ_TP(t) + λ_PsP(t))**.
- **λ_TP(t)** comes from the PFS curve in the TMZ era (Stupp 2005: median PFS 6.9 months ✔). A biomarker with progression hazard ratio HR scales it: λ_TP × HR. This is the stated proportional-hazards assumption.
- **λ_PsP(t)** comes from the PsP onset-time data:
  - Radbruch 2015 interval counts ✔: 6/45 at 1 month, 2/17 at 4 months, 1/9 at 7 months, 0/8 at 10 months;
  - Hoosemans 2025: 71% of PsP after 4 months ✔;
  - and the Track B estimate.
- A biomarker that changes PsP risk itself (MGMT methylation) scales λ_PsP. Direct evidence ✔:
  - Brandes 2008: PsP 21/23 in methylated vs 11/27 in unmethylated, among patients with enlarging enhancement;
  - Balaña 2017: OR 3.48 for PsP vs early progression.
- CDKN2A has no PsP evidence (log: 0 relevant hits). So it may only scale λ_TP, through its progression HR.

**Integration questions**
- **(i)** Track B: the fixed-window contradiction curve for first progression calls, by time since RT.
- **(ii)** C-S: the confirmation policy as a threshold map over the harm ratio. Each policy obeys a primary cap of ≤10% wrong "act" decisions on PsP.
- **(iii)** C-S: the biomarker-shift threshold that changes the policy. **MGMT is the primary biomarker module**, because it has direct evidence. **CDKN2A is the secondary module.** It enters only through λ_TP via the pooled HR from C-R.
- **(iv)** Track A: the value of RNA triage in specimens with RNA but no DNA result. It is reported as 0 unless CDKN2A crosses the (iii) threshold.

**Sources (no patient-level joins; every link is labeled an assumption)**

| Input | Source | Population |
|---|---|---|
| B1, B2, B3 | Burdenko CSV | Russia 2014-2020 |
| λ_TP baseline | Stupp 2005 PFS; sensitivity on the TCGA strict-cohort PFS curve | international RCT; USA |
| λ_PsP shape | Radbruch 2015, Hoosemans 2025, Track B | Germany, Netherlands, Russia |
| MGMT effect | Brandes 2008, Balaña 2017 | Italy, Spain |
| CDKN2A HR | Bayesian meta-analysis (C-R) | mixed |
| harms | scenario grid (no published values; logged) | — |
| A characteristics | Track A, CPTAC | CPTAC |

**Scenario sets (each is complete)**
- **S1:** λ_PsP from B (Burdenko).
- **S2:** λ_PsP from the literature (Radbruch + Hoosemans).
- **S3:** S2 plus the TCGA-curve λ_TP.

Report whether the policy agrees across S1-S3.

---

## 1. Track A (fixed by the user; Codex runs it)

**Handoffs**
- calibrated p(zero-copy | RNA);
- locked sensitivity, specificity and PPV, plus DNA tests saved, each with a CI;
- a frozen scorer.

**A-C shared-patient check (exploratory)**
- Population: the strict TCGA cohort with primary-tumor GDC STAR RNA, **n = 108** ✔ (feasibility v2).
- Minimum detectable HR **1.87** at a 3-month landmark. This is a planning estimate.
- Test: does A's RNA probability carry the same prognostic information as the ASCAT3 DNA label? Measures: Harrell C and a likelihood-ratio test.
- Labeled exploratory because it is underpowered.
- A is never refit on TCGA. CPTAC PDC000446 is never touched by B or C. TCGA/CPTAC ID overlap is 0/205 ✔.

**DNA-missing fraction:** no published testing rate (logged). It is swept from 10% to 60% and labeled as an assumption.

---

## 2. Track B (progression): contradiction of first progression calls

**Data:** the Burdenko clinical CSV, CC BY 4.0, on disk. v1 uses labels and dates only.

**Population**
- **Primary:** all 178 patients with an RT end date. Of these, 96 patients have ≥1 progression label (inventory counted over all 180 rows).
- **Sensitivity:** IDH-negative patients with RT end and ≥1 follow-up, **n = 100** ✔. Rationale: the primary uses all patients for precision; IDH status is a covariate.

**B1 (primary estimand)**
- Unit: each patient's first progression call.
- Estimate: the **Aalen-Johansen CIF of a contradicting label within 12 weeks of the call**, stratified by call time.
- Strata (fixed): <12 weeks, 12-26 weeks, >26 weeks after RT end.
- Death is a competing event. Patients are censored at their last scan.
- Merge rule (fixed): a stratum with fewer than 20 calls merges into the next later stratum.
- Primary window: **12 weeks**. Sensitivity windows: 8 and 16 weeks.
- A multistate model from RT end is a **sensitivity analysis only**.

**Visit-informative timing (fixed)**
- Inverse-intensity weights from an Andersen-Gill visit model. Predictors: time since RT, previous label.
- Weights truncated at the 1st and 99th percentiles.
- Diagnostics: maximum weight and effective sample size.
- If ESS < 50% of n, the **unweighted estimate becomes primary**.

**Death ascertainment:** sensitivity bounds that treat silent loss >6 months after the last scan as possible death.

**MGMT** (95/180 present)
- Multiple imputation, m = 20, with event indicators in the imputation model. Complete-case as sensitivity.
- MGMT enters B only as a stratifier, as a secondary analysis.

**Compound labels:** the first-named label counts. The other choice is a sensitivity analysis.

**B2 (bounded PsP fraction; partly exposed)**
- Lower bound: explicit PsP labels, plus reversals with no later progression.
- Upper bound: all reversals.

**B3:** confirmation delay under each policy.

**Precision rule (fixed now)**
- Expected 95% CI half-width is about ±0.17-0.20 per stratum, with about 25-35 calls per stratum.
- **If any stratum's half-width is >0.15, C-S uses S2 (literature λ_PsP) as its primary scenario, and S1 becomes a sensitivity scenario.** This removes the fork before any data are seen.

**Secondary prediction comparison**
- Model: call-history model with **≤3 predictors** (time since RT, MGMT, previous label).
- Baselines:
  - face value;
  - RANO 2.0 confirmation;
  - mRANO;
  - an MGMT rule built as in Balaña (PsP vs early progression).
- Validation: 10×5 repeated patient-level cross-validation, .632+, and a calibration plot.
- Scored against the clinic's later labels, not against truth. Internal validation only.

**Prior art:** not found in 13 logged queries.
- Closest: Hoosemans 2025 (mixed response 9.1%, classification only) ✔.
- Radbruch 2015 (interval counts only) ✔.
- STRIDE (image-pair classifier; no reversals or competing risk) ✔.
- Guo & Mirzaei 2026 (one label per patient) ✔.

**Handoff to C-S:** Beta-distributed stratum estimates for B1, B2 bounds, and the λ_PsP shape implied by the timing of explicit PsP labels.

---

## 3. Track C (treatment)

### C-R: CDKN2A zero-copy loss, harmonized TCGA estimate within a Bayesian meta-analysis

**Cohort** ✔ (feasibility v2)
- **Primary strict cohort, n = 143.** Filters:
  - IDH-wildtype by IDH1/2 mutation calls;
  - diagnosis ≥2005;
  - radiation_any = TRUE and chemo_tmz = TRUE;
  - ASCAT3 copy number available.
- **Sensitivity cohort, n = 187.** Adds unsequenced NON-G-CIMP cases. G-CIMP is a methylation proxy for IDH, and the direction of its bias is unknown.

**Label**
- Primary: ASCAT3 gene-level total copy number = 0.
- Sensitivity: ABSOLUTE and ASCAT2.
- This is not Track A's assay. That is stated.

**Landmark and outcome**
- Landmark at **3 months from diagnosis**. This keeps early progressors in the cohort better than 6 months does. TCGA has no RT dates, so the landmark is an assumption.
- Primary outcome: PFI. Secondary: OS.
- Covariates: age, plus KPS and MGMT where present. MGMT by multiple imputation, with the outcome in the imputation model.

**Planning precision** (from published PFS shapes, not from our data)
- Strict cohort: about 107 events, **minimum detectable HR 1.72**.
- Sensitivity cohort: about 140 events, minimum detectable HR 1.61.
- **TCGA alone is expected to be inconclusive for HRs near 1.4.** That is stated. Its role is to add one harmonized estimate to the pool.

**Pooling: Bayesian random-effects meta-analysis**
- Prior on τ: half-normal(0, 0.5).
- Studies:
  - Kim 2026, Asan: HR 1.38 (1.05-1.80) ✔. Its external cohorts include TCGA, but it gives no TCGA-specific HR, so only Asan enters.
  - Ma 2020: HR 1.57 (1.003-2.46) ✔.
  - Hsu 2022: HR 2.19 (1.34-3.58) ✔.
  - Noack 2024: reconstructed IPD from trials, HR about 1.5 ✔. Overlap with the others was checked: it is trial-based.
  - TCGA: new estimate.
- Report the posterior HR, the posterior τ, the prediction interval, and a leave-one-out sensitivity analysis.
- **The posterior HR feeds C-S.**
- Novelty is narrow: the first TCGA estimate with array zero-copy calls, mutation-defined IDH, a strict TMZ-era cohort and a landmark, plus a harmonized pooled HR. Kim 2026 is the closest work and is distinguished in the log.

**Dropped:** CDKN2A × TMZ interaction. It is not estimable here.

### C-S: PsP-aware confirmation policy

**Model**
- A Markov model starting at new enhancement at time t.
- The latent state is TP or PsP, with prior probability from the core mechanism.
- Policies:
  - act now;
  - rescan at 4, 6, 8 or 12 weeks;
  - RANO 2.0 confirmation;
  - an MGMT-stratified rule;
  - a CDKN2A-stratified rule.

**Inputs and distributions (fixed)**
- B1 strata: Beta.
- Literature PsP: Beta(51, 124) (Hoosemans).
- Radbruch interval counts: Beta per interval.
- MGMT effect: lognormal, from Brandes and Balaña.
- CDKN2A HR: lognormal posterior from C-R.
- **Harm ratio** (delay harm ÷ wrong-switch harm):
  - Full grid: log-spaced from 0.1 to 10.
  - **Primary display region: 0.33 to 3.** Pre-specified as "within a 3-fold range of equal harm", because no published per-week values exist (logged).
  - An expert elicitation of ≥3 neuro-oncologists is listed as future work. It needs the user's OK before any contact.
- Utilities: Garside (PFS 0.74, PD 0.73) ✔. Their gap is too small to drive the result. That is stated.

**Calibration gate (sanity check only)**
- PsP 29.1% (51/175) ✔.
- 71% of PsP occurring after 4 months ✔.
- Overall survival (OS): PsP 16.6 months vs TP 11.6 months ✔.
- Mixed response 9.1% ✔.
- Radbruch interval PsP counts ✔.

Matching these targets does not validate the harm values. That is stated.

**Outputs**
1. A threshold map of the best policy over (harm ratio × t), with the primary 10% cap. Sensitivity caps: 5% and 15%.
2. EVPPI (Strong regression method).
3. Biomarker threshold. MGMT's and CDKN2A's posterior effects are plotted against it.
4. Value of A's triage, defined in (iv).
5. Agreement across S1, S2 and S3.

**Compute**
- PSA: 10⁵ draws.
- EVSI for a future PsP-timing study, by nested Monte Carlo on HPC.
- The old simulator is retired.

**Prior art:** not found in 8 logged queries.
- Closest:
  - Ji 2021 ✔ and HK-GBM ✔: PFS-based schedules with no PsP.
  - Baguet 2019, Heinzel 2012/13, Rosen 2022: FET-PET cost-effectiveness trees that model imaging modality, not PsP timing.
- The core mechanism formula: not found in 5 logged queries.

---

## 4. What "solved" means

| Part | Deliverable | Still a result if... |
|---|---|---|
| **B (headline)** | First fixed-window, competing-risk contradiction CIF for first progression calls, by call time, on an open cohort | Wide CIs: then S2 becomes primary by the fixed rule, and B is reported as the first estimate with its precision |
| **C-S (headline)** | P(TP \| enhancement, t) curves, a policy threshold map, an EVPPI ranking, biomarker thresholds | "It depends": the map shows on what it depends, and EVPPI names what to measure next |
| C-R | Harmonized TCGA estimate plus a pooled posterior HR | TCGA is inconclusive (expected); the pooled HR still feeds C-S |
| A-C | Exploratory test of RNA vs DNA prognostic equivalence | Underpowered, stated |
| Integration | One modular model using A, B, C, with MGMT as the primary biomarker and CDKN2A as secondary | CDKN2A falls below threshold: a quantified "no". Track A's value is then its triage benefit only |

## 5. Primary vs sensitivity (fixed)
**Primary choices**
- 12-week window.
- 10% cap.
- All-patient Burdenko cohort.
- Strict TCGA cohort.
- 3-month landmark.
- ASCAT3.
- Unweighted analysis if ESS < 50%.
- S2 replaces S1 as the primary scenario if B half-width > 0.15.

**Everything else is a sensitivity analysis.**

## 6. Before tagging
- Commit this file.
- Tag it `integration-prereg-v5`.
- No count is left pending: all are in the feasibility files.
