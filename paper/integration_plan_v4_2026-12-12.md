# Integration plan, Tracks A, B, C: v4 (2026-12-12)

Replaces v3. Status: DRAFT for scored review. No model has been fit, and no outcome statistic has been computed.

## Evidence files
- Feasibility counts (IDs and covariates only): `output/integration_feasibility_2026-12-12.json` and `paper/integration_feasibility_2026-12-12.md`.
- Documented prior-art log, with every query and hit count: `paper/integration_priorart_log_2026-12-12.md`.

✔ means the item was checked against the primary source.

## Exposure record (frozen)
On 2026-12-12, a design-level inventory of the Burdenko labels recorded these counts only:
- 756 labels in total;
- 96 patients with ≥1 "progression" label;
- 40 of those patients with a later non-progression label;
- 33 patients with "pseudo progression" labels;
- 78 death dates.

No time-resolved, bin-level or covariate-level label statistic was computed. This plan is committed and tagged `integration-prereg-v4` before any Track B model is fit.

## The 7 gates (apply to every track)
1. A real problem, with a named user.
2. A full, logged prior-art search.
3. A truth/estimand definition with one meaning.
4. n and power or precision computed before analysis.
5. Baselines first.
6. A split or validation scheme fixed in advance.
7. A pushed lock before scoring.

---

## 0. Integration: a modular, population-level policy analysis

This is a policy analysis with transported, non-identifiable links. It is **not** a per-patient decision.

**Headline deliverable:** the B1 contradiction curve feeding a PsP-aware confirmation policy, with an EVPPI ranking. CDKN2A and Track A are **secondary modules**.

> For IDH-wildtype GBM after chemoradiation:
> (i) the probability that a first progression call is contradicted within 12 weeks, by time since RT end, with death as a competing event (Track B);
> (ii) the confirmation policy that minimises expected loss while keeping wrong "act" decisions on PsP ≤10%, shown as a map over the harm ratio (Track C-S);
> (iii) the smallest biomarker-driven shift in the prior odds of true progression that changes that policy, and where CDKN2A's evidence-weighted effect falls relative to it (C-R into C-S);
> (iv) the value of Track A's RNA triage, conditional on (iii), in specimens that have RNA but no DNA result.

**Sources and populations.** Each input comes from one source:

| Input | Source | Population |
|---|---|---|
| B1, B2, B3 | Burdenko CSV | Russia 2014-2020, IDH-wildtype by local test |
| CDKN2A HR | TCGA + published cohorts | USA (TCGA ≥2005) plus a meta-analytic prior |
| PsP rate, timing, OS | literature | Hoosemans 2025, Balaña 2017 |
| Harms | **scenario grid** | none published (checked; see the prior-art log) |
| A operating characteristics | Track A (CPTAC sealed) | CPTAC |

C-S runs on **complete scenario sets**:
- **S1:** B1 with the C-R posterior HR.
- **S2:** literature PsP with the C-R posterior HR.
- **S3:** B1 with the literature HR only.

Report whether the policy agrees across S1-S3.

Every cross-source link is labelled as an assumption. In particular, **B1 → P(PsP) is an assumption bounded by B2**. Contradiction is label disagreement, not PsP.

---

## 1. Track A (fixed by the user; Codex runs it)

**Handoffs:**
- calibrated p(zero-copy | RNA);
- locked sensitivity, specificity and PPV, plus the number of DNA tests saved, each with a CI;
- a frozen scorer.

**A to C shared-patient check (secondary):**
- Apply A's frozen scorer to TCGA-GBM primary tumours with GDC STAR RNA-seq. GDC lists 293 TCGA-GBM cases with RNA-seq ✔. The primary IDH-wildtype eligible n is counted in feasibility step 2 before lock.
- Compare the prognostic information of A's probability vs the ASCAT3 DNA label in the same patients, using Harrell's C and a likelihood-ratio test.
- Report the minimum detectable effect for that n.

**Rule:** A is never refit on TCGA. CPTAC PDC000446 is never touched by B or C. Overlap with TCGA was checked: 0 of 205 by ID ✔.

**DNA-missing fraction:** no published testing rate for IDH-wildtype GBM was found (logged). Sweep it from 10% to 60% and label it as an assumption.

---

## 2. Track B (progression): contradiction of first progression calls

**Data:** the Burdenko clinical CSV.
- n = 180; 178 have an RT end date; 175 have ≥1 follow-up date after RT ✔ (feasibility file).
- **Primary population: IDH-negative, n = 101.** Sensitivity population: all 178, with IDH as a covariate. IDH is unknown for 66 patients; report this.

**B1 (primary estimand):**
- For each patient's first progression call at time t after RT end, the **Aalen-Johansen cumulative incidence of contradiction within 12 weeks**.
- Death is a competing event, and patients are censored at their last scan.
- There is no follow-up eligibility rule. As a sensitivity analysis, restrict to calls with ≥12 weeks of observation.
- t falls in 3 bins fixed now: <12 weeks, 12-26 weeks, >26 weeks.
- Merge rule (fixed): if a bin has fewer than 20 calls, merge it into the adjacent later bin.
- Window alternatives: 8 and 16 weeks. 12 weeks matches the RANO 2.0 confirmation window (Wen 2023 ✔).

**Multistate model:**
- It starts at RT end for every patient. States: no-call, called, confirmed, contradicted, plus death, which is absorbing from all states.
- **Visit-intensity model (fixed):** Andersen-Gill, with time since RT end and the previous label as predictors. The weights are inverse intensity, truncated at the 1st and 99th percentiles. Also report the number of scans per patient.
- **Death ascertainment:** death dates exist for 78 patients, and the follow-up process is undocumented. Sensitivity analysis: treat loss after the last scan beyond 6 months as possible death, using bounds.
- **MGMT:** 95 patients have a value. Use multiple imputation with m = 20. The imputation model includes all model variables and the event indicators. Run complete-case analysis as a sensitivity check.
- **Compound labels** take their first-named label. Sensitivity analysis: the other mapping.

**B2:** a bounded PsP fraction (lower: explicit PsP labels plus reversals with no later progression; upper: all reversals).

**B3:** confirmation delay under each policy.

**Secondary prediction comparison:**
- A call-history model with **≤3 predictors** (time since RT, MGMT, previous label) against 4 rules:
  - face value;
  - the RANO 2.0 confirmation rule;
  - mRANO;
  - an MGMT rule from Balaña 2017, built the way the OR was defined: PsP vs early progression, OR 3.48 ✔.
- Scored against the clinic's later labels, not against truth.
- Validation: 10×5 repeated patient-level cross-validation, the .632+ estimator, and a calibration curve. This is internal validation only.

**Precision (computed before any fit):**
- About 96 calls in the all-patient population; the IDH-negative subset is smaller and its count is set at lock from dates only.
- At p ≈ 0.4 and 25-35 calls per bin, the 95% CI half-width is about ±0.17-0.20. Report this as a limitation.

**Prior art:** OPEN.
- Hoosemans 2025: "mixed response" (9.1%) is a classification, with no CIF and no competing death ✔.
- STRIDE, full text read: image-pair classification with one label per patient, and no reversals or competing risk ✔.
- Guo & Mirzaei 2026: one label per patient ✔.

Novelty sentence: *"To our knowledge, no published analysis estimates the fixed-window cumulative incidence of contradiction of a first progression call, with competing death, by time since RT, from serial clinical labels."*

**Handoff to C-S:** Beta-distributed bin estimates for B1, the B2 bounds, and the B3 distribution.

---

## 3. Track C (treatment)

### C-R: CDKN2A zero-copy loss and progression (an estimate, not a hypothesis test)

**Cohort (counts ✔ in the feasibility file):**
1. TCGA-GBM, n = 518.
2. IDH-wildtype by IDH1/2 mutation calls: n = 302. 194 patients were not sequenced.
3. Diagnosed in 2005 or later: n = 233.
4. RT and TMZ fields documented: n = 217.
5. GDC ASCAT3 copy number available: **n = 205.**

**Expanded sensitivity cohort:** add the unsequenced patients who are NON-G-CIMP. G-CIMP captures all IDH1-mutant TCGA-GBM cases ✔ (Brennan 2013), so this is a conservative proxy. The expanded n is counted at lock.

**Label:**
- Primary: ASCAT3 gene-level total copy number = 0.
- Sensitivity: ABSOLUTE LiftOver and ASCAT2.
- This is not Track A's assay. That is stated.

**Landmark and outcome:**
- Landmark at 6 months after diagnosis. This is an assumption: TCGA has no RT dates.
- Primary outcome: PFI. Secondary outcome: OS.
- Cox model with age, plus KPS and MGMT where recorded. MGMT uses multiple imputation, and the outcome is in the imputation model.

**Precision (computed before analysis):**
- The minimum detectable HR is **1.51-1.53** for n = 205, assuming an event fraction of 85-90% from the literature (Schoenfeld; 80% power; two-sided α = 0.05).
- A null result is called "inconclusive below 1.52", never "equivalent".

**Primary output: an evidence-weighted HR.**
- A random-effects meta-analysis of the TCGA estimate with Kim 2026 (HR 1.38, 1.05-1.80 ✔), Noack 2024 (reconstructed IPD, HR about 1.5 ✔) and Hsu 2022 (HR 2.19 ✔).
- Report τ² and the prediction interval.
- The posterior HR is what feeds C-S.
- **Novelty is narrow (PARTLY DONE in the log):** the first TCGA estimate with array zero-copy, mutation-defined IDH, a TMZ-era restriction and a landmark, plus a harmonised pooled HR. Kim 2026 is cited as the closest work.

**Dropped:** the CDKN2A × TMZ interaction. It is not estimable here.

### C-S: PsP-aware confirmation policy (decision analysis)

**Model:**
- A Markov model from the first progression call. The latent state is TP or PsP.
- Policies: act now; rescan at 4, 6, 8 or 12 weeks; the RANO 2.0 rule; a CDKN2A-stratified rule.

**Inputs and distributions (fixed):**

| Input | Distribution |
|---|---|
| B1 | Beta(events, non-events) per bin |
| PsP prior (S2) | Beta(51, 124), from Hoosemans ✔ |
| CDKN2A HR | lognormal, from the meta-analytic posterior |
| Harms | a log-spaced grid of the delay-harm / wrong-switch-harm ratio, 0.1 to 10 (no published per-week values exist; logged) |
| Utilities | PFS 0.74 and PD 0.73 (Garside, via PMC3813411 ✔). The difference between these two numbers is too small to inform the decision; that is stated. |

**Biomarker mapping (stated assumption):**
- p_TP(call | marker) = 1 − (1 − p0)^HR. This assumes proportional hazards over the call window.
- Alternative: an odds-ratio form with OR = HR.
- Report both.

**Calibration gate (sanity check only):**
- PsP 29.1% (Hoosemans 51/175) ✔.
- 71% of PsP occurring after 4 months ✔.
- OS 16.6 vs 11.6 months ✔.
- Mixed response 9.1% ✔.
- Balaña: PsP 21.9%, early progression 27.3% ✔.
- Passing these does not validate the harms. That is stated.

**Outputs:**
1. A threshold map of the best policy over (harm ratio × contradiction probability), with the wrong-act cap marked at 10%. The 10% cap is a working value, with alternatives of 5% and 15%.
2. EVPPI using the Strong regression method.
3. The biomarker threshold, with CDKN2A's posterior plotted against it.
4. The value of A's triage (output iv).
5. Agreement across scenario sets S1-S3.

**Compute:**
- Probabilistic sensitivity analysis (PSA) with 10⁵ draws.
- EVSI for a future reversal-rate study, by nested Monte Carlo on HPC.
- The old simulator from 12-04 is retired.

**Prior art:** OPEN. Neighbours:
- Ji 2021 ✔ and HK-GBM 603P ✔: schedules built from PFS, with no PsP.
- Baguet 2019: a FET-PET decision tree.

Novelty sentence: *"No decision-analytic or value-of-information model with PsP as a latent state comparing act-now, fixed rescan and RANO 2.0 confirmation was found."*

---

## 4. What "solved" means

| Part | Deliverable | Still a result if... |
|---|---|---|
| **B (headline)** | A fixed-window, competing-risk contradiction CIF for first progression calls, by time since RT, on an open cohort | the history model ties the rules |
| **C-S (headline)** | A threshold map, an EVPPI ranking and a biomarker threshold | the policy is "it depends": the map then shows exactly *on what* it depends, and EVPPI shows what to measure next |
| C-R | An evidence-weighted CDKN2A HR plus a harmonised TCGA estimate | TCGA alone is inconclusive below an HR of 1.52 |
| A-C | A test of whether RNA-estimated CDKN2A carries the same prognostic information as DNA | it does not: A's value then stays DNA triage only |
| Integration | One modular policy analysis built on A, B and C | CDKN2A falls below the threshold, which is then a quantified "no", and A's value is the remaining triage benefit |

## 5. Still to do before lock (no outcome access needed)
- Count, from dates only, the IDH-negative patients with a call.
- Count the eligible n for the TCGA RNA-seq primary IDH-wildtype group, and for the expanded G-CIMP cohort.
- Commit this plan, then tag it.
