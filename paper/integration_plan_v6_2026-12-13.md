# Integration plan, Tracks A, B, C: v6 (2026-12-13)

Replaces v5. **The integration goal changed.** Three fresh skeptics scored the v5 "rescan decision" goal at 4/10 for chain logic. The main reason: Track A had no real role in it, because CDKN2A barely moves a rescan decision. v6 uses a goal where every track decides an input.

Status: DRAFT for scored review. No model has been fit and no outcome statistic has been computed.

**Evidence files**
- `output/integration_feasibility_2026-12-12.json` and `output/integration_feasibility_v2_2026-12-12.json` (plus their `.md` files). IDs and covariates only.
- `paper/integration_priorart_log_2026-12-12.md`: rounds 1-3, every query logged.
- `paper/integration_citation_check_2026-12-13.md`: a primary-source check of 14 citations.
- **✔ = VERIFIED in the citation-check file.** Anything without ✔ is used only as a sensitivity range, never as a point input.

**Exposure record (frozen).** On 2026-12-12 a Burdenko label inventory counted patient-level totals:
- 756 labels;
- 96 patients with ≥1 progression label;
- 40 of those with a later non-progression label;
- 33 with pseudoprogression;
- 78 death dates.

So the crude contradiction proportion (40/96 ≈ 0.42) is **already known**. **B1 and B2 are both partly exposed.** No time-resolved or covariate-level statistic was computed. All B analysis code is frozen and committed before any further look. Tag: `integration-prereg-v6`.

**The 7 gates (every track):**
1. A real problem, with named users.
2. Full prior-art search, logged.
3. A truth or estimand with one meaning.
4. n and power/precision before analysis.
5. Baselines first.
6. Fixed split or validation.
7. Pushed lock before scoring.

---

## 0. Integration goal: design of a CDKN2A-selected GBM trial

> **For a glioblastoma trial that enrolls only patients whose tumors have CDKN2A/B zero-copy loss (for example CDK4/6 or MTAP-pathway drugs), which screening strategy and which progression-confirmation rule reach a reliable PFS answer with the fewest screened patients, the lowest cost and time, and the smallest endpoint bias?**

**Named users:** trial designers and sponsors of biomarker-selected GBM trials. Concrete cases:

| Trial | Relevance |
|---|---|
| INSIGhT (Rahman, JCO 2023) ✔ | Abemaciclib arm: PFS HR 0.72 (0.49-1.06) with no OS benefit. A PFS signal that did not carry over to OS. |
| NCT04074785 ✔ | Abemaciclib + bevacizumab in CDKN2A/B-loss GBM. TERMINATED, enrollment 10. |
| NCT06810544 (TNG456) | GBM cohort assessed by RANO 2.0. Unverified, used for context only. |

**Why each track is necessary (the chain):**

| Track | What it decides in the trial | Without it |
|---|---|---|
| **A** | Screening arm "RNA triage then DNA confirmation". It is compared against DNA-for-all, IHC (MTAP or p16) then DNA, and IHC alone. | The RNA arm does not exist. A's value is measured directly as screened patients, cost and days saved, or as zero if IHC dominates. |
| **B** | The progression-call error process: how often a first progression call is later contradicted, by time since RT. | The endpoint-error inputs come from the literature alone. |
| **C-R** | The control-arm progression hazard in CDKN2A-deleted patients (prognostic PFS HR). This sets the events and trial duration. | The trial is sized as if deleted patients progress like everyone else. |
| **C-S** | A calibrated trial simulation on HPC. It combines A, B and C-R and reports the best (screening × confirmation) design. | There is no integration. |

No patient appears in all tracks. The integration is a **simulation-based trial-design study with transported inputs**, not a patient-level analysis. Every cross-source link is stated as an assumption.

---

## 1. Track A (fixed by the user; run by Codex)

**Question:** can bulk RNA prioritize primary GBM specimens for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**Handoffs to C-S:**
- locked sensitivity and specificity at the operating point, with CIs;
- the fraction of specimens sent to DNA;
- turnaround.

**Competing surrogate, stated honestly:** MTAP IHC. Its sensitivity for CDKN2A deletion is reported as about 89% and specificity about 100% in IDH-wt GBM. This is unverified and enters only as a sensitivity range. In the simulation, the IHC → DNA arm is the bar that A must beat. **If IHC dominates, A's reported value is "only where IHC is unavailable".**

**A-C exploratory check on shared patients:**
- Population: strict TCGA cohort with primary-tumor RNA, n = 108 (feasibility v2).
- A's frozen RNA probability vs the ASCAT3 label: agreement (AUC, calibration) and prognostic Harrell C.
- This is the only patient-level A-to-C link.
- It is labeled exploratory: the minimum detectable HR is about 1.87.
- A is never refit on TCGA. CPTAC PDC000446 is never touched by B or C. TCGA/CPTAC ID overlap: 0/205.

---

## 2. Track B (progression): contradiction of first progression calls

**Data:** Burdenko clinical CSV (CC BY 4.0, on disk), labels and dates only.
- Primary population: the 178 patients with an RT end date.
- Sensitivity population: IDH-negative, n = 100.

**B1:** the Aalen-Johansen cumulative incidence of a contradicting label within 12 weeks of each patient's first progression call.
- Stratified by call time: <12, 12-26, >26 weeks after RT end. Strata with fewer than 20 calls merge into the next later stratum.
- Death is a competing event. Patients are censored at their last scan.
- Visit weighting:
  - inverse-intensity weights from an Andersen-Gill model (predictors: time since RT, previous label);
  - weights truncated at the 1st and 99th percentiles;
  - if the effective sample size falls below 50% of n, the unweighted estimate is primary.
- Estimand: "under the observed Burdenko visit process". It is stated that this is not a fixed-schedule quantity.

**B2:** bounded PsP fraction.
- Lower bound: explicit PsP labels plus reversals not followed by progression.
- Upper bound: all reversals.

**Role in C-S (fixed now):** the expected precision is ±0.17-0.20 per stratum, so **B is a calibration and sensitivity input, not the primary source**. The primary PsP and contradiction inputs come from the verified literature (section 3). B1 must fall inside the simulation's implied contradiction range. If it does not, that is reported as a calibration finding.

**Secondary analysis:**
- A call-history model with at most 3 predictors.
- Compared against face value, RANO 2.0 confirmation, mRANO, and an MGMT rule.
- Validation: repeated cross-validation, and calibration scored against the clinic's later labels.
- Internal validation only.

**Prior art:** none found in 13 logged queries. Closest:
- Hoosemans 2025 ✔: mixed response 9.1%, a classification only.
- Radbruch 2015 ✔: interval counts only.
- STRIDE: an image classifier.

---

## 3. Track C (treatment)

### C-R: prognostic PFS hazard ratio of CDKN2A zero-copy loss (control-arm input)

**Data:**
- Strict TCGA cohort, **n = 143**: IDH-wt by IDH1/2 calls, diagnosis in 2005 or later, RT = TRUE, TMZ = TRUE, ASCAT3 available.
- Sensitivity cohort: n = 187, which adds unsequenced non-G-CIMP cases.
- Label: ASCAT3 total copy number = 0. Sensitivity: ABSOLUTE and ASCAT2.
- Landmark: 3 months from diagnosis. This is an assumption, because TCGA has no RT dates. The log's earlier 6-month note is superseded: a later landmark loses the early progressors (median PFS 6.9 months ✔ Stupp). The choice was made from published PFS shapes, not from our data.
- Primary outcome: PFI. Covariates: age, plus KPS and MGMT where present. MGMT is filled by multiple imputation, with the outcome in the imputation model.

**Precision (planning):** about 107 events, so the minimum detectable HR is 1.72. **TCGA alone is expected to be inconclusive.**

**Pooled PFS HR (PFS-only, no double counting):**
- Studies:
  - Kim 2026 ASAN: PFS HR 1.40 (1.05-1.85) ✔;
  - Ma 2020: PFS HR 1.57 (1.04-2.36) ✔;
  - TCGA (new).
- Bayesian random effects with a half-normal(0, 0.5) prior on τ. Also run half-normal(0, 0.25) and (0, 1) as τ-prior sensitivity. The posterior predictive is reported.
- Excluded with reasons: Hsu 2022 (OS only ✔) and Noack 2024 (OS only, reconstructed IPD that includes Hsu ✔).
- Role: an input, a "harmonized PFS HR", not a novelty claim.

### C-S: calibrated simulation of a CDKN2A-selected trial (HPC)

**Generative model (explicit):**

1. **Screening.**
   - Patients are IDH-wt GBM after chemoradiation.
   - True CDKN2A status ~ Bernoulli(prevalence). Primary prevalence comes from the TCGA ASCAT3 zero-copy fraction (label counts only, computed at lock). Sensitivity range: 40-56%, unverified.
   - Screening arms:
     - (a) DNA-all;
     - (b) IHC → DNA;
     - (c) **RNA (Track A) → DNA**;
     - (d) IHC only.
   - Each arm has sensitivity, specificity, cost and turnaround. A's values come from the Track A lock. IHC values are a sensitivity range. Cost and turnaround use scenario grids, because GBM-specific values were not found (log, round 3).
   - Screen failure is a scenario input. NCI-MATCH: 93% of specimens were profiled successfully (unverified, used as a range).

2. **True disease course in enrolled patients.**
   - Control-arm progression hazard from RT end. The baseline is calibrated to Stupp PFS (6.9 months) ✔ and multiplied by C-R's pooled HR for CDKN2A-deleted patients.
   - Treatment effect HR scenarios: 0.6, 0.7, 0.8.
   - False-positive enrollees, who are not truly deleted, get treatment HR = 1. Screening specificity therefore dilutes the effect.

3. **Pseudoprogression onset.** A latent onset hazard from RT end. Its parameters are **fitted as binomial observations of the model-implied proportions**, not plugged in:
   - Radbruch: PsP among patients with ≥25% enhancement increase. 6/45 at 1 month, 2/17 at 4 months, 1/9 at 7 months, 0/8 at 10 months ✔.
   - Hoosemans: 51/175 among new enhancement ✔.
   - Balaña: PsP 21.9% and early progression 27.3% of 256 ✔.
   - MGMT modifies PsP onset, fitted to Brandes: 21/23 vs 11/27 among patients with enlargement ✔. The conditioning on enhancement is matched in the likelihood, so there is no double conditioning.
   - Calibration uses approximate Bayesian computation (or a direct likelihood).
   - B1 and B2 are used as a held-out calibration check.

4. **Assessment process.**
   - Scans every 8 weeks.
   - A PsP event is called progression unless the confirmation rule catches it.
   - Rules:
     - (i) face value;
     - (ii) RANO 2.0 confirmation within 12 weeks of RT ✔ (a consensus rule);
     - (iii) confirmation at any time.
   - Local vs central discordance is a sensitivity range (CABARET, cediranib; unverified).

5. **Analysis per simulated trial:** log-rank test, plus the observed PFS HR versus the true HR.

**Outputs (per screening arm × confirmation rule × treatment HR):**
- power;
- bias in the PFS HR;
- patients screened;
- total cost;
- time to final analysis.

**Best design:** minimize cost and time, subject to power ≥ 80% and absolute bias in log(HR) ≤ 0.05. The 0.05 bias threshold is a working value, with 0.025 and 0.10 as sensitivity values.

**Plus:**
- EVPPI (Strong method) over all inputs, to show which input most changes the best design and is therefore worth measuring next.
- The value of A: the difference in cost and time between arm (c) and the best arm without A.

**Calibration gate:** before any design result, the simulated control arm must reproduce:
- Stupp PFS median 6.9 months ✔;
- the PsP proportions above ✔;
- Hoosemans 9.1% mixed response ✔.

Matching these does not validate the cost inputs. This is stated.

**Compute:** about 10⁴ simulated trials per cell × a design grid × a probabilistic sensitivity analysis on Tufts HPC. This is the right use of the HPC budget.

**Bug retirement:** the old 12-04 controller simulator is retired.

**Prior art** (log round 3): the integrated design is OPEN, not found in 20 logged queries. Closest work, all cited:
- Polley/Korn/Freidlin 2019: enrichment efficiency.
- BioPET/BioPETsurv: screening-cost simulation.
- INSIGhT ✔.
- Youssef 2023 / RANO 2.0 ✔: confirmation and surrogacy.
- AVAglio PsP analysis.

No found study combines a two-stage molecular screen with progression-call misclassification in a GBM trial simulation.

---

## 4. What "solved" means

| Part | Deliverable | Still a result if... |
|---|---|---|
| **C-S (headline)** | The best screening × confirmation design for a CDKN2A-selected GBM trial, with power, bias, cost and time, plus an EVPPI ranking | No arm dominates. The map then shows the trade-off, and EVPPI names what to measure. |
| A | The value of RNA triage in screened patients, cost and days, against an IHC benchmark | IHC dominates, so A's value is confined to settings without IHC. |
| B | The first fixed-window competing-risk contradiction curve for first progression calls, on an open cohort, plus a calibration check of C-S | CIs are wide. It is reported as a first estimate and a calibration check. |
| C-R | A harmonized TCGA PFS estimate plus a pooled PFS HR | TCGA alone is inconclusive, as expected. |
| Integration | One trial-design answer that needs A, B and C-R | — |

## 5. Primary choices, fixed now (everything else is sensitivity)

| Choice | Value |
|---|---|
| Literature PsP inputs | primary (B is a check) |
| Contradiction window | 12 weeks |
| Burdenko cohort | all-patient (178) |
| TCGA cohort | strict (143) |
| Landmark | 3 months |
| CDKN2A label | ASCAT3 |
| Pooled PFS HR | Kim + Ma + TCGA |
| Scan interval | 8 weeks |
| Power | ≥ 80% |
| Bias in log(HR) | ≤ 0.05 |
| Treatment HR | 0.7 |
| Visit weighting | unweighted if ESS < 50% |

## 6. Before tagging
1. Commit.
2. Compute the TCGA ASCAT3 zero-copy prevalence (label only, no outcome) and record it.
3. Tag.
