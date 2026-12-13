# Integration-first plan for Tracks A, B, C — v2 (2026-12-12, Claude)

This replaces `paper/integration_plan_DRAFT_2026-12-12.md`.

How it was built:
- 9 literature/data reader reports.
- 4 checks of draft v1: Burdenko data, prior art, on-disk data, and a hostile senior review.

Literature numbers marked ✔ were checked against the source. Numbers marked [verify] were not.

Exposure note: on 2026-12-12 a verification agent counted the Burdenko label sequences: totals, reversals, deaths. No model was fit and no outcome statistic was computed. Every Track B analysis rule below is fixed now, before any modelling. This note must stay in every later report.

---

## 0. Integration goal

> **In IDH-wildtype GBM after chemoradiation:**
> **(i)** How often is a first "progression" call later contradicted, as a function of time since radiotherapy, with death as a competing event?
> **(ii)** Which confirmation policy keeps wrong "act now" decisions below a set rate, at the lowest cost in scans and treatment delay?
> **(iii)** How large must any biomarker's effect be to change that policy? Does CDKN2A homozygous deletion reach that size, whether measured by DNA or estimated from RNA by Track A?

Why this form:
- The hostile review showed CDKN2A has no known biological link to pseudoprogression. So CDKN2A is tested against a **pre-set decision threshold**, not assumed to matter.
- Each part is a usable result on its own, even if CDKN2A turns out not to matter.

The chain:
- **B → C:** B measures the reversal curve, which feeds C's decision model.
- **A → C:** A supplies the CDKN2A probability for patients without DNA results. C measures the CDKN2A effect on DNA-labelled patients.
- **C:** C places that effect against the decision threshold.

No track needs the same patients as another. **Transportability assumption, stated:** Burdenko (Russia, 2014-2020) and TCGA (USA, mostly pre-2014) differ in era, population and IDH testing. The decision model treats their quantities as exchangeable within stated uncertainty ranges, and a sensitivity analysis widens those ranges.

---

## 1. Track A (fixed by the user; in progress with Codex)

**Question:** can bulk RNA flag primary GBM specimens to send for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**Handoff to the integration:**
1. Per-specimen calibrated p(zero-copy | RNA).
2. Locked operating characteristics with confidence intervals: sensitivity, specificity, PPV, and DNA tests saved at fixed workload.
3. A frozen scoring script.

**Use limit:** C uses A's output only in a measurement-error **sensitivity analysis**, never in its primary analysis. A's output must never be scored on the same patients C uses for its outcome analysis.

**Sealed data rule:** Track A's confirmatory cohort is CPTAC PDC000446 (75 cases). Tracks B and C must never touch it.

**Prior-art note:** no RNA-seq classifier for CDKN2A homozygous deletion (HD) was found, but p16/MTAP IHC and methylation-array CN are close surrogates (Bern: MTAP IHC 100% / 97%). A's write-up must say that RNA triage only helps where the specimen has RNA and no DNA, array or IHC result.

---

## 2. Track B (progression): reliability of progression calls over time

### Question
After chemoradiation, what is the probability that a first "progression" call is later contradicted, as a function of weeks since RT end? Death counts as a competing event.

Does a model that uses the call history beat these simpler rules at predicting which calls hold?
- face value;
- the RANO 2.0 confirmation rule;
- the mRANO rule;
- an MGMT-based prior.

### Data
- Burdenko-GBM-Progression clinical table, `data/external/burdenko_clinical.csv`.
  - 180 patients, CC BY 4.0, open, on disk ✔.
- v1 uses labels and dates only. The images need NIH controlled access through a faculty-level applicant.
- Inventory (design-level, 2026-12-12):
  - 96 patients have at least 1 progression label.
  - 40 of those have a later non-progression label.
  - 33 have pseudoprogression (PsP) labels.
  - 78 have a death date.
  - RT start and end dates exist for 178 patients.

### Estimands (none of them called "truth")
1. **Call-reversal curve:** P(a later label contradicts the call | first progression call at week t after RT). This is descriptive, so it has no circularity.
2. **Bounded PsP rate:**
   - Lower bound: calls explicitly labelled "pseudo progression", or reversals with no further progression.
   - Upper bound: all reversals.
   - The dataset has no therapy-change column, so the bounds stay wide. That is stated.
3. **Confirmation delay:** the time from a first call to a confirming call, per policy.

### Model
- A multistate model with time since RT end as the clock.
- States: no-call → called-progression → {confirmed, reverted, death}.
- Death is an absorbing competing state.
- Covariates: MGMT (85 missing; this needs a missing-data rule), age, IDH (66 missing; IDH-negative only as a sensitivity analysis).
- **Visit timing:** do a sensitivity analysis restricted to protocol-window scans. The protocol windows are about 3 weeks and 2-3 months after RT end.

### Baselines
- Face value.
- RANO 2.0 confirmation within 12 weeks of RT.
- mRANO.
- MGMT-prior rule (Balaña 2017 [verify]).

### Prior art (must be cited and compared)
All 3 of these are image classifiers at a single scan or short sequence. None models call histories, reversals and confirmation delay from labels.
- Guo & Mirzaei, Cancers 2026;18:36 (11 deep-learning models, per timepoint, on Burdenko) ✔.
- Gomaa, Sci Rep 2025 (59 Burdenko patients, AUC 0.75) ✔.
- STRIDE 2026 preprint (longitudinal images, macro AUC 0.816) [verify].

### Pre-lock items (before any model is fit)
- A power and precision check: number of first calls per 4-week window, and the CI half-width for the reversal curve.
- Exact label mapping, including the compound labels. Prefer the first-named label; test the other choice as a sensitivity analysis.
- Evaluation design. There is no external set with the same labels: RHUH excludes PsP, so it cannot test this. So use:
  - repeated patient-level cross-validation;
  - the bootstrap .632+;
  - a calibration curve.
  Label the result "internal validation only".

### Handoff to C
- The reversal curve with CIs.
- The bounded PsP rate.
- The confirmation-delay distribution for each policy.

### Weak points
- Clinic labels have no documented criteria.
- There is no therapy-change column.
- n is about 96 events.
- It is one center.

---

## 3. Track C (treatment)

### C-R: CDKN2A deletion and outcome under standard therapy, with one harmonized definition

**Question:** in IDH-wildtype GBM treated with standard RT + TMZ, is CDKN2A whole-gene zero-copy loss prognostic beyond a pre-set equivalence margin? The smallest effect of interest is HR 1.25. Does it modify TMZ benefit? The interaction test is exploratory and has low power.

**Data:**
- **TCGA-GBM clinical file**, on disk: 518 patients; IDH-wildtype proxy = NON G-CIMP, 459; TMZ flag; OS and PFI.
- **CDKN2A copy number from the GDC AscatNGS gene-level absolute workflow.** This is open access, not on disk, and is **the same label definition as Track A** ✔.
- **GLASS full copy-number profile** (cBioPortal) for time to first recurrence. This is secondary: GLASS only includes patients who had a second surgery, which is a selection bias, and that is stated.
- **CGGA** has no measured CDKN2A copy number. It may be used only as a sensitivity analysis with Track A's soft label, and only if Track A has never been fit on CGGA.

**Bias control:**
- A landmark at the end of RT, about 3 months, so the population matches B's clock.
- Treatment flags are post-baseline, so no naive "TMZ yes/no" hazard ratio is allowed.
- Covariates: age, KPS (where available), MGMT (where available).

**Benchmarks:**
- Noack 2024 IPD meta-analysis: about 212 IDH-wt GBM, HR about 1.5-1.6 ✔. It was reconstructed from published Kaplan-Meier curves.
- Hsu 2022: HR 2.19 ✔.
- Ma 2020: HR 1.57 ✔.
- Japan 2021: HR 1.73; null in TCGA ✔.

**Weak points:**
- TCGA is the cohort that was null in the Japan paper, so this is partly a re-analysis with a better label.
- G-CIMP is only a proxy for IDH status.
- Era: pre-2014.

**Handoff:** the CDKN2A hazard ratio (or equivalence bound) on progression and survival from the RT-end landmark, with its CI.

### C-S: decision model (calibrated, transparent)

**Model:**
- A Markov / decision model. Each patient has one first progression call, then follows a policy.
- Policies:
  - act now;
  - rescan at k = 4, 6, 8 or 12 weeks;
  - RANO 2.0 confirmation;
  - a biomarker-stratified rule.
- Inputs, measured:
  - B's reversal curve and delay distribution;
  - C-R's CDKN2A hazard ratio.
- Inputs, taken from the literature:
  - harm of untreated true progression per week of delay;
  - harm of wrongly stopping or switching a PsP patient;
  - scan cost.
  - These are declared weak points and are varied over their full range.

**Calibration gate before any policy result.** The model must reproduce these numbers ✔:
- PsP about 27-29% of new enhancement (Hoosemans 2025: 51/175; Cancers 2023: 48/175);
- about 71% of PsP occurring after 4 months;
- OS 16.6 months for PsP vs 11.6 months for true progression.

If calibration fails, the model must be fixed first.

**Outputs:**
1. The best confirmation interval, and the wrong-act rate per policy.
2. **EVPPI ranking** (expected value of partial perfect information): which input is most worth measuring next.
3. **Threshold analysis:** the smallest biomarker hazard ratio that changes the best policy.
4. **Where CDKN2A falls** against that threshold, using C-R's estimate.
5. **The value of Track A's triage:** the expected value of RNA triage vs DNA testing for everyone vs no testing, in the population that has RNA but no DNA.

**Compute:**
- A probabilistic sensitivity analysis plus nested Monte Carlo for EVPPI and EVSI.
- The HPC budget is the right tool for this. EVSI by nested Monte Carlo is expensive.
- The old 2026-12-04 controller simulator is **retired**, not patched.

**Prior art:**
- HK-GBM (ESMO Asia 2023) optimized MRI schedules from a PFS model without modelling PsP [verify the primary abstract].
- No PsP-aware act / rescan decision model was found.
- No value-of-information study for CDKN2A was found.
- Use the wording "PsP-aware decision policy", not "first optimized schedule".

---

## 4. What counts as solved (honest, and achievable whatever the outcome)

| Track | Solved means | Positive even if... |
|---|---|---|
| A | Locked triage result on sealed CPTAC confirmatory data | (Codex handles this) |
| B | A time-resolved, competing-risk reversal curve on an open cohort, plus a history model compared against 4 rules | the history model ties the rules: the curve itself is the first such estimate |
| C-R | A CDKN2A hazard ratio with one definition, outside or inside the ±1.25 margin | it is null: equivalence settles the conflicting literature |
| C-S | A calibrated policy, an EVPPI map, and a biomarker threshold | CDKN2A falls below the threshold: the threshold tells any future biomarker what size it must reach |
| Integration | A + B + C combined into one decision result, with A's value of information stated | A's value is small: that gives the size of the DNA-missing population where it matters |

## 5. Rules
- **7 gates per track before scoring:** a real problem; full prior art; the truth definition; n and power; baselines first; a fixed split; a pushed lock.
- **Untouchable sealed data:** CPTAC PDC000446. All spent Track B cohorts. Any Track A model output on C's outcome patients.
- **Honesty:** never fabricate; every number cites an output file; the weakest point sits next to each result.

## 6. Open items before lock
1. Read the HK-GBM abstract, and search for the unidentified molecular-subtype MRI schedule paper.
2. Check the STRIDE preprint.
3. Get Balaña 2017 MGMT-PsP numbers from the primary source.
4. Get literature values for delay harm and wrong-switch harm, with sources.
5. Download the GDC AscatNGS CDKN2A copy-number data for TCGA-GBM. Verify there is no case overlap with CPTAC.
6. Write the B power / precision check.
