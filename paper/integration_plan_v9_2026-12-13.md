# Integration plan v9 (2026-12-13): questions for A, B, C and the integration. FIXES v9 at the end override earlier text.

This version replaces v7. It adds the real Track A handoff from Codex:
- `output/trackA_handoff_2026-12-13.json` and `paper/trackA_HANDOFF_2026-12-13.md`, on branch codex/a23, pushed at 631ff49.
- `paper/trackA_clinical_hook_2026-12-13.md`.

Other evidence files:
- feasibility v1 and v2 (`output/integration_feasibility_*.json`);
- the prior-art log (`paper/integration_priorart_log_2026-12-12.md`);
- the citation check (`paper/integration_citation_check_2026-12-13.md`).

A ✔ means the claim is VERIFIED in the citation check or the handoff file.

Status: DRAFT for scored review. No outcome data have been opened for B or C.

**Exposure record.** A Burdenko label inventory has already been done. The crude rate of contradicted progression calls, 40/96 ≈ 0.42, is known, so B1 and B2 are partly exposed. Nothing else has been opened.

**Lock.** The plan, the B and C code, and the input hashes are committed under the tag `integration-prereg-v8` before any B or C analysis.

---

## THE INTEGRATION QUESTION (built first; A, B and C are derived from it)

> **When a CDKN2A/B-deleted glioblastoma study or trial borrows patients from historical cohorts that have RNA but no DNA (for external controls or retrospective comparison), how large is the bias in the progression hazard ratio, and which choices keep it within tolerance? The choices are: how CDKN2A status is assigned (none / RNA triage / expression threshold), and which progression-confirmation rule is used.**

**Why this is a real setting.**
- Genome Medicine 2023 (doi 10.1186/s13073-023-01165-8) used copy-number estimates made from RNA for primary GBM specimens that had no documented DNA sequencing ✔ (clinical-hook file).
- The INSIGhT 2026 reanalysis used 1,144 external controls matched without CDKN2A status ✔.
- Large RNA-only GBM sets exist without CDKN2A DNA calls. Example: CGGA RNA-seq. Its 286 WES samples have unknown overlap with the RNA samples ✔(p).
- External controls for GBM have published methods (Ventz 2019 ✔).

**Honest scope.**
- This is a **simulation-based methods and design study with transported inputs**. It is not a clinical-practice claim.
- The setting is **newly diagnosed GBM after chemoradiation**, which matches INSIGhT and the pseudoprogression (PsP) data.
- Recurrent-GBM trials are out of scope. This is stated.

**Pre-declared reportable outcomes.**
1. CDKN2A matching matters, and RNA triage fixes most of the bias. Then A has value.
2. CDKN2A matching does not matter for realistic HRs. Then trialists can skip it, and A has value only where the HR is larger.
3. Endpoint bias dominates. Then the confirmation rule matters more than biomarker matching.

All three are findings.

**Analytic check before any simulation (fixed now).**
- Contamination bias is approximately c × log(HR_CDKN2A), where c is the fraction of non-deleted controls among those selected.
- Plug in A's real numbers ✔ at a prevalence of about 50%:
  - with **no matching**, c = 0.5;
  - with **RNA triage**, c = 1 − PPV = 0.216.
- At HR_CDKN2A = 1.5 (log 0.405):
  - no matching gives bias ≈ 0.20;
  - RNA triage gives bias ≈ 0.09;
  - the tolerance is 0.05.
- So A cuts the bias by more than half. Neither choice alone meets the tolerance. **A can matter.**
- The simulation then tests this approximation, including the non-proportional hazards caused by mixing two hazards.

---

## TRACK A: DONE (handoff received)

**Question (fixed):** can bulk RNA prioritize primary GBM specimens for DNA confirmation of whole-gene CDKN2A zero-copy loss?

**Result** (CPTAC confirmatory set, locked, spent ✔):

| Measure | Value |
|---|---|
| Sensitivity | 29/30 (96.7%, 82.8–99.9) |
| Specificity | 24/32 (75.0%, 56.6–88.5) |
| PPV | 29/37 (78.4%) |
| NPV | 24/25 (96.0%) |
| Sent to DNA | 45/75; 40% deferred |
| Calibration slope | 0.413 (probabilities too high; **use the decision, not the probability**) |
| Incremental superiority over comparators | FAILED |
| Frozen scorer | `src/trackA_cdkn2a_score.py` @ 3eb67a2 (GDC STAR Counts, GENCODE v36) |
| DNA truth | same-specimen CPTAC AscatNGS WGS, all zero copy-number values |

**Handoff to C-S:** Beta distributions for sensitivity and specificity, from the counts above.

**Weak points:**
- About 62 labelled specimens, so the CIs are wide.
- RNA-seq only. Transport to microarray cohorts is **not** tested, so microarray cohorts are out of scope for the A arm.
- Not better than simpler comparators. That is stated.

**One transport check (by Claude, not Codex):**
- Run the frozen scorer on the strict TCGA cohort with primary-tumour STAR RNA (n = 108).
- Compare against the ASCAT3 label: agreement and calibration.
- No refitting.
- This is the only measure of A outside CPTAC.

---

## TRACK B QUESTION (progression)

> **B: After chemoradiation in GBM, what fraction of first "progression" calls are contradicted by a later label within 12 weeks, and how does that fraction change with time since radiotherapy, with death as a competing event?**

**Role in the integration.** B sets the endpoint-error term. Historical cohorts called progression without the RANO 2.0 confirmation rule. B measures how often such calls are later contradicted.

**Data:** Burdenko clinical CSV (CC BY 4.0 ✔, on disk), labels and dates only.
- **Primary population: IDH-negative with RT end date and ≥1 follow-up, n = 100** ✔. This matches the IDH-wildtype integration population.
- Sensitivity population: all 175 patients with follow-up.

**Estimand B1.**
- Aalen-Johansen cumulative incidence of a contradicting later clinic label within 12 weeks of the first progression call.
- Death is competing. Patients are censored at their last scan.
- The estimand is defined "under the observed Burdenko visit process".
- The reference is the clinic's later label, not truth. That is stated.

**Strata.** Fixed now, with **no data-dependent merging**: two strata, call ≤12 weeks vs >12 weeks after RT end. Every stratum is reported.
- 12 weeks matches the RANO 2.0 window ✔. RANO 2.0 is a consensus rule, and PsP after 12 weeks exists (Radbruch ✔).

**Visit weighting.** Unweighted analysis is primary. Inverse-intensity weighting is a sensitivity analysis, because its visit model would condition on labels.

**B2.** Bounds on the PsP fraction:
- lower bound: explicit PsP labels, plus reversals never followed by progression;
- upper bound: all reversals.

**Precision.** About 50–55 calls in the primary population (planning estimate), giving 95% CI half-widths of about ±0.2 per stratum. Stated as a limit.

**Decision rule (fixed).** C-S uses the literature PsP model (L) as primary. If B1's 95% CI lies entirely outside L's 95% predictive range, LB (literature + B) becomes primary.

**Prior art:** not found in 13 logged queries. Closest:
- Hoosemans 2025 ✔ — classification only;
- Radbruch 2015 ✔;
- STRIDE — image classifier.

**Deliverable:** the first fixed-window competing-risk contradiction CIF for first progression calls on an open cohort.

---

## TRACK C QUESTIONS (treatment)

> **C-R: In IDH-wildtype GBM treated with radiotherapy plus temozolomide, how much faster do tumours with CDKN2A zero-copy loss progress (PFS hazard ratio), combining a new harmonized TCGA estimate with published PFS estimates?**

**Role in the integration.** HR_CDKN2A sets how much each misclassified control shifts the result.

**Data:**
- Strict TCGA cohort, n = 143 ✔: IDH-wt by IDH1/2 calls, diagnosed ≥2005, RT = TRUE, TMZ = TRUE, ASCAT3 available.
- Label: ASCAT3 total copy number = 0.
- Landmark: 3 months from diagnosis. This is an assumption, because TCGA has no RT dates.
- Outcome: PFI. PFI is not RANO PFS; that is stated.

**Precision.** Minimum detectable HR ≈ 1.72. TCGA alone is expected to be inconclusive; that is stated.

**Pooling.**
- Studies: Kim 2026, ASAN cohort only, PFS HR 1.40 (1.05–1.85) ✔(p); Ma 2020, PFS HR 1.57 (1.04–2.36), NGS subset 150/367 ✔; TCGA.
- Model: Bayesian random effects, τ ~ HN(0, 0.5), with sensitivity priors 0.25 and 1.
- Selection sensitivity: Kim's external cohorts were null, so also run a prior centred on HR 1.1–1.2.
- **In C-S, HR_CDKN2A is also a scenario grid (1.0, 1.2, 1.4, 1.6)**, so the result never rests on one pooled number.

> **C-S: In a simulated CDKN2A-selected, newly diagnosed GBM study with historical RNA-only controls, what are the bias, type I error, power and CI coverage for each (CDKN2A-assignment method × confirmation rule), and which inputs matter most (EVPPI)?**

### Generative model

**1. Trial arm.**
- Patients have CDKN2A deletion confirmed by DNA.
- Progression hazard: λ0(t) × HR_CDKN2A.
- Treatment HR: 1.0 / 0.8 / 0.7.
- Optional drug effect on PsP: HR_PsP 0.5–1.5.

**2. Historical controls.**
- True prevalence π is the TCGA zero-copy fraction (label count, taken at lock).
- Controls are selected by one of three methods: (i) none, (ii) A's decision, using Beta(sens) and Beta(spec), (iii) a naive CDKN2A expression threshold.
- The resulting hazard is a mixture, written explicitly:
  h(t) = [w·S_d(t)·h_d(t) + (1−w)·S_n(t)·h_n(t)] / [w·S_d(t) + (1−w)·S_n(t)].
- Controls are assessed with no confirmation rule.

**3. Baseline λ0.** Calibrated to Stupp PFS 6.9 months ✔. This uses modified WHO criteria with PsP included, which matches how historical controls were assessed.

**4. PsP onset hazard.**
- Fitted with a separate conditional likelihood for each source:
  - Radbruch: 6/45, 2/17, 1/9, 0/8 per month ✔;
  - Hoosemans: 51/175, with the denominator as given in the citation check ✔;
  - Balaña: 56/256 and 70/256 ✔;
  - Brandes: MGMT 21/23 vs 11/27 among patients with enlargement ✔.
- A between-study random effect is included.
- Posterior predictive fit is reported for each source.

**5. Trial assessment.**
- Scans every 8 weeks.
- Three rules: face value; RANO 2.0 confirmation ✔; confirmation at any time.

**6. Analysis.** Cox HR (primary). RMST difference (secondary, robust to non-proportional hazards).

### Outputs
- Bias in log HR, type I error, power and coverage for each cell.
- Monte Carlo standard error target: ≤0.005 for bias and ≤0.005 for type I error, which needs about 10⁴ trials per cell.

### Design rule
- Requirements: |bias| ≤ 0.05 and type I error ≤ 0.10. Then maximise power.
- Sensitivity tolerances: 0.025 and 0.10.

### EVPPI
- Strong regression method.
- Net benefit = −|bias|, the primary single-unit metric.
- Type I error is reported as a separate constraint, not mixed into the net benefit.
- **A's value** = the bias reduction of method (ii) vs method (i), in log-HR units, with credible intervals.

### Calibration gate
Checks on items that were **not fitted**:
- Hoosemans mixed response, 9.1% ✔;
- Stupp OS, 14.6 months ✔;
- B1, but only when L is primary.

### Compute
- Tufts HPC.
- The old simulator is retired.

### Prior art
- **Not found** in about 22 logged queries: selecting external controls by an RNA-inferred biomarker, and joint simulation of biomarker misclassification, prognosis and progression-call error in GBM.
- **Closest prior work:** Ventz 2019 ✔; INSIGhT 2026 ✔; Polley/Korn/Freidlin 2019; BioPET; Youssef 2023 ✔.
- **Search limits:** no Embase or Scopus search.
- **Searches to run before the lock:**
  - real-world PFS measurement error with external controls (Flatiron-type rwPFS papers);
  - the SNO external-control review, PMC8893120;
  - arXiv 2408.13409.

---

## HOW EACH TRACK FEEDS THE INTEGRATION

| Bias term | Set by | Measured input |
|---|---|---|
| Control contamination c | **A** | sens 96.7%, spec 75.0% ✔; TCGA transport check |
| Size per contaminated control | **C-R** | pooled PFS HR + scenario grid |
| Endpoint misclassification | **B** | contradiction CIF (decision rule L vs LB) |
| Total bias + best design | **C-S** | simulation + EVPPI |

## WORK ORDER

1. Lock and tag v8.
2. Run **B1** and **C-R** in parallel. They are independent.
3. Run the **A transport check** on TCGA (n = 108).
4. Fit the **PsP model**. Run the calibration gate.
5. Run the **C-S simulation** on HPC.
6. Run **EVPPI**, then the write-up.

## STILL OPEN BEFORE THE TAG
- Run the 3 searches listed above.
- Count the TCGA zero-copy prevalence (labels only).
- Hash the inputs.

---

## FIXES v9 (override text above where they differ)

**F1. Scope is stated honestly.** This is a **hypothetical design and methods question**.
- No public RNA-only cohort is verified to have RT+TMZ treatment, progression dates and IDH status. CGGA and GEO contents are unverified, so they are marked ⚠, not ✔.
- The use case rests on two facts:
  - published GBM work uses RNA-only copy-number calls (Genome Medicine 2023 ✔);
  - external controls are used in GBM without CDKN2A matching (INSIGhT reanalysis, Rahman JCO 2026;44:2048, PMID 42172567 ✔).

**F2. Population.**
- The population is **whole-gene CDKN2A zero-copy**, the same as Track A's label.
- CDKN2A/B, MTAP and trial eligibility are not covered.
- Track A's characteristics come from untreated primary specimens.

**F3. Assignment methods in C-S.** The headline is the full design table, not a single "value of A". The methods are:
- (i) none;
- (ii) the Track A decision;
- (iii) the genome-wide comparator from the Track A handoff;
- (iv) MTAP IHC (Dono 2025: sensitivity 92.3%, specificity 97.5% ✔; glioma and meningioma pooled);
- (v) a naive expression threshold.

Each method is compared with "none" and with each of the others.

**F4. Track A inputs follow the handoff rules.**
- Track A is used only as a sensitivity or design scenario, as the handoff requires.
- Priors are stated separately from the exact CIs. Jeffreys priors: sensitivity Beta(29.5, 1.5), specificity Beta(24.5, 8.5).
- PPV is recomputed at each π. At π = 0.5, PPV = 0.795 and c = 0.205.
- The 13/75 mixed calls are modelled 3 ways: as positive, as negative, and excluded.
- Workload is reported both ways:
  - 45/75 of all specimens;
  - 37/62 of evaluable specimens (40.3% deferred).
- The TCGA transport check (ASCAT3, not AscatNGS) does **not** update A's sensitivity or specificity. It is reported as agreement of label plus scorer only.

**F5. Simulation specification (fixed).**
- Trial size: trial n = 60, historical n_H = 300 before selection. Sensitivity grid: 40/120 and 150/600.
- Timeline: accrual 24 months, minimum follow-up 12 months, administrative censoring, 5% loss per year.
- Calibration: the **mixture** of deleted and non-deleted patients is calibrated to Stupp PFS 6.9 months ✔. The non-deleted baseline is solved from that, so there is no double counting.
- Residual confounding: a log-HR offset ~ U(−0.1, 0.1) stands in for MGMT, age, KPS, resection and era.
- Direction of bias:
  - Contaminated controls do better. This biases against the drug, so the main risk is power loss and false negatives.
  - The endpoint-error term can go either way.
  - Report the sign of each term and of their interaction.
- **Novelty:** whether contamination and endpoint error add, cancel, or create non-proportional hazards.
- Monte Carlo error: a pilot of 500 trials per cell estimates SD(log HR). That sets the number of trials needed for MCSE ≤ 0.005.
- Main output: results across |bias| tolerances of {0.025, 0.05, 0.10}. No single threshold is used.
- The Stupp OS gate is **removed**, because the model has no OS. The remaining gates are Hoosemans 9.1% ✔ and B1 (when L applies).

**F6. Analytic check, corrected.**

| HR_CDKN2A | Bias, none (c = 0.5) | Bias, A (c = 0.205) |
|---|---|---|
| 1.5 | 0.203 | 0.083 |
| 1.2 | 0.091 | 0.037 |

Whether A matters **depends on HR_CDKN2A**. That is stated. The HR grid 1.0–1.6 is primary.

**F7. C-R.**
- Kim 2026 is ⚠ (inconsistent within the paper) and is used in sensitivity analyses only.
- The primary pool is Ma 2020 + TCGA, and it is prior-dominated, as stated.
- **The HR grid is the main C-S input.** The pooled HR is secondary.

**F8. Track B.**
- Disclosure: the strata (≤12 vs >12 weeks) and the L/LB rule were fixed **after** the crude 40/96 count was seen.
- What the two numbers mean:
  - 96 = patients with any progression label, across all 180 rows;
  - 50–55 = the planned count in the IDH-negative primary group (n = 100).
- The exact first-call count is taken from dates only, before the tag.
- L vs LB is now a **sensitivity factor**, not a decision rule.
- Transfer assumption, stated: an independent C-S factor sets the false-progression probability to one of {B1 lower bound, B1, literature PsP 29%}.

**F9. Novelty searches before the tag** (each one logged):
- rwPFS measurement error with external controls;
- the SNO review PMC8893120;
- arXiv 2408.13409;
- Polley/Korn/Freidlin, read in full;
- Embase, if access exists. If not, state that limit.
