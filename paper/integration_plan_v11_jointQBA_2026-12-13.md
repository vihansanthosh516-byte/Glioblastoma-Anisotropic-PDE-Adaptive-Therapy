# Integration plan v11 (2026-12-13): How robust are CDKN2A prognosis estimates in glioblastoma to label error and progression-call error?

**Status:** DRAFT for scored review. This plan replaces the external-control topic used in v1–v10, which was killed by Ackerman 2024 prior art.

**Evidence files:**
- **[H]** Track A handoff JSON and MD (codex/a23 @ 631ff49).
- **[F2]** `output/integration_feasibility_v2_2026-12-12.json`.
- **[C]** `paper/integration_citation_check_2026-12-13.md`.
- **[R]** `output/trackBC_fixround_research_2026-12-13.jsonl`.
- Track plans: `paper/trackB_plan_v2_2026-12-13.md` and `paper/trackC_plan_v2_2026-12-13.md`.

---

## 1. Question

> **Published hazard ratios for CDKN2A deletion in IDH-wildtype GBM range from about 1.4 to 2.2 in single centres, and are null or weak in multi-cohort checks [R]. Two measurement errors could explain part of this spread: (a) how CDKN2A status is labelled (assay, RNA proxy or IHC proxy), and (b) how "progression" is called, since early calls are sometimes later contradicted. How much can each error, and both together, move a CDKN2A–PFS hazard ratio? Is the published spread inside what measured error rates can explain?**

## 2. Users and why it matters

**Users:**
- Neuro-oncologists and meta-analysts who read CDKN2A prognosis.
- Trialists who use CDKN2A as a stratification factor or an eligibility marker.
- Groups who report molecular-subgroup PFS from public cohorts.

**Regulatory support, verified [R]:**
- FDA draft guidance on externally controlled trials (Feb 2023), Section III.C.3. It says misclassification "can introduce bias regarding the drug-outcome association when involving the drug of interest, covariates, or outcomes."
- The same guidance recommends quantitative bias analysis (Section III.C.1).
- It names PFS as hard to assess validly when radiologic assessment frequency varies (Section III.A.5).

**Clinical precedent:**
- RANO 2.0 added a confirmation scan within 12 weeks of RT, because early progression calls correlate poorly with survival (Wen 2023 [R], secondary wording).
- Noack 2024 meta-analysis: OS HR 1.5 in IDH-wildtype. It warns that pooled data are "derived from heterogeneous series" [R].

## 3. What each track hands over (each a measured input)

| Track | Measured input | Value or source |
|---|---|---|
| **A** | Error rates of an RNA-based CDKN2A zero-copy label against same-specimen DNA | Sensitivity 29/30, specificity 24/32 on CPTAC; mixed calls 13/75 held as unresolved [H] |
| **B** | Rate at which first progression calls are contradicted within 12 weeks, with death as a competing event | B1 from Burdenko, n = 100 (Track B plan v2) |
| **C** | A CDKN2A–PFI hazard ratio with an exact DNA label, RT+TMZ, landmark | TCGA, n = 143 (Track C plan v2) |
| Literature | Published HRs with their label types | Kim 2026, Ma 2020, Noack 2024, Funakoshi 2021 [R] |
| Literature | IHC proxy error rates | p16 IHC: Noack 2024; MTAP IHC: Dono 2025 [C][R] |

No patient-level join is needed. Each track gives a parameter. The integration is a **quantitative bias analysis (QBA)** that combines them.

## 4. Method

### 4.1 Model

- True exposure X: zero-copy CDKN2A, yes or no.
- Observed label X* follows from sensitivity and specificity, by label type:
  - DNA: about perfect.
  - RNA: Track A values.
  - p16 IHC and MTAP IHC: literature values.
- True progression time T.
- Observed time T*:
  - A false early progression call occurs with probability p_FP, at a time drawn from the PsP-onset distribution.
  - p_FP comes from Track B.
  - The PsP-onset timing is fitted to Radbruch 2015 interval counts [C].
- **Differential event error is modelled.** PsP is more common in MGMT-methylated tumours:
  - Brandes 2008 [C]: 21/23 vs 11/27;
  - Kong 2011 [R]: 15/40 vs 8/33.
- p_FP therefore depends on MGMT status. The CDKN2A–MGMT association is taken from TCGA covariate counts only.
- p_FP is also varied by CDKN2A status in a sensitivity range, ±50%, because no data exist on this [R].

### 4.2 Forward analysis: how much can errors move the hazard ratio?

- Simulate cohorts with a true HR in {1.0, 1.2, 1.4, 1.6, 2.0}.
- Apply each error, alone and together.
- Report the observed HR distribution.
- Ask whether the two errors add up, cancel, or break proportional hazards.

### 4.3 Inverse analysis: corrected estimates with bounds

- Apply probabilistic QBA to the TCGA estimate (Track C) and to each published HR, given its label type and endpoint.
  - Draw error rates from their uncertainty: Beta distributions from the counts.
  - Correct the HR by simulation-extrapolation (SIMEX-type) for exposure.
  - Correct for the event-time error with a multiple-imputation event-shift.
  - Report the corrected HR with 95% simulation intervals.

### 4.4 Tipping-point map

- A 2-D grid of (exposure error × event error).
- For each cell: the smallest error pair that would move a published HR to 1.0, or to the null-study value.
- Each published study is plotted at its measured or likely error location.

### 4.5 Validation before any real data

- **Closed-form checks:**
  - With no error, bias ≈ 0.
  - Exposure-only error matches the known attenuation formula for misclassified binary covariates in Cox models, within Monte Carlo error.
- **Recovery test:** the correction recovers the true HR in simulated data, with coverage of 95% ± 2%.
- **Monte Carlo error:** MCSE ≤ 0.01 on the log HR. The number of simulations is set from a pilot run.

### 4.6 Compute

- Simulation grid: about 5 true HRs × 6 exposure-error levels × 6 event-error levels × 3 differential settings × 2000 reps.
- That is about 1.1 × 10⁶ Cox fits, about 200 core-hours on Tufts HPC.

## 5. Pre-declared results (all are findings)

- **R1.** The size of the hazard-ratio shift caused by each error, alone and combined, per true HR.
- **R2.** Whether the published spread (1.0 to 2.2) fits inside the measured error ranges. Two outcomes:
  - **Yes:** the conflict in the literature can be explained by measurement.
  - **No:** real heterogeneity remains.
- **R3.** The corrected TCGA HR and the corrected published HRs, with intervals.
- **R4.** Which error dominates (variance decomposition). This tells trialists whether label assay or progression confirmation matters more.

## 6. Novelty: what is claimed and how it was checked

**Prior art found [R]:**

| Topic | Papers | Gap |
|---|---|---|
| Outcome-only error in real-world PFS | Ackerman 2024, PMC12443075 (myeloma simulation) | No exposure error |
| Exposure-only error in Cox models | Zucker & Spiegelman 2008; Ahrens 2012, PMC3489973; Yang 2021 | No outcome error |
| Biomarker error in trial design | Liu 2014, PMC4107031; Guo 2025, Pharm Stat | Design, not correction |
| Bayesian misclassified interval-censoring | doi 10.1111/stan.70028 | Snippet only, no exposure arm |

**Not found:**
- a joint exposure + event-time correction of a Cox HR, with a tipping-point map;
- any GBM application;
- any study of CDKN2A HRs inferred from RNA [R].

**Claim:** the first joint QBA of a molecular prognostic HR in GBM, using **measured** label and progression-call error rates. It also gives a reusable error-tolerance map for CDKN2A and other copy-number markers.

**Not claimed:** a new statistical theory. The parts are known methods.

**Search limits:**
- Firecrawl web search only. No PubMed hit counts this round.
- Not checked: Magaret 2008, Lyles/Fox multiple-bias work, Edwards outcome-error work.

These are run and logged before the lock. If any of them already does a joint correction, the claim narrows to "first application to GBM CDKN2A with measured errors".

## 7. Honesty and bias control

- **Track A:** not finished as a research contribution [H]. Only its locked operating characteristics are used, as the handoff allows.
- **Track B:** some exposure. The crude counts were seen before the plan. This is disclosed in the Track B plan.
- **Track C:** unopened.
- **Lock:** the code is written and validated on simulated data before any real input is loaded. The plan is tagged `integration-prereg-v11` and inputs are hashed.
- **Rules:** no retuning. Every number cites an output file.

## 8. Weakest points

1. B's error rate comes from one Russian centre, with undocumented labels and no treatment-change field.
2. Differential misclassification by CDKN2A is unmeasured. It is handled only as a sensitivity range.
3. Track A error rates come from about 62 specimens. Their wide uncertainty is carried through.
4. The published HRs mix OS and PFS. Event-time error applies only to the PFS estimates. OS estimates are corrected for exposure error only.
5. Result R2 may simply show that the uncertainty is too wide to decide. That would still be reported.

## 9. Order

1. Run the novelty searches and log them.
2. Build the simulator and correction code.
3. Pass the validation gates (section 4.5).
4. Lock.
5. Feed in the Track A values, then the B1 result, then the C estimate as each one finishes.
6. Run the grid on HPC.
7. Write up.
