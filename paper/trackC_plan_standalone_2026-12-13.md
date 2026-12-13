# Track C standalone plan (2026-12-13): CDKN2A zero-copy loss and progression after RT+TMZ

Status: DRAFT for scored review. No outcome analysis has been run.

**Evidence:**
- [F] Feasibility counts:
  - `output/integration_feasibility_2026-12-12.json`
  - `output/integration_feasibility_v2_2026-12-12.json`
- [C] `paper/integration_citation_check_2026-12-13.md`
- [P] `paper/integration_priorart_log_2026-12-12.md`

## Question
In IDH-wildtype glioblastoma treated with RT plus temozolomide, is whole-gene CDKN2A zero-copy loss (measured by ASCAT3) associated with shorter progression-free interval? The estimate is taken from a 3-month landmark, and it is compared with published estimates that used different deletion definitions.

## Why it matters
Published prognostic estimates for CDKN2A deletion in IDH-wildtype GBM disagree:
- Ma 2020: OS HR 1.57 (1.003–2.46), and the RT+TMZ subset HR 2.02 (1.20–3.41). Label: CDKN2A/B by F1CDx [C].
- Hsu 2022: OS HR 2.19 [C].
- Kim 2026: OS HR 1.38 in the ASAN cohort. Its external cohorts were null, and the paper is internally inconsistent [C].
- Japan 2021: null in TCGA [C].

These studies use different labels (any deletion vs homozygous, CDKN2A vs CDKN2A/B), endpoints and treatment mixes. A treatment-restricted estimate with one exact label and a landmark is missing.

## Data
- TCGA-GBM, strict cohort **n = 143** [F]:
  - IDH-wildtype by IDH1/2 mutation calls (cBioPortal PanCancer);
  - diagnosed 2005 or later;
  - radiation_any = TRUE and chemo_tmz = TRUE;
  - GDC ASCAT3 gene-level copy number available.
- Sensitivity cohort: n = 187 [F]. It adds unsequenced patients who are NON-G-CIMP.
- No overlap with the CPTAC cohorts used by Track A: 0/205 [F].

## Label
- Primary: ASCAT3 total copy number = 0 for CDKN2A.
- Sensitivity: ABSOLUTE and ASCAT2.

## Analysis
- **Landmark:** 3 months from diagnosis. TCGA has no RT dates, so the landmark is a stated assumption.
- **Outcome:** PFI (TCGA-CDR). OS is secondary. PFI is not RANO PFS; this is stated.
- **Model:** Cox model adjusted for age. KPS and MGMT are added where present. Missing MGMT is filled by multiple imputation, with the outcome in the imputation model.
- **Checks:** proportional hazards (Schoenfeld residuals), and RMST at 18 months as a sensitivity analysis.

## Precision (stated before analysis)
- Minimum detectable HR = 1.72 at 80% power [F].
- A null result is reported as "inconclusive below HR 1.72", never as "no effect".

## Comparison
- Place the TCGA estimate in a table beside the published estimates, with each study's label, endpoint and population.
- No pooling. The labels differ too much.

## Prior art
- Kim 2026 is the closest work. It used TCGA with GISTIC labels, no landmark, and no RT+TMZ restriction [C].
- Before the lock, search for:
  - "CDKN2A ASCAT glioblastoma";
  - "landmark CDKN2A temozolomide";
  - TCGA CDKN2A survival with PFI.

## Weakest points
- Small n (n = 143).
- Proxy landmark.
- PFI is not RANO PFS.
- Likely inconclusive. The value is a cleanly defined estimate, not a decisive test.

## Lock
1. Count the zero-copy prevalence (labels only).
2. Log the searches.
3. Hash the inputs.
4. Tag `trackC-prereg-v1`, then push.
5. Run once.
