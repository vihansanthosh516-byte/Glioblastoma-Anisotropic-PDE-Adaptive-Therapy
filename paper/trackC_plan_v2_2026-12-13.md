# Track C plan v2 (2026-12-13): CDKN2A zero-copy loss and PFI after RT+TMZ in TCGA-GBM

**Status:** draft for scored review. No outcome analysis has been run.

**Evidence:**
- [F] / [F2] — feasibility JSONs
- [C] — citation check
- [R] — `output/trackBC_fixround_research_2026-12-13.jsonl`

## 1. Question, user and why
> In IDH-wildtype GBM treated with RT plus TMZ, what is the hazard ratio for PFI of whole-gene CDKN2A zero-copy loss (ASCAT3) from a 3-month landmark? Does it agree with published estimates that used other deletion definitions?

**User.** Neuro-oncologists and trialists who use CDKN2A status for prognosis or stratification.

**Why.**
- Single-centre studies report HR about 1.4–1.6 [R]:
  - Ma 2020, PFS HR 1.57;
  - Kim 2026, OS HR 1.38;
  - Noack 2024, OS HR 1.5.
- Multi-cohort external checks, including TCGA, are weak or null [R]:
  - Kim 2026 reports "inconsistent results";
  - Funakoshi 2021 says "could not be validated" in TCGA.
- No published TCGA-specific HR uses an exact zero-copy label, RT+TMZ restriction and a landmark [R]. This study fills that gap. It is a **targeted re-test**, not a new biomarker.

## 2. Formal estimand
- **Population:** TCGA-GBM, IDH-wildtype by IDH1/2 mutation calls, diagnosed ≥2005, RT = TRUE and TMZ = TRUE, ASCAT3 available. **n = 143** [F2]. Patients must be event-free and uncensored at 3 months from diagnosis.
- **Exposure:** ASCAT3 total copy number = 0 for CDKN2A, vs ≥1.
- **Outcome:** TCGA-CDR PFI from the landmark (Liu 2018, Cell, which recommends PFI for GBM [R]).
- **Summary measure:** Cox HR with 95% CI, two-sided α = 0.05, adjusted for age, purity, KPS and MGMT.
- **Intercurrent events:** death without progression is a PFI event, per the CDR definition. Loss to follow-up is censored.

## 3. Covariates and missing data
- **Tumour purity** comes from the ASCAT3 summary file (VanLoo TCGA release [R]). The exact column is confirmed before the lock.
- **ASCAT QC** excludes low-purity and large-homdel profiles [R]. Report how many are excluded and compare them on covariates (no outcomes).
- **Tissue source site** is a stratum. Extent of resection is not available [R].
- **Events per parameter ≥10.** If this fails, drop KPS first, then MGMT.
- **Missing MGMT** is handled by multiple imputation (m = 20, chained equations). The imputation model includes the event indicator and Nelson-Aalen H(t). Results are pooled with Rubin's rules. Complete-case and delta-adjusted MNAR analyses are sensitivity checks.

## 4. Proportional hazards
- If the Schoenfeld test gives p < 0.05, or a trend shows, use time-split HRs.
- In that case the RMST difference at 18 months (if follow-up allows) becomes co-primary.

## 5. Analyses
- **One primary analysis:** ASCAT3, n = 143, PFI, 3-month landmark.
- **Supportive analyses (no formal testing):**
  - 6-month landmark;
  - ABSOLUTE and ASCAT2 labels;
  - expanded cohort, n = 187 [F2];
  - OS as the outcome.
- **Concordance rule:** a supportive analysis "agrees" if its HR is on the same side of 1.
- **Before outcome access:** count how many patients the landmark excludes, using the event-presence count only.

## 6. Interpretation rule (fixed now)
- Minimum detectable HR = 1.72 at 80% power [F2]. This is recomputed with the observed zero-copy prevalence before the lock.
- Read the result by its CI against the published range 1.38–2.19:
  - **(a) "Consistent with published":** the CI includes 1.4–1.6.
  - **(b) "Inconsistent":** the CI upper bound is below 1.3.
  - **(c) "Inconclusive":** the CI covers both 1.0 and 1.6.

## 7. Prior art and contribution
| Study | Label | Endpoint | n | Effect |
|---|---|---|---|---|
| Kim 2026 | NGS | OS | Asan + 840 external | HR 1.38 [R] |
| Ma 2020 | CDKN2A/B | PFS from RT | 367 | HR 1.57 [R] |
| Funakoshi 2021 | — | OS | 100 | MGMT-unmethylated only; TCGA null [R] |
| Liu EM 2022 | — | OS | 72 | p = 0.03 [R] |
| Noack 2024 | IPD | OS | 714 | HR 1.5 [R] |

- PubMed search for a landmark + TMZ + CDKN2A study: 0 hits [R].
- **Contribution (honest):** a cleanly defined treated-cohort estimate that tests whether the single-centre effect holds in TCGA. It is not new biology.
- 20 unreviewed query hits must be screened before the lock [R].

## 8. Weakest points
- n = 143.
- Proxy landmark (no RT dates).
- PFI ≠ RANO PFS.
- ASCAT QC selection.
- Likely inconclusive.

## 9. Lock
1. Confirm the purity column.
2. Count QC exclusions.
3. Count landmark exclusions (presence only).
4. Screen the hits.
5. Hash the inputs.
6. Tag `trackC-prereg-v2`.
7. Run once.
