# Track B standalone plan (2026-12-13): contradiction of first progression calls after chemoradiation

Status: DRAFT for scored review. No B outcome analysis has been run.

**Evidence:**
- [F] `output/integration_feasibility_2026-12-12.json`, `output/integration_feasibility_v2_2026-12-12.json` (IDs and dates only).
- [C] `paper/integration_citation_check_2026-12-13.md`.
- [P] `paper/integration_priorart_log_2026-12-12.md`.

## Question
In IDH-negative glioblastoma after chemoradiation, what fraction of first "progression" calls are contradicted by a later clinic label within 12 weeks, with death as a competing event? Does that fraction differ for calls made ≤12 weeks vs >12 weeks after RT end?

## Why it matters
- RANO 2.0 asks for a confirmation scan within 12 weeks of RT. That rule is a consensus rule, not derived from data [C].
- Pseudoprogression (PsP) occurs in about 11–30% of patients, depending on definition [C]:
  - Hoosemans 2025: 51/175 = 29.1%;
  - Radbruch 2015: 9/79 of flagged patients = 11.4%.
- A first progression call drives treatment changes. So knowing how often first calls are later contradicted, and when, tells clinicians and trialists how much a single unconfirmed call can be trusted.

## Data
- Burdenko-GBM-Progression clinical CSV (TCIA, CC BY 4.0 [C], on disk). Labels and dates only. Images are not used.
- Primary population: IDH-negative patients with an RT end date and ≥1 follow-up date, **n = 100** [F].
- Sensitivity population: all 175 patients with follow-up [F].

## Estimand
- **B1:** Aalen-Johansen cumulative incidence of a contradicting later label (stable, response or pseudoprogression) within 12 weeks of the first progression call.
- Death is a competing event. Patients are censored at their last scan.
- B1 is reported overall (primary), and by call time ≤12 vs >12 weeks after RT (secondary).
- **B2:** bounds on the PsP fraction.
  - Lower bound: explicit PsP labels plus contradictions never followed by progression.
  - Upper bound: all contradictions.

## Reference standard
- The reference is the clinic's own later label. It is not histology or central review. It is a measure of label stability, not of truth.

## Exposure (disclosed)
- Before this plan, a design check counted patient-level totals across all 180 rows:
  - 96 patients with ≥1 progression label;
  - 40 of those with a later non-progression label.
- The 12-week window and the strata were chosen after that check. They match RANO 2.0.
- The counts are saved to `output/trackB_exposure_2026-12-13.json` before the lock.

## Precision
- The number of first calls in the primary population is counted from dates only before the lock.
- Planning estimate: about 50–55 calls, giving a 95% CI half-width of about ±0.13.

## Baselines and comparisons (descriptive)
- Compare B1 with the published PsP rates (29.1% [C]; 11.4% of flagged patients [C]).
- Compare B1 with the share of PsP that RANO 2.0's 12-week rule would capture, using Radbruch timing [C].

## Sensitivity analyses
- All 175 patients.
- Windows of 8 and 16 weeks.
- Compound labels (for example "response, pseudo progression") mapped to the first-named label vs the last-named label.
- Missing MGMT handled by multiple imputation, for the MGMT-stratified B1 (exploratory).

## Prior art
- Not found in 13 logged queries [P].
- Closest work:
  - Hoosemans 2025: mixed response 9.1%, a classification only, with no time-to-event analysis or competing death [C].
  - Radbruch 2015: interval counts [C].
  - STRIDE and Guo & Mirzaei 2026: image classifiers on Burdenko, with one label per patient [P].
- Before the lock, run the searches below and log them. Search terms:
  - "pseudoprogression cumulative incidence";
  - "confirmed progression reversal glioblastoma";
  - "time-to-event pseudoprogression";
  - search Embase if accessible.

## Weakest points
- One centre.
- Undocumented label criteria.
- About 50 events.
- The reference is not ground truth.

## Deliverable
- The first fixed-window competing-risk estimate of the contradiction of first progression calls on an open GBM cohort.
- Reported with its precision and limits.

## Lock
1. Write the exposure file.
2. Count the first calls (dates only).
3. Log the searches.
4. Hash the inputs.
5. Tag `trackB-prereg-v1`, then push.
6. Run once.
