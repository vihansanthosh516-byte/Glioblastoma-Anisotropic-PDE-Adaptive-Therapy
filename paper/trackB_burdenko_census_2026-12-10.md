# Burdenko public-metadata census | December 10, 2026

**The published Burdenko version does not clear the Track B external cohort floor under either tested post-radiotherapy chronology.** Its 180-patient headline becomes 11 IDH-negative patients with 19 triplets after exact crosswalk and sequence checks. A separate imaging-index chronology permits 28 patients and 71 triplets before any image, label, or registration checks. The historical draft requires at least 35 evaluable patients for a confirmatory interpretation. Between 20 and 34 is feasibility.

| Screen | All patients | Coded IDH-negative |
| --- | ---: | ---: |
| Unique patient records | 180 | 101 |
| At least one triplet of consecutive dated follow-up slots | 114 | 57 |
| At least one such triplet entirely after recorded RT end | 109 | 56 |
| Same, with exact patient/date matches and both required MR sequences in the same indexed study at all three visits | 16 | 11 |
| Alternate chronology using consecutive control dates in the image index, all after recorded RT end and with both indexed sequences at all three visits | 39 | 28 |

## Sources and join

Read the two public metadata files on the official TCIA collection page: the clinical CSV dated April 10, 2023, and the imaging-index XLSX. Used coded IDs, IDH category, clinical date fields, study dates, study type, study UID, modality and the collection's MR series codes. The code ignored response fields. Raw MRI, segmentation labels and restricted data were never accessed. No source IDs or dates appear in the result.

For the strict screen, a visit required a control study with the same coded patient and calendar date, with explicit `MRCET1` and `MR0T2FLAIR` series in the same study UID. The generic `MR-T2-OR-FLAIR` and unknown series descriptions did not establish FLAIR. Three consecutive clinical slots had to qualify, with no jumping across missing slots. Of 339 dated IDH-negative follow-ups, 203 matched a control study on exact ID and date. Of these, 185 had both explicitly coded series. The alternate screen orders all control study dates in the imaging index by patient and requires three consecutive qualifying dates. It does not assert that those dates match the clinical follow-up slots. Both screens treat RT end as a recorded date and count visits strictly after it.

## Decision

Prioritize a first-line trial MRI custodian for the primary external test. Burdenko remains a conditional feasibility or treatment-phase sensitivity cohort if a custodian confirms enough windows, the visit mapping, label comparability and rights. The exact discrepancy between clinical and acquisition dates is unresolved. No nearest-date guesses were used. The separate planning-plus-two-follow-ups count is 86 IDH-negative patients on dates alone, of whom 74 with recorded RT end have the planning visit on or before RT end and both follow-ups afterward. That configuration spans treatment and cannot be presented as three post-RT surveillance scans.

Reproduce with `python -m src.track_b_burdenko_census <clinical.csv> --imaging-index <index.xlsx>`. The aggregate includes SHA-256 values for both original downloads. This is a metadata screen, not the final sample or a conclusion about MR label conversion.

[Official collection and downloads](https://www.cancerimagingarchive.net/collection/burdenko-gbm-progression/) · [Aggregate](../output/track_b_burdenko_census_20261210/aggregate.json) · [Primary design](trackB_research_plan_draft_2026-11-03.md)
