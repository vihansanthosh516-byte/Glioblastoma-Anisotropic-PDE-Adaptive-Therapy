# Track A hypermutation question: prior-art check (2026-12-04)

Method: 5 searches in the Firecrawl research index (PubMed, bioRxiv, medRxiv) plus the PubMed abstract of the closest hit. Full texts of the key papers were not licensed, so the claims below rest on abstracts. This is broader than the earlier snippet scan, but it is still not exhaustive.

## Verdict

**The core T1 claim is not new.** Prediction of recurrence hypermutation from diagnosis-time features is already published, including for IDH-wildtype glioma.

## Claim chart

| Paper | What it already does | Overlap with T1 |
|---|---|---|
| Mu et al. 2023, Sci Transl Med, 10.1126/scitranslmed.adh4181 | 544 initial-recurrent pairs. CELLO2 machine-learning model uses diagnosis features to forecast hypermutation and progression. In IDH-wt, Ki67 at diagnosis correlates with later hypermutation. MYC gain/MYC-target activation predicts hypermutation in all subtypes; MYC raises MMR-gene vulnerability. | **Direct.** Same outcome, same timing, includes IDH-wt. 544 pairs very likely include GLASS, so GLASS is not untouched for a CELLO2 comparison (unverified; full text not read). |
| Mathur et al. 2020, Neuro-Oncol, 10.1093/neuonc/noaa059 | MGMT methylation level at diagnosis predicts hypermutation at recurrence (low-grade glioma). | Baseline. Different grade. |
| Touat et al. 2020, Nature, 10.1038/s41586-020-2209-9 | Mechanism: post-TMZ hypermutation comes from MMR deficiency plus TMZ damage. | Mechanism, not prediction. |
| Cheng et al. 2024, Nat Commun, 10.1038/s41467-024-45979-5 | Low RAD18 linked with recurrent hypermutation. | Supports one feature block. |
| Wang et al. 2023, Nat Cancer, 10.1038/s43018-022-00475-x | T-cell abundance at recurrence correlates with hypermutation. | Measured at recurrence, not at diagnosis. |
| Birzu et al. 2020 review, 10.3390/cancers13010047 | Hypermutation in recurrent GBM is under 10%; more frequent in MGMT-methylated (23%) than unmethylated (5.6%). | Base rates. |

## What is left that may still be new (unverified)

1. Feature class: an MMR + RAD18 + immune expression score. This is only a different predictor set; CELLO2 would be a required baseline, and beating it would need a cohort CELLO2 never saw.
2. Use of the risk in a treatment decision: no paper in this search links a hypermutation-risk score to a TMZ duration policy (stop early vs continue). This is the Track C link, not Track A.
3. Imaging link: no paper in this search tests whether hypermutation risk shows on MRI growth (Track B link).

## Consequence for Track A

T1 as written fails the "unique" box. Do not lock it. Options: reframe so that the new part is the treatment-decision use (with CELLO2 and MGMT as baselines), or return to the shortlist.
