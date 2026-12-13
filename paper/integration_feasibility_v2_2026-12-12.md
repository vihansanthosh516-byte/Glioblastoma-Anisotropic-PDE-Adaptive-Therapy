# Integration feasibility v2 (2026-12-12)

IDs and covariates only; no outcome values read. Planning estimates, not results.

## Counts

- TCGA-GBM strict (IDH-wt by cBioPortal IDH1/2, year>=2005, radiation_any TRUE, chemo_tmz TRUE, GDC ASCAT3): **143**
- Strict + GDC STAR-Counts primary-tumor RNA: **108**
- All TCGA-GBM cases with primary-tumor STAR counts (GDC): 284
- Expanded (strict + unsequenced-for-IDH non-G-CIMP): **187** (+44); with STAR RNA: 114
- Burdenko (RT end date, IDH negative, >=1 follow-up date after RT end): **100**

Weakest points: IDH-wt = no nonsilent IDH1/2 mutation in a sequenced sample (same rule as v1). Non-G-CIMP is a methylation proxy for IDH-wt, not a direct call. Burdenko IDH 'negative' is as recorded.

## Minimum detectable HR

Schoenfeld, prevalence 0.5, 80% power, two-sided alpha 0.05, unadjusted.
(A) 3-mo landmark: 88% event-free at landmark, 85% of those progress. (B) 6-mo landmark: 60% event-free (median PFS ~6-7 mo, Stupp 2005 6.9 mo), 85% progress. Assumptions from published PFS shapes, not from our data.

| Cohort | n | A events | A min HR | B events | B min HR |
|---|---|---|---|---|---|
| strict_ASCAT3 | 143 | 107.0 | 1.719 | 72.9 | 1.927 |
| strict_ASCAT3_RNA | 108 | 80.8 | 1.865 | 55.1 | 2.128 |
| expanded_ASCAT3 | 187 | 139.9 | 1.606 | 95.4 | 1.775 |
| expanded_ASCAT3_RNA | 114 | 85.3 | 1.835 | 58.1 | 2.085 |
