# Integration feasibility counts (2026-12-12)
Source: output/integration_feasibility_2026-12-12.json; script src/integration_feasibility.py. IDs/covariates only; no outcome values read (PFI presence count only).

## TCGA-GBM cascade (n patients)
1. Clinical CSV cases: 518
2. IDH-wildtype (cBioPortal gbm_tcga_pan_can_atlas_2018, IDH1/2 non-silent calls): 302 (sequenced 324 of 518; 194 unsequenced = unknown IDH, excluded; 22 IDH-mutant)
3. year_of_diagnosis >= 2005: 233 (field complete, 0 missing)
4. RT (radiation_any) and TMZ (chemo_tmz) non-blank: 217. (Strict both TRUE, sensitivity only: 150.)
5. GDC ASCAT3 gene-level CN: 205 (GDC TCGA-GBM ASCAT3 total 511 cases)
6. Not CPTAC: 205 (no overlap)
7. RNA-seq in data/tcga_gbm_expression.tsv: 106 (file has only 172 samples)
8. PFI present: 106 (presence only)

## Power (Schoenfeld, 80%, two-sided alpha 0.05, binary, unadjusted)
Assumed 85-90% progress (literature assumption; not measured). Min detectable HR is identical for prevalence 0.45 and 0.55 (p(1-p) symmetric).
- With RNA (n=106): 90-95 events, HR 1.78-1.81
- Without RNA (n=205): 174-185 events, HR 1.51-1.53

## Burdenko (n=180)
RT end date 178; IDH neg/pos/blank 101/13/66; MGMT non-blank 95 (94 neg/pos + 1 "?"); >=1 follow-up date after RT end 175.

## Weakest points
CPTAC check is by ID format and GDC CPTAC-3 submitter IDs; the metadata JSON holds counts only (no case IDs). IDH-WT from mutation calls only (no 1p/19q, H3, or methylation). RNA step drops half the cohort due to the local file's size.
