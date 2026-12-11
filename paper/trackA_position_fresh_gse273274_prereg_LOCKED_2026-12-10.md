# Locked pre-registration: position model on fresh data GSE273274 (2026-12-10)

Code: `src/trackA_position_fresh_gse273274.py` (pushed with this file before any GSE273274 data is read). One run; no overwrite.

**Data.** GSE273274 (Nanjing, 10x 3' v3): 3 glioma patients, tumor core (GC = inside, 1) vs surrounding peripheral tissue (GS = outside, 0).
Never used in any earlier test. Cells >= 500 counts. Malignant = fixed CNV 7+/10- rule (same as Pai/Wu2025), computed per patient.
Patient eligible with >= 20 malignant cells per side. Caveat: "surrounding tissue" is not stated to be MRI non-enhancing; grade/IDH not checked.

**Model (frozen recipe, no tuning on this data).** Same L1 logistic recipe as the LOCO test, trained once on all 16 cached patients
(C by inner leave-one-cohort-out). Within-patient z-scores on the cached gene universe; genes missing here set to 0.
**Comparator.** Neftel MES - (NPC+OPC), the best benchmark from the LOCO test.

**Verdicts (pre-stated, small n).**
- REPLICATES: >= 2 eligible patients and model AUROC > 0.5 in every eligible patient.
- BEATS NEFTEL: >= 2 eligible patients and model AUROC > Neftel AUROC in every eligible patient.
With 3 patients these are descriptive; no p-value is claimed.
