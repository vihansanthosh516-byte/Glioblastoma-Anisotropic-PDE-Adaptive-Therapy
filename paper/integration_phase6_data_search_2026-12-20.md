# Phase 6 — search for gold-standard CDKN2A data (2026-12-20)

Goal: per-patient CDKN2A homozygous-deletion calls by a reference method (FISH, WGS, ddPCR, MTAP IHC) AND a routine
method (SNP array, methylation array, panel) on the same glioma patients, to measure real Se/Sp (bug doc I-3).
Search: one haiku search agent (snippet level) + one page checked by Claude. Nothing downloaded.

## Result: no open per-patient dataset found.

## Leads (best first)
1. HAL hal-05551469 (2025), "A comparison of CDKN2A status in gliomas using different techniques: the loss of p16 as
   a surrogate marker", https://hal.science/hal-05551469v1. VERIFIED by Claude (page abstract): same cases tested by
   FISH, NGS and SNP array, compared with p16 and MTAP IHC; abstract says SNP array is the most reliable technique.
   n (about 40 per agent snippet) NOT verified. Per-patient table: not seen; would need the full text or the authors.
2. Springer, "Assessment of CDKN2A homozygous and heterozygous deletions in gliomas across multiple detection
   platforms": FISH vs NGS, AUC 0.937 (snippet only, unverified).
3. Wolter et al. 2022 ddPCR, 66 gliomas with known copy number (PMC8973808; reference method unverified).
4. Prior-only source: Dono et al. 2025 meta-analysis, MTAP IHC vs CDKN2A HD pooled Se 92.3%, Sp 97.5% (snippet, unverified).

## Not usable as two-method data
TCGA-GBM (array only; WGS subset size unverified), CPTAC-GBM WGS (flag: overlaps spent PDC000446 cohort unverified),
GLASS, Kinnersley 2025 WGS (403), CGGA: single CNV method, no reference pairing found.

## What this means
- Real Se/Sp of routine CDKN2A calls stay ASSUMED in all tests (state this in every write-up).
- Lead 1 suggests SNP-array calls are the most reliable method, i.e. GISTIC/ASCAT-type error may be smaller than
  the assumed 0.92/0.83, which would make correction matter LESS (bug doc M-2).
- Next step that needs the user: request per-patient tables from the authors of lead 1 or 2 (outside contact,
  user approval required). No email was sent.

## Correction 2026-12-21
"No open per-patient dataset found" is too strong. GDC has open WGS copy-number segments and open SNP-array calls for the
same patients (first metadata count: 161 TCGA-GBM, 235 TCGA-LGG; this was too low, see the details file). WGS is not FISH, and sample match and CDKN2A call
quality are not checked. Details: `paper/cdkn2a_paired_data_options_2026-12-21.md`.
