# Integration: next lead (2026-12-22). EXPLORATORY, no plan locked, no method tested

Question unchanged: how wrong CDKN2A deletion labels distort survival results in glioma, and how to correct them.
What changes: the cheap label is RNA (CDKN2A expression), not the SNP array call.

## Why
- The array label is already good (`paper/integration_test_ledger.md`), so a correction has little to gain.
- RNA is a much worse label in lower-grade glioma, so a correction has more to gain.

## Label check (labels only; `src/integration_rna_label_check.py`, `output/integration_rna_label_check_2026-12-22.txt`)
| TCGA group | n | WGS losses | AUC | Sensitivity | Specificity |
|---|---|---|---|---|---|
| GBM (cutoff chosen in this group, so too kind) | 127 | 73 | 0.943 | 0.986 | 0.833 |
| LGG (same cutoff) | 421 | 45 | 0.915 | 1.000 | 0.508 |

## Public data (counts from the same output file)
- CGGA: 970 patients with RNA and survival (313 + 657), 612 deaths. Files are already on this PC. No DNA truth for CDKN2A.
- CPTAC GBM: 96 patients with a DNA call and RNA; no survival in that cBioPortal study.
- GLASS: 139 patients with a DNA call and RNA, 138 also with survival.
- TCGA GBM and LGG: training only. LGG survival is spent.

## Proposed steps
1. Train an RNA-to-loss probability in TCGA. Lock it. Test the calls once in CPTAC and GLASS against rivals.
2. Only if step 1 passes: test the survival correction against DNA labels in GLASS, then apply it in CGGA (no truth there).

## Limits
- Copy number from RNA is NOT new: CaSpER (PMC6941987), RNAseqCNV (PMC9177690), RCANE (PMC12460768; full text not read).
- Correcting for predicted labels is NOT new: prediction-powered inference (arXiv 2301.09633), postpi.
- Possibly open: both together for one focal deletion in glioma survival. Not found in 7 paper searches and 1 web search on this
  date (abstracts only). Novelty is UNVERIFIED.
- GLASS is small, so a survival verdict there may be as weak as the LGG one. Run a power check first.
- CPTAC, GLASS and CGGA were used before in this project for other questions. Check that use before calling them untouched.
- CGGA has recurrent tumors and a different lab. The RNA cutoff may not carry over.

## Update 2026-12-22 (b): step 1 is CLOSED, step 2 looks feasible in simulation
**Step 1 was already done, so it is not repeated. The proposal above missed this.**
- CNAPE (bioRxiv 704486, passages read) already predicts CDKN2A deep deletion from RNA in TCGA glioma. AUPRC above 0.75.
- Track A already tested the idea (`paper/trackA_a23_result_2026-12-13.md`): 29 of 30 losses found, no clear gain over CNAPE or CDKN2A RNA
  alone. CPTAC PDC000446 is spent and PDC000204 was used for discovery, so CPTAC is not a fresh test.
- Its probabilities did not carry over: Brier error 0.018 in discovery, 0.153 in confirmation. This is the open part.

**GLASS counts (cBioPortal `difg_glass`, checked 2026-12-22):** 139 patients have RNA and a DNA call from the same sample. 20 of them are TCGA
patients and must go out. 119 stay, 41 with a deep-deletion call (one sample per patient, first by sample name).

**Step 2 feasibility: SIMULATED survival** (`src/integration_rna_survival_feasibility.py`,
`output/integration_rna_survival_feasibility_2026-12-22.json`; 548 real TCGA RNA and WGS pairs, 118 losses; 400 worlds per cell).
Mean error against the log HR with true labels, averaged here in ranges over three lab shifts:

| Patients | True log HR | Plain RNA cutoff | Best simple rival (cutoff on standardized RNA) | Correction on standardized RNA | Correction closer than plain cutoff |
|---|---|---|---|---|---|
| 119 (GLASS size) | 0.3 | 0.16 to 0.21 | 0.16 to 0.17 | 0.17 | 47 to 58% (no gain) |
| 119 | 1.0 | 0.35 to 0.44 | 0.33 to 0.34 | 0.15 to 0.18 | 80 to 92% |
| 970 (CGGA size) | 0.3 | 0.10 to 0.12 | 0.09 to 0.10 | 0.06 | 72 to 81% |
| 970 | 1.0 | 0.34 to 0.45 | 0.33 to 0.34 | 0.07 | 99 to 100% |

Weakest points:
- Simulated survival follows the same simple model that the correction assumes. This helps the correction.
- No IDH, grade or age in the simulation. In real glioma they are linked to the loss and to survival.
- Source and target come from the same TCGA pool, 34% loss in all cells, and only a constant lab shift was tried.
- The correction is a standard latent-label (EM) method. It is NOT new. MC-SIMEX, regression calibration and PPI were not compared.
- GLASS DNA calls come from GATK segments, not one uniform WGS test, so the reference may not be firm.
- GLASS survival files were used by Track A for another question, so GLASS is not fully untouched.
- For a weak effect (log HR 0.3) a GLASS-size test cannot show a gain.
No rule is locked. No real survival value was read. Fresh-test score unchanged: 2 PASS, 8 FAIL.
