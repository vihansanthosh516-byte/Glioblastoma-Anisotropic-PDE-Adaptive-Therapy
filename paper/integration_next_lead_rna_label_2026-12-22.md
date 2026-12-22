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
