# Track A: every angle on the CDKN2A problem, screened (2026-12-31)

Brainstorm plus cheap screens. No expression or copy value was opened. Inputs: the [TCGA fail](trackA_tcga_transfer_result_2026-12-29.md), the [miss diagnosis](trackA_tcga_miss_diagnosis_2026-12-30.md), and Codex's [prior-art check](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/blob/codex/purity-aware-check/paper/trackA_purity_prior_art_2026-12-29.md) (verdict: partly new) and [fresh cohort screen](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/blob/codex/purity-aware-check/paper/trackA_fresh_cohort_check_2026-12-29.md) (verdict: no fresh GBM cohort cleared).

**The core block is not ideas. It is untouched GBM data with RNA plus a DNA CDKN2A call that needs nobody's reply.** So the angles split into new methods, new data and new truth sources.

## Screen
Columns: is there an untouched, public test with no reply needed; is there room above baselines; prior art (P = published, partly = partly new, ? = unchecked).

| # | Angle | Untouched public test? | Room | Prior art | Verdict |
|---|---|---|---|---|---|
| 1 | Purity-aware locus model on GBM only | No (CPTAC and TCGA spent; HCMI ≤21; GLASS, G-SAM and CGGA blocked or too small) | Yes in old-batch TCGA (frozen rule 19/32) | partly | Blocked on data |
| 2 | **Same method, tested on CPTAC non-GBM cancers** (lung squamous, head and neck, pancreas, melanoma, lung adeno and others) | **Yes.** About 1,720 single-file STAR + AscatNGS WGS pairs from the same sample on GDC (metadata count below). Same DNA workflow as A23, open access, no reply needed | Likely: purity varies widely (pancreas is low), and CDKN2A loss is common in squamous cancers, pancreas and melanoma | partly. RCANE and CNAPE are pan-cancer, but RCANE was trained on TCGA, so it is a fair rival on CPTAC | **Best data route** |
| 3 | In-silico admixture benchmark: cancer cell lines (DepMap RNA + absolute CN) mixed with normal brain (GTEx) and immune RNA at set purities | Yes, public, but synthetic | Directly tests the leftover-RNA mechanism | ? (common in deconvolution, unclear for deletion calls) | Good second test of mechanism; not patient evidence. DepMap and GTEx hosts not yet allowed here |
| 4 | Read-level truth inside RNA-seq: zero intronic and intergenic reads across the deleted span; flank allele imbalance at 9p21 | Needs BAMs, which are controlled for TCGA and CPTAC | High | partly (CaSpER, SuperFreq use allele shifts) | Blocked on controlled access |
| 5 | TCGA pan-cancer (non-GBM) as development, CPTAC non-GBM as test | Yes (about 9,280 TCGA non-GBM pairs, ASCAT3) | Same as 2 | Same as 2 | Use with 2 for development only; CNAPE and RCANE were trained there |
| 6 | MTAP whole-gene loss (PRMT5/MAT2A drug relevance) as a second target | Same as 2 | Unknown | ? | Add as a secondary endpoint, prior art first |
| 7 | Methylation-array copy number (conumee) as the RNA-free alternative | Not RNA | n/a | P | Out of scope |
| 8 | H&E or MRI to CDKN2A | No fresh labelled data | Low (Integration MRI checks failed) | P | Drop |
| 9 | p16 protein (CPTAC proteomics) | Spent in GBM | Low | P (p16 IHC is the clinical surrogate) | Drop |
| 10 | Decision and calibration layer on top of the score (finish-plan v2) | Same data block | Small (discovery replay lost yield) | partly | Drop |
| 11 | Old non-CDKN2A Track A questions (A01-A18, core vs edge, TMZ) | Screened before; all closed | - | - | Do not reopen ([ledger](trackA_restart_candidates_2026-12-11.md)) |

## Metadata count for angle 2 (GDC, 2026-12-31, primary tumors, one RNA and one DNA file per sample)
CPTAC STAR + AscatNGS:
- Adenomas and adenocarcinomas: 1,066
- Squamous cell: 275
- Gliomas (spent): 234
- Ductal and lobular: 192
- Melanoma: 184
- Other: 4

TCGA STAR + ASCAT3: 9,465 in total, including 185 GBM (spent).

Not yet applied:
- project split (CPTAC disease types group several projects)
- purity metadata
- overlap rules
- a check that no CPTAC non-GBM case shares a patient with spent cohorts

Class counts are unknown, and no values were read.

## Recommendation
Angle 2, with 3 as a mechanism check. It answers the question no current method addresses: a purity-aware RNA call of whole-gene CDKN2A loss that holds up when normal tissue dilutes the tumor. It uses the same DNA reference workflow as A23, has hundreds of untouched patients, needs nobody's reply, and includes a fair strong rival (RCANE). Development would use only spent data: CPTAC GBM, TCGA GBM and, if needed, TCGA non-GBM.

**Weakest points:**
- It moves the test outside GBM, so a pass shows the method works across cancers, not in GBM specifically.
- It is still only partly new.
- The TCGA immune signal it is built on is post hoc.

**Scope is Vihan's call.**
