# Track A pan-cancer route: prior art and test list (2026-12-31)

## Test list, frozen from metadata
[`src/trackA_pancan_manifest.py`](../src/trackA_pancan_manifest.py) → `output/trackA_pancan_manifest.json`, sha256 `995d13f588c2a6cf45c2ddb260751c21321671208b1294142bae19a562194123`. No RNA or copy-number value was read. Commit 6dbe0f4.

**Starting set:** 1,981 CPTAC same-sample primary tumors with one STAR RNA file and one AscatNGS file.

**Exclusions, in order:**

| Reason | Patients removed |
|---|---:|
| Brain tumors (the spent family) | 234 |
| More than one file for the sample | 26 |
| Several distinct RNA/DNA pairs for one patient | 41 |
| Files with byte-identical content under two patients (untrusted) | 8 |
| FFPE or prior treatment | 0 |

**Eligible: 1,318 patients**, all from CPTAC-3. By site:

| Site | Patients |
|---|---:|
| Lung | 335 |
| Uterus | 229 |
| Kidney | 220 |
| Skin | 151 |
| Stomach | 143 |
| Pancreas | 130 |
| Head and neck sites | 110 |

**Weak points:**
- Class counts are unknown, and it is not yet known whether each cancer type has at least 15 patients per class.
- Kidney and uterus probably have few whole-gene CDKN2A losses.
- No check of patient overlap with TCGA was possible. The CPTAC and TCGA programs collected separately, but this was not verified per patient.

## Prior art (searched 2026-12-31)
Search: abstract-level search of PubMed, bioRxiv, medRxiv and arXiv, three queries:
1. RNA prediction of CDKN2A/MTAP homozygous deletion across cancers, with purity.
2. MTAP expression classifiers for PRMT5/MAT2A selection.
3. Homozygous deletion from RNA alone, checked against DNA.

This adds to Codex's [purity prior-art note](https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/blob/codex/purity-aware-check/paper/trackA_purity_prior_art_2026-12-29.md). Only abstracts were read.

| Closest work | What it already covers | Role |
|---|---|---|
| CNAPE (Wang lab, pan-cancer TCGA) | RNA to gene copy state, including CDKN2A deep deletion, in many cancers | Required rival. Refit on spent data only |
| RCANE (2025, pan-cancer) | Genome-wide copy-number intensity from TPM, trained on TCGA | Required rival. Fair on CPTAC because it was not trained there |
| MIX, [arXiv 2612.43741](https://arxiv.org/abs/2612.43741) (verified), and BG14 | Resetting a classifier's cutoff from unlabelled scores in a new cohort | Required rival for any per-cohort cutoff. The cutoff idea alone is not new |
| RNAseqCNV, CaSpER, SuperFreq, "28 cancers" SCNA-from-RNA | Arm- or segment-level copy number from RNA | Mostly arm-level. Not a focal whole-gene call |
| MTAP or p16 immunohistochemistry (meta-analyses in brain tumors, melanoma, lung, pancreas) | The clinical surrogate for 9p21 homozygous deletion | Context only. Not on this data |
| ESTIMATE, purity pan-cancer studies | Purity from expression | Possible input feature, not a rival |

**Not found:** a method that predicts whole-gene CDKN2A (or MTAP) zero copies from bulk RNA across cancers, sets a referral cutoff with a recall target, and explicitly handles normal-cell RNA at the locus. This is an abstract-level gap, not proof of novelty. CNAPE's features may capture purity implicitly. Full-text and patent checks were not done for the pan-cancer framing.

**Weakest point of the route:** in GBM, simple rivals were already near the ceiling (fixed-cutoff trio found 87/91 losses, CNAPE refit 89/91; [idea sweep](trackA_idea_sweep_2026-12-31.md)). A pan-cancer method is worth testing only if TCGA non-brain practice data shows that those rivals miss losses in low-purity cancers. That check is running.

## Addendum 2027-01-02: close rival missed
[Keyan-Wang/mtap-rna-prediction](https://github.com/Keyan-Wang/mtap-rna-prediction) (public GitHub, files uploaded 2026-11-21; manuscript "Pan-cancer multi-omics landscape of MTAP loss..." in preparation, not found published). A three-gene L2 logistic model on MTAP, CDKN2A and CDKN2B, plus a 44-gene elastic net and deep models, trained on TCGA Pan-Cancer Atlas (GISTIC calls) with external validation on CPTAC. The target is MTAP deep deletion, not whole-gene CDKN2A loss, and there is no locked send-first recall test. Found by the project's plan review; checked from the README only, and its code and numbers were not run. Effect: the A23-P trio is a locked test of a known idea on a neighbouring target, not a first.
