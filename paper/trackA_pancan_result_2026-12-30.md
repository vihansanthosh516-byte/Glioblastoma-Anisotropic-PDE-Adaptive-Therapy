# A23-P result · simple three-gene CDKN2A-loss rule on CPTAC: PASSED, pooled, uneven across cancers

One locked run. Rules: [prereg](trackA_pancan_prereg_LOCKED_2026-12-30.md). Lock `9aa13bc`, start marker `8ab0a13`. Data: [aggregate.json](../output/trackA_pancan_test/aggregate.json), [predicted.json](../output/trackA_pancan_test/predicted.json). **CPTAC non-brain tumours are now spent for CDKN2A RNA rules. Do not rerun or retune.**

## Verdict
The frozen rule, trained only on TCGA, found **110 of 126** whole-gene CDKN2A losses while sending **222 of 1,265** patients to DNA testing first. All five pass marks were met.

| Pass mark | Result | Needed |
|---|---:|---:|
| Recall | 0.873 (95% CI 0.802-0.926) | at least 0.85 |
| One-sided 95% lower bound | 0.814 | at least 0.80 |
| Patients sent | 0.175 | at most 0.50 |
| Recall above random sending within site | 0.631 | at least 0.15 |
| Site-stratified enrichment p | 4.7e-66 | at most 0.05 |

It was close: at least 109 losses had to be found to meet both recall marks, and the rule found 110. With 108, the lower bound would have been 0.796 and the test would have failed. About half of the patients it sent had the loss (110 of 222), against 10% of all evaluable patients.

1,318 patients were listed. No RNA file was rejected. 53 mixed DNA calls were excluded.

## By cancer
Only sites with at least 15 losses and 15 kept get their own reading (rule set before the run).

| Site | Losses found | Patients sent | Own reading? |
|---|---:|---:|---|
| Lung squamous | 21/21 | 35/105 | Yes, 1.00 |
| Lung adeno | 28/29 | 44/222 | Yes, 0.97 |
| Head and neck | 19/22 | 28/97 | Yes, 0.86 |
| Skin melanoma | 26/31 | 32/133 | Yes, **0.84, below 0.85** |
| Pancreas | 9/14 | 22/123 | No, too few losses |
| Stomach | 5/7 | 23/140 | No, too few losses |
| Kidney | 2/2 | 30/219 | No, too few losses |
| Uterus | 0/0 | 8/226 | No losses |

Three of four evaluable sites reached 0.85. As the rules require, this is described as **pooled, uneven across cancers**. Pancreas (9 of 14) is a warning sign that matches development, where it was also weak.

## Rivals (descriptive only)
Fixed cutoff unless marked. The GBM-frozen rivals keep the cutoffs set on CPTAC GBM.

| Method | Same-site AUC (95% bootstrap) | Losses found | Patients sent |
|---|---:|---:|---:|
| **Trio, TCGA-trained (tested rule)** | 0.954 (0.938-0.968) | 110/126 | 222 |
| CDKN2A alone, TCGA-trained | 0.938 (0.920-0.954) | 122/126 | 346 |
| Trio, GBM-frozen | 0.947 (0.931-0.962) | 80/126 | 113 |
| CNAPE refit, GBM-frozen | 0.939 (0.912-0.963) | 78/126 | 95 |
| Genome-wide elastic net, GBM-frozen | 0.912 (0.885-0.938) | 8/126 | 12 |
| A23 constrained rule, GBM-frozen | 0.879 (0.849-0.909) | 100/126 | 523 |
| RCANE | 0.853 (0.810-0.892) | no fixed cutoff | - |
| Trio with MIX-style cutoff per site, no labels | same as trio | 125/126 | 632 |
| Trio with BG14-style cutoff per site, no labels | same as trio | 125/126 | 659 |

Same-site AUC gain of the trio, 95% bootstrap interval:
- over CDKN2A alone: 0.005 to 0.028
- over the CNAPE refit: -0.006 to 0.039, so no clear difference
- over RCANE: 0.062 to 0.144

No superiority test was locked, so these are not claims. The label-free cutoffs found almost every loss but sent half of all patients.

## Weak points
1. **Not a new method.** RNA prediction of CDKN2A loss is published (CNAPE, RCANE). The uniqueness rule is not met.
2. **A narrow pass on recall**, and uneven. Two fewer losses found would have failed the test.
3. Class counts by site were small. Only four sites could be read on their own.
4. The six cancer types also seen in training supply 124 of the 126 losses. Kidney and uterus were new types, but had 2 losses between them, so the test says almost nothing about finding losses in unseen cancer types.
5. Training truth was ASCAT3 on arrays; test truth was AscatNGS on sequencing. Either can be wrong when a sample has few tumour cells.
6. Patient overlap between CPTAC and TCGA was not checked per patient.
7. CNVkit and CopyKAT were not run. MIX and BG14 were re-implemented from the paper's description. The CNAPE rival is a refit using its gene map, not the authors' trained model.
8. This is research on stored data. It says nothing about clinical use.

## What it supports
A simple published idea, frozen in advance, carried over from TCGA to CPTAC: testing about 18% of patients first would have found about 87% of whole-gene CDKN2A losses. It is a solid transfer result and a strong baseline for any future method. It is not the new method the project still needs.
