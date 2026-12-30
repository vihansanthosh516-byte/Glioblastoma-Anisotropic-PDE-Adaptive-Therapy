# Why the frozen CDKN2A rule missed losses on TCGA · exploratory diagnosis (2026-12-30)

**Post hoc, on the spent TCGA-GBM test set. Nothing here can count as evidence for a rule, and nothing was refit.** Scores were rebuilt in the cloud from the 172 GDC files (md5-verified) with the frozen scorer. They reproduce the locked result: 75 of 91 losses found, 88 referred ([result](trackA_tcga_transfer_result_2026-12-29.md)). An independent read-only pass on Vihan's PC matched the score digest in `aggregate.json`.

## 1. The "build" clue is really a sequencing-batch clue
The GDC workflow build is not the cause. CPTAC training files use the same `5d8c131bb` build. What differs is the sequencing batch:

| TCGA batch (aliquot center code) | n | losses | MT share of TPM (median) | median counts | rule found |
|---|---:|---:|---:|---:|---:|
| 01 (original Broad RNA-seq, GDC build 5d8c131bb, files dated 2021) | 59 | 32 | 0.15-0.17 | 43.7 M | **19/32** |
| 41 (newer plate, e.g. A96R; GDC build 9aaeecd, files dated 2024) | 113 | 59 | 0.007-0.008 | 52 M | 56/59 |
| CPTAC training (6 files checked) | - | - | 0.028-0.039 | 25-39 M | - |

Neither TCGA batch looks like CPTAC on mitochondrial share. The center-41 libraries may be capture-based, given MT near 1%. That is unverified, because GDC lists no read-group fields for these files.

## 2. Which frozen rules broke in the old batch

| Frozen rule (buffered cutoff) | center 01: found / 32 | center 41: found / 59 |
|---|---:|---:|
| CDKN2A alone | 11 | 57 |
| constrained (primary) | 19 | 56 |
| split | 16 | 56 |
| nonlocal | 24 | 48 |
| no_context (no immune/neural terms) | 26 | 56 |
| trio (CDKN2A, CDKN2B, MTAP separately) | 29 | 58 |
| no_flank | 29 | 58 |
| locus_only | 28 | 58 |

CNAPE (CPTAC refit) found 32/32 and 57/59. RCANE (unfair, trained on TCGA) found 32/32 and 58/59. These two numbers come from the PC pass and are not in a repo file.

## 3. What the misses look like (PC pass, means of frozen model terms)
In the old batch, the 13 missed losses compared with the 19 found losses had:
- immune term M: −3.24 vs +0.28
- locus term: 3.25 vs 4.31
- flank minus locus: −2.23 vs −1.07

The 3 misses in the new batch also have M −3.16. Median log2(1+TPM) in missed vs found losses was CDKN2A 1.64 vs 0.98, AIF1 7.81 vs 6.60, and PTPRC 4.11 vs 3.17.

**Reading (a hypothesis, not shown):** a whole-gene deletion removes CDKN2A from tumor cells only, and immune and normal cells still express it. Immune-rich deleted samples therefore keep some CDKN2A RNA, and the frozen model's immune term pushes them down further. Rules that ignore context (trio, locus_only, no_flank) or that use many genes (CNAPE) held up. The old batch also detects fewer genes (about 33-34k vs 41k), so batch is mixed up with library differences.

## 4. What a fresh test would need
- **Idea:** a purity-aware rule. Treat leftover CDKN2A expression as expected from non-tumor cells, estimated from immune and neural markers, rather than penalizing those markers. Before any code: a full prior-art check, since purity-adjusted deletion calling from RNA may already be published.
- **Data:** CPTAC and TCGA are spent, HCMI has at most 21 pairs, and GLASS and G-SAM need replies. A public lead to check first is CGGA, which lists RNA-seq and WES cohorts for download. Its RNA is not GDC STAR v36, so only a format-free method (within-sample ranks) could be tested there. Overlap, CNV calls and permission are all unverified.
