# G-SAM public code scout

**No verified open numeric segment table or full-gene CDKN2A resolution.** Public code describes input and processing, but does not contain the numeric segment values. The cited DOI is mismatched. Crossref identifies 10.1016/j.ccell.2023.02.014 as *Tumor-infiltrating regulatory T cells as targets of cancer immunotherapy*. The [G-SAM repository](https://github.com/yhoogstrate/gsam) cites Hoogstrate et al. 10.1016/j.ccell.2023.02.019.

## Evidence and limits

- [Segment aggregation](https://github.com/yhoogstrate/gsam/blob/master/scripts/cnv/cnv_copynumber-ratio.cns_all.py) concatenates local CNVkit `.cns` files and adds identifiers. It does not supply the input data or calculate absolute copy number.
- [Target-ratio aggregation](https://github.com/yhoogstrate/gsam/blob/master/scripts/cnv/cnv_copynumber-ratio.cnr_all.py) retains chromosome, start, end, gene, depth and log2 ratio from local `.cnr` files. [Matrix loading](https://github.com/yhoogstrate/gsam/blob/master/scripts/R/cnv_matrix.R) keeps target coordinates and gene labels separately. These fields could test CDKN2A target overlap if the underlying tables and capture design were available. Neither script demonstrates uninterrupted whole-gene coverage or absolute allelic copy number.
- [Purity analysis](https://github.com/yhoogstrate/gsam/blob/master/scripts/analysis_tumor_percentage_using_cn_data_GSAM.R) reads the local segment table. [Publication methods](https://orca.cardiff.ac.uk/id/eprint/157878/1/PIIS1535610823000478.pdf) describe fitting expected diploid-mixture log2 ratios to segments, excluding segments under 5 Mb, sex chromosomes and high log2 values. The fitting states are 1, 2, 3 and 4 copies. This does not validate focal CDKN2A homozygous deletion or establish gene-wide boundaries.
- The publication lists [Zenodo 7147027](https://doi.org/10.5281/zenodo.7147027) as CNV/purity profiles and [EGA targeted exome](https://ega-archive.org/datasets/EGAD00001004593) as raw sequence data. No plots, molecular payloads or records were inspected. A profile deposit alone does not establish a downloadable numeric segment table. EGA is controlled-access and raw reads are a different artifact. No target BED or exon-level coverage manifest was found in the repository file listing. An exact panel design and segment table would be needed to verify coverage, boundaries and calibrated absolute copy numbers.

## Search log

Counts below are returned result entries displayed by the search tool, not total indexed hits. Searches were issued individually. Search snippets can conflate unrelated papers; direct code and publication methods take precedence.

| Exact query | Returned entries |
|---|---:|
| `Hoogstrate 2023 G-SAM code copy number github EORTC` | 17 |
| `10.1016/j.ccell.2023.02.014 Hoogstrate G-SAM` | 18 |
| `site:github.com/yhoogstrate/gsam CDKN2A copynumber purity` | 15 |
| `"G-SAM" "CDKN2A" "panel" copy number sequencing Hoogstrate` | 8 |
| `"Hoogstrate" "CNVkit" "panel" glioblastoma G-SAM sequencing` | 3 |
| `Draaisma 2020 G-SAM targeted exome sequencing panel CDKN2A` | 10 |
| `"Molecular evolution of IDH wild-type glioblastomas" "panel" sequencing CNVkit` | 15 |

The web tool could not open the GitHub scripts directory or Zenodo API directly. GitHub repository file metadata was obtained via the GitHub tree API. Code was read from raw GitHub URLs. The [earlier EORTC report](https://doi.org/10.1200/JCO.19.00367) is the referenced source for targeted exome sequencing. No evidence here establishes which CDKN2A exons or introns were captured in each batch.
