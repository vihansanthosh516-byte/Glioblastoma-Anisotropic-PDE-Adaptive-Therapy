# Track A Hu cohort audit

Checked 2026-12-13. Metadata-only scout. No patient records or assay values were opened or reproduced. No access requests, outside contacts, signups, or Git changes were made.

## Decision

Hu et al. (2023) is a strong *candidate for follow-up*, not a verified eligible test cohort. The paper reports spatially matched regional biopsy, WES, and RNA-seq in 68 mixed high-grade glioma (HGG) patients. Yet the public evidence reviewed does not establish how many independent adult, primary, IDH-wildtype GBM patients have the same-specimen RNA and WES data, and no public coordinate-level, gene-spanning, integer absolute-CN segment table was confirmed. This fails the stated frozen data gate for now.

## Primary-source evidence

- The article reports 313 spatially matched biopsies from 68 HGG patients, with 302 WES and 158 RNA-seq samples after QC. It reports 269 IDH-wildtype biopsy samples and 44 IDH-mutant samples. These are biopsy counts, not independent patient counts; assay overlap and the eligible patient intersection are not reported as a verified count in the text reviewed. [Nature Communications article](https://www.nature.com/articles/s41467-023-41559-1) · [PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10539500/)
- Sampling was spatially mapped to contrast-enhancing and non-enhancing regions, median four samples per tumor. The report says pre-operative MRI and intraoperative biopsy navigation. That supports primary-surgery context but does not by itself document the frozen treatment-naïve status and WHO-defined primary IDH-wt GBM status for every candidate.
- Methods state somatic CN and tumor purity were estimated from WES with PureCN; GISTIC2 was then used to integrate results and identify recurrent altered regions. That method does not prove a public gene-wide absolute segment reference. Neither an integer absolute-copy field nor start/end segment coordinates across the full CDKN2A locus were verified in the inspected public materials.
- Data availability states WES and RNA-seq are publicly accessible through Synapse project [syn52256644](https://www.synapse.org/#!Synapse:syn52256644). A read-only Synapse entity metadata request returned project title “Multi-regional genomic profiling of high-grade glioma,” created 2023-08-07 and modified 2023-09-28. File inventory, specimen join fields, access flags, and actual file-level contents were not verified.
- The public [GitHub repository](https://github.com/HuLiLab/Multi-Regional-GBM-Imaging-and-Genetics) is analysis code/input, not an evident sequencing release. Its public tree lists code, imaging ROI coordinates, figure input CSVs, and one MRI example JSON. GitHub API reported no releases. This does not establish that the promised Synapse assays are unavailable; it leaves their usable file-level shape unresolved.

## Supplement and release metadata

Checked publisher-hosted supplementary workbooks by reading workbook/sheet titles and first-row headers only. No body cells, sample rows, or assay values were read. MOESM9 and MOESM10 each expose sheets `Data Dictionary` (`Term`, `Definition`) and `Data` (first visible header cell `GPM`; remaining visible cells blank in row 1). MOESM11 exposes `Sheet1` (`Figures`, `sample size`). These generic/source-data sheets do not establish the specimen-level RNA/WES intersection or absolute segment endpoint. The remaining large supplementary workbooks and Synapse file inventory were not header-verified; therefore no conclusion about their contents is drawn.

Publisher workbook links: [MOESM9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41559-1/MediaObjects/41467_2023_41559_MOESM9_ESM.xlsx), [MOESM10](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41559-1/MediaObjects/41467_2023_41559_MOESM10_ESM.xlsx), [MOESM11](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41559-1/MediaObjects/41467_2023_41559_MOESM11_ESM.xlsx).

## Other Hu releases and adjacent multi-omic series

- No separate public Hu WES/RNA release or versioned Zenodo data release surfaced in the searches. The article names Synapse and its GitHub analysis repository; public metadata inspected supports that distinction. The December 2023 preprint “Revealing the biology behind MRI signatures in high grade glioma” points to the same Synapse project and repository, so it is not an independent cohort/release. [Preprint record](https://www.medrxiv.org/content/10.1101/2023.12.08.23299733v1)
- Search results also returned multi-region/spatial series such as Webb/Lee GSE242352, CARE, MOSAIC, Lee multisector sequencing, and IDH-wt multiregion WES. They are not Hu releases. Existing scout reports flag limitations: controlled raw sequencing, single-nucleus/spatial-only expression, mixed/recurrent diagnosis, or no verified absolute segment table. [Earlier multi-region scout](trackA_scout_luna_multiregion.md)
- No alternate series was promoted to an eligible dataset during this focused Hu audit. A second-pass, metadata-only inspection of Synapse's file inventory and remaining supplementary workbook headers could resolve whether Hu is salvageable; until then do not count it as independent validation data.

## Search log

Search tool returns capped surfaced citations per batch; counts below are returned citation results, not unique records or total index hits.

| Exact query | Returned hits |
|---|---:|
| `Hu 2023 Integrated molecular and multiparametric MRI mapping glioblastoma Nature Communications supplementary information source data PureCN` | 18 |
| `s41467-023-41559-1 supplementary information source data xlsx` | 18 |
| `syn52256644 Hu multi regional glioblastoma file data Synapse` | 18 |
| `github HuLiLab Multi-Regional-GBM-Imaging-and-Genetics data` | 18 |
| `Hu "Integrated molecular and multiparametric MRI mapping" Synapse WES RNA segments copy number` | 18 |
| `"Multi-regional genomic profiling of high-grade glioma" Synapse files` | 18 |
| `"syn52256644" Hu WES RNA sequencing` | 18 |
| `"Integrated molecular and multiparametric MRI" GEO SRA accession Hu 2023` | 18 |
| `Hu Leland 2023 high-grade glioma WES RNA sequencing Synapse other data release` | 18 |
| `Hu 2023 integrated molecular multiparametric MRI mapping high-grade glioma PureCN Synapse source data` | 18 |

## Limitation

The core public accession is asserted by the paper, but exact sample linkage and the data files needed to freeze CDKN2A CN status remain unaudited. No public evidence here supports a patient-level eligible N. Keep Hu at “promising, gate unverified”; do not infer values from figures, gene-level calls, or assay totals.
