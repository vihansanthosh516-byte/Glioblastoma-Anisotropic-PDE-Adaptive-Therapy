# Track A public release scout — latent consortium leads

Checked 2026-12-14. Scope was article and repository metadata, public file listings, and code repository listings. No patient-level data, raw assays, individual metadata, or outcome values were opened. No access requests or contacts were made. TCGA and CPTAC are excluded.

## Result

No reviewed lead proves a public same-specimen bulk RNA and integer absolute DNA copy-number segment pair covering all of CDKN2A in adult untreated primary IDH-wildtype GBM. The strongest new leads have real paired assays but lack a demonstrated public numeric segment export.

## Leads

| Source | Evidence and remaining gap |
| --- | --- |
| [East Asian GBM, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432365/) | Reports 367 adult GBMs, 183 WES, 258 bulk RNA-seq and 46 patients with both assays. Reported overlap is patient-level, and eligibility and same-specimen identity remain unverified. The article discusses recurring arm-level SCNAs. Its [code repository](https://github.com/EASGBM/Genomic-Landscape-and-Immunological-Profile-of-EAS-GBM) lists R scripts and README, not a segment or RNA matrix release. The article directs WES/RNA sequencing to NGDC and code to [Zenodo](https://doi.org/10.5281/zenodo.15383267). No public integer segments with build and full-gene coverage were demonstrated. |
| [Mayo multi-sampling, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13550674/) | Six treatment-naïve newly diagnosed IDH-wt GBMs, with intended WES and bulk RNA on multiregion tissue. Some samples lacked sufficient material for every assay. Methods describe PureCN for purity and PatternCNV gene-level log2 ratios, which are not integer absolute segments. The [supplement](https://academic.oup.com/neuro-oncology/article/28/9/2136/8708331) is listed as an 8.8 MB ZIP. Sequencing data are available upon request per the paper. Numeric absolute segment and bulk matrix releases were not established. |
| [CGGA download](https://cgga.org.cn/download.jsp) | The page says it was updated 2026-11-30. It lists mRNAseq_693 and mRNAseq_325 expression products, WESeq_286 mutation data, and separate spatiotemporal transcriptome and WES cohorts. The latter list 141 longitudinal and 67 spatial RNA samples, and 10 longitudinal and 67 spatial WES samples. Equal spatial counts do not prove sample matching. The download page does not list an absolute segment export. The [other-data page](https://cgga.org.cn/download_other.jsp) lists TCGA and REMBRANDT expression, excluded here. [WESeq_286 EGA](https://www.ega-archive.org/datasets/EGAD00001006445) is sequencing data, not a public absolute-segment product. |
| [CARE 2025 architecture](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081307/) and [longitudinal CARE](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081298/) | De-identified somatic/CNA calls and genomic analysis tables are advertised on [Synapse](https://www.synapse.org/care_glioblastoma). Processed RNA products described are single-nucleus, not tissue bulk RNA. The [analysis repository](https://github.com/dravishays/GBM-CARE-WT) and [CARE/GLASS DNA pipeline](https://github.com/Kcjohnson/care-glass) confirm DNA processing and single-nucleus download routes. No qualifying bulk RNA join or absolute whole-CDKN2A segment table was established. |
| [GENIE releases](https://aacrprojectgenie.org/data/) | The public registry is described as clinical-grade targeted sequencing. The BPC page lists NSCLC, CRC, breast, pancreatic, prostate and bladder releases, plus other phase-2 cancer types, with no CNS BPC release listed. The [genieBPC code](https://github.com/GENIE-BPC/genieBPC) describes analytic cohorts. No public paired bulk RNA and integer segment product was identified. Registry access requires an account and terms agreement. |
| [UPenn radiogenomic/spatiogenomic study, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11873127/) | Public imaging collection and [figure source data](https://doi.org/10.6084/m9.figshare.28243670) are described. Authors state raw genomic variables cannot be distributed and derived mutation status is available on reasonable request. No qualifying public RNA/absolute segment pair established. |
| [Spatial GBM atlas, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13031279/) | Public processed spatial and single-cell products are listed at [Zenodo Xenium](https://doi.org/10.5281/zenodo.17622242), [Zenodo Visium](https://doi.org/10.5281/zenodo.17572905) and [UCSC Cell Browser](https://cells.ucsc.edu/?ds=multiomic-gbm). These do not establish a bulk RNA matrix or matched DNA absolute segments. |
| [GBM-space, 2026](https://www.nature.com/articles/s41586-026-11234-8) | Primary IDH-wt GBM single-nucleus and spatial atlas with selected WGS microbiopsies. [WGS EGA record](https://ega-archive.org/datasets/EGAD00001016155) and [portal](https://www.gbmspace.org/) do not establish public same-specimen bulk RNA plus absolute DNA segments. [Companion paper](https://www.nature.com/articles/s41586-026-11177-0) describes single-nucleus RNA and ATAC. |
| [Korean pharmacogenomic study, 2023](https://doi.org/10.1186/s13073-023-01165-8) | Main cohort reports 57 WES and/or targeted sequencing specimens and 34 tissue RNA-seq specimens. Supplement Table S3 is described as CNA by WES and/or RNA-seq. Methods use gene-level median-centered log2 ratios and categorical calls, including RNA-predicted calls. These cannot establish integer DNA absolute segments. Newly sequenced data are deposited at [EGA](https://ega-archive.org/studies/EGAS00001006989). This is a previously relevant CNAPE-related lead. |

## Search log

Each query ran separately. Counts are unique search/news records surfaced in the tool response, including irrelevant hits and repeats across queries. The tool did not expose total indexed hits. Direct page opens and in-page finds are not search queries.

| Exact query | Returned |
| --- | ---: |
| `2026 glioblastoma primary bulk RNA sequencing absolute copy number segments supplementary data dataset` | 17 |
| `2025 2026 glioblastoma integrated genomic transcriptomic profiling copy number segments data availability supplementary` | 18 |
| `AACR GENIE BPC CNS glioblastoma RNA sequencing copy number segments public release expression` | 18 |
| `glioblastoma national precision oncology program RNA sequencing copy number segments open data 2026` | 20 |
| `glioblastoma multiomics atlas 2026 whole genome RNA sequencing copy number supplementary data Zenodo` | 16 |
| `glioblastoma primary RNA sequencing allele specific copy number supplementary data ASCAT cohort 2025` | 16 |
| `AACR GENIE BPC CNS glioblastoma release data expression copy number segment RNA sequencing cBioPortal 2026` | 18 |
| `CGGA glioblastoma copy number segment absolute RNA sequencing data download mRNA 693 SNP` | 19 |
| `Chinese Glioma Genome Atlas glioblastoma whole exome RNA sequencing copy number segments matched 2025 data availability` | 18 |
| `glioblastoma primary tumor RNA sequencing WGS copy number data portal 2026 consortium downloadable` | 20 |
| `glioblastoma RNA sequencing absolute copy number segments supplementary table 2025 2026 patient primary ASCAT` | 14 |
| `glioblastoma multiomics data release 2026 WGS RNA copy number gene segments supplementary atlas Germany Japan` | 17 |
| `"Multi-sampling allows intra-tumoral heterogeneity querying" glioblastoma data availability RNA copy number` | 15 |
| `"The radiogenomic and spatiogenomic landscapes of glioblastoma" data availability copy number RNA` | 18 |
| `"A spatially resolved human glioblastoma atlas" data availability whole genome sequencing bulk RNA` | 18 |
| `"The multilayered transcriptional architecture of glioblastoma ecosystems" data availability copy number bulk RNA` | 18 |
| `"Deciphering the longitudinal trajectories of glioblastoma ecosystems" data availability DNA RNA` | 18 |
| `"GENIE" "BPC" "CNS" glioblastoma data release RNA sequencing` | 18 |
| `"CGGA" "copy number" "WES" "RNA-seq" segments download glioma` | 18 |
| `"glioblastoma" "absolute copy number" "RNA-seq" "supplementary" 2026` | 17 |
| `glioblastoma proteogenomic landscape "copy number" "RNA-seq" supplementary data 2025 Chinese cohort` | 16 |
| `glioblastoma proteogenomic characterization "copy number" "RNA-seq" supplemental data segments Korean` | 17 |
| `glioblastoma "absolute copy number" "RNA-seq" "supplementary table" cohort -TCGA -CPTAC` | 18 |
| `glioblastoma "copy number segments" "RNA-seq" "supplementary" -TCGA -CPTAC` | 18 |
| `glioblastoma "allele-specific copy number" "bulk RNA" data GitHub` | 18 |
| `glioma "absolute copy number" "RNA-seq" data availability ASCAT supplementary` | 18 |
| `glioblastoma "facets" "RNA-seq" "supplementary data" primary cohort -TCGA` | 18 |
| `glioblastoma "ASCAT" "RNA sequencing" "segments" data github` | 18 |
| `"Genomic landscape and immunological profile of glioblastoma in East Asian patients" data availability RNA copy number` | 18 |
| `"Pharmacogenomic profiling reveals molecular features of chemotherapy resistance in IDH wild-type primary glioblastoma" data availability copy number` | 18 |
| `"Multi-sampling allows intra-tumoral heterogeneity querying" data availability sequencing accession` | 15 |
| `"glioblastoma" "East Asian patients" "copy number" "RNA" data availability 2025` | 12 |
| `"radiogenomic and spatiogenomic landscapes" data availability copy number RNA sequencing` | 18 |
| `"multilayered transcriptional architecture" "data availability" glioblastoma copy number` | 18 |
| `"longitudinal trajectories of glioblastoma ecosystems" "data availability" DNA` | 18 |
| `"CGGA" "copy number" "segments" glioma ASCAT download` | 17 |
| `"CARE" "glioblastoma" "bulk RNA-seq" "copy number" consortium 2025` | 13 |
| `"CARE IDH-wildtype" "bulk RNA" copy number Synapse` | 16 |
| `"CARE GBM" "absolute" "copy number" segments Synapse` | 13 |
| `"Genomic landscape and immunological profile of glioblastoma in East Asian patients" "copy number" segments` | 13 |
| `"Genomic landscape and immunological profile of glioblastoma in East Asian patients" supplementary table copy number` | 18 |
| `"Chinese Glioma Genome Atlas" "copy number" "segments" WES` | 17 |
| `"GENIE" "CNS" "BPC" glioma project cohort release data` | 18 |
