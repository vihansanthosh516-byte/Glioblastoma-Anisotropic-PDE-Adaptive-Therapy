# Track A Americas cohort scout

Checked 2026-12-13. This was an anonymous metadata audit of paper methods, accession pages, file listings, and public analysis code. No assay payloads, individual patient records, or outcomes were opened. No applications, signups, or contacts. The reserved and previously scouted cohorts were excluded as leads.

## Finding

**No cohort was verified for a powered independent test.** The UCSF Mathur atlas is the strongest open-derived candidate. The paper lists both required measurement types in supplements and confirms simultaneous DNA/RNA extraction, but the cohort has at most 10 independent patients. Ghannam has an open bulk-RNA and gene-level DNA lead, with neither a coordinate segment release nor the eligible matched count verified.

## UCSF Mathur atlas

- **Cohort.** Ten patients with newly diagnosed, untreated, IDH-wildtype WHO grade 4 glioblastoma. They contributed 103 spatially mapped biopsies for multiple assays. DNA and RNA were extracted simultaneously from fresh-frozen tissue. Those facts support same-tissue provenance at collection. The released FACETS/RNA specimen intersection still requires a join, and 103 is not an independent patient count. [Study and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/)
- **DNA.** The paper explicitly provides exome-derived allele-specific FACETS results in Table S3. Public `PaperFigures.R` loads sheet 5 and uses `Patient`, `ID`, `chrom`, `start`, `end`, and `tcn.em`. Its CDKN2A code labels overlapping segments and averages totals by `ID`, so the figure logic cannot establish that the whole locus is zero-copy. The final decision still requires coordinate-level contiguous coverage, adequate CN quality, resolved build, and integer total copy. The source does not reference a minor-copy field in this sheet. The methods describe hg19 for the clinical panel and GRCh38 for the separate HATCHet purity pipeline. Neither description alone establishes the FACETS worksheet build. [Table S3 listing and exome methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/#S26) · [Public R source](https://github.com/radhikamathur/3DSpatiallyMappedGBMs/blob/master/PaperFigures.R)
- **RNA and join.** The paper identifies Table S5 as gene-wise quantile-normalized `log2(TPM + 1)` from bulk RNA-seq. `PaperFigures.R` reads sheet 2 and the Shiny source reshapes this sheet from `Gene` into a `Sample` column. Table S1 sheet 3 is the source of sample information in the figure code. Reconcile specimen keys, assay QC and independence from prior cohorts before using the resource. Confirm compatibility of the published expression normalization with the frozen scoring pipeline. [RNA methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/#S28) · [Public viewer source](https://github.com/radhikamathur/3DSpatiallyMappedGBMs/blob/master/Shiny_app_code.R)
- **Access.** PMC lists S1 (43 KB), S3 (1.7 MB) and S5 (29.5 MB) as public article supplements. Anonymous HTTP HEAD at the linked PMC endpoints returned 200 with HTML content types and approximately 1.8 KB lengths, so the requests did not independently verify XLSX delivery. Raw sequencing is controlled at EGA. Treat the processed tables as publicly listed and their workbook contents and delivery as unverified. [PMC supplement listing](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/#SM1) · [EGA study](https://ega-archive.org/studies/EGAS00001006785)

## Other routes

| Lead | Evidence and remaining blocker |
| --- | --- |
| **Ghannam, Broad / Dana-Farber ICB** | The Zenodo API resolved concept `17460015` to open CC0 release `20517473` (v3), with `gbm_icb_data.tar.gz` (4,995,423,471 bytes) and `gbm_icb_code.tar.gz` (1,324,982 bytes). The article advertises processed bulk RNA TPMs and somatic calls. Public notebook 15 loads sheet 2 of `rnaseq_counts_tpms.xlsx`. Notebook 08 loads `icb_wes_tnpair_gene_allelic_cn.maf` and `icb_wes_tonly_gene_allelic_cn.maf`, then uses the ABSOLUTE gene-level `HZ` flag as a deep-deletion code for clustering. The tracked source identified no independent ICB coordinate segment input. The article reports 95 bulk RNA specimens across the ICB cohort. The 21 newly diagnosed subjects in one figure analysis are neither an exact untreated count nor a matched WES count. Pre-ICB timing can follow earlier therapy. The tarball's member list was not exposed in the Zenodo record and was not opened. Raw WES and RNA require dbGaP approval. [Paper](https://www.nature.com/articles/s43018-026-01179-2#data-availability) · [Versioned Zenodo record](https://zenodo.org/records/20517473) · [Public code](https://github.com/getzlab/gbm_icb_manuscript) · [dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003614.v2.p1) |
| **Prins / Cloughesy neoadjuvant PD-1** | Public GEO expression for initial and expansion cohorts, both conducted in recurrent GBM. No relevant pretreatment primary DNA-segment join surfaced. [Initial GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121810) · [Expansion GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264695) · [Expansion paper](https://doi.org/10.1038/s41467-024-54326-7) |
| **Zhao, Columbia anti-PD-1** | Paper describes WES CNVkit segments, ABSOLUTE purity and ploidy, RNA analysis, and SRA `PRJNA482620`. It describes processed data as available on request. The public `gbm_columbia_2019` Datahub listing contains mutations and clinical/timeline profile filenames and lacks either qualifying assay profile. The original treatment cohort is recurrent. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6810613/) · [Datahub listing](https://github.com/cBioPortal/datahub/tree/master/public/gbm_columbia_2019) |
| **MSK Jonsson / IMPACT** | The public Datahub folder lists `data_cna_hg19.seg` and a discrete CNA profile without a bulk-expression profile. The paper uses FACETS for allele-specific co-deletion analysis. That method does not establish integer allelic states in the released segment file, and the RNA join is absent in this study listing. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6753053/) · [Datahub listing](https://github.com/cBioPortal/datahub/tree/master/public/glioma_mskcc_2019) |
| **ORIEN / Avatar** | The Demetriou report describes a 206-case glioblastoma analysis using genomic and transcriptomic data. ORIEN limits data to researchers within the network. No independent open numeric segments plus matching bulk expression package surfaced. [Study](https://doi.org/10.1093/noajnl/vdae046) · [Network access policy](https://www.oriencancer.org/contact/) |
| **AACR GENIE** | The registry offers panel-based somatic variants, discrete CNA and selected fusions. The public data guide describes discrete GISTIC/RAE-like copy values. Some contributing pipelines estimate absolute copy internally, but the documented public profile does not establish a linked bulk RNA matrix and absolute whole-gene segments. [Release overview](https://aacrprojectgenie.org/data/) · [Data guide](https://www.aacr.org/wp-content/uploads/2026/02/19.0_public_data_guide.pdf) · [GDC release](https://gdc.cancer.gov/news-and-announcements/data-aacr-project-genie-released) |
| **BC Cancer Personalized OncoGenomics (POG)** | WGS and transcriptome sequencing exist, with GBM-specific deposit records under the institutional program. Data access is through the BC Cancer DAC. Visible GBM records include recurrent disease. No independently open untreated-primary specimen roster with both processed profiles surfaced. [POG EGA study](https://ega-archive.org/studies/EGAS00001001159) · [GBM EGA record](https://www.ega-archive.org/datasets/EGAD00001016680) · [POG code and access statement](https://github.com/bcgsc/long_read_pog) |
| **USC spatial gliomas** | The paper pairs tumor/normal DNA with bulk RNA and spatial transcriptomics across 11 discovery tumors of mixed pathologies and six replication IDH-wt EGFR-positive glioblastomas. Raw data require an EGA agreement. GEO lists processed spatial data and combined `.rds.gz` products. The listing gives no evidence of a qualifying bulk-expression matrix and segment release. [Paper](https://doi.org/10.1038/s41467-025-59805-z) · [Controlled EGA dataset](https://ega-archive.org/datasets/EGAD50000001394) · [Public GEO file listing](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242352/suppl/) |
| **UCLA Nathanson parental tissues / models** | dbGaP documents matched bulk RNA and paired-end WES from resected gliomas and derived gliomaspheres/xenografts. Overall study counts combine parental tissue with models and histologies. Authorized Access applies to the sequencing files. The linked public Mendeley output is lipidomics and gives no qualifying RNA/absolute-segment pair. [dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003286.v2.p1) · [Mendeley](https://data.mendeley.com/datasets/kjtdgk3f25/4) |
| **Penn Jacob parental tumors / GBOs** | The study reports 13 parental tumor WES samples, corresponding organoids and blood controls. It compares blood-normalized copy ratios from GATK4, with no published integer allele-specific segment release identified. Bulk RNA and exome BioProjects are separate. E-utilities link counts of 85 RNA and 37 exome SRA entries mix specimen types and do not establish the exact eligible intersection. No processed paired package verified. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7556703/) · [Bulk RNA BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA595365) · [Exome BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA595366) |
| **Calgary / BC Shen BTICs and xenografts** | Parental tumor bulk RNA and DNA exist. The paper describes copy-number and LOH analysis using WGS and reports newly diagnosed and recurrent tumors. Genome and transcriptome deposits are at EGA. The open GEO record is methylation. No RNA plus allele-specific segment supplement was verified. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6754609/) · [EGA](https://ega-archive.org/studies/EGAS00001002709) · [Methylation GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128654) |
| **Mayo Vaubel PDX** | Study reports WES of 24 parental tumors compared with their PDXs. The paper describes RNA-seq from orthotopic PDX tissue, so the molecular characterization count is not a parental-tissue DNA/RNA overlap. No matching parental bulk RNA product surfaced. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7056576/) · [Mayo methods](https://www.mayo.edu/research/labs/translational-neuro-oncology/mayo-clinic-brain-tumor-patient-derived-xenograft-national-resource/pdx-characteristics/genomic-methods) |
| **Ivy GAP and NY-GGC** | Ivy GAP advertises anatomical RNA profiles, with no qualifying matched DNA segment release in its downloads. NY-GGC's matched WGS/RNA feasibility paper directs data requests to its corresponding author. No anonymous derived package surfaced. [Ivy downloads](https://glioblastoma.alleninstitute.org/static/download) · [NY-GGC paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6485090/) |
| **GSE229966 and Latin American search hits** | GSE229966 has several matched assays but the main cohort comprises patient-derived GBM stem-like lines. Its GEO listing identifies a RAW archive and readme. Brazil/Mexico country queries surfaced a Latin American mutational profiling study spanning mixed diagnoses, with no verified matched bulk RNA and absolute segment release. Coverage of Latin America here was limited. [Model paper](https://doi.org/10.1038/s41467-024-48053-2) · [GEO listing](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229966/suppl/) · [Latin American study](https://doi.org/10.1038/s41598-025-06129-z) |

## Exact web search log

Each query ran separately. Returned counts are citation-marked results surfaced by the web tool, including clearly irrelevant entries and repeated articles across queries. The tool did not expose index totals for any query. Direct article reads and API metadata requests are separate from these search counts.

| Exact query | Returned | Index total |
| --- | ---: | --- |
| `glioblastoma North America untreated primary tumor whole exome RNA sequencing copy number segments FACETS ASCAT data availability RNA expression` | 14 | Unavailable |
| `glioblastoma primary tumor derived xenograft parental tumor whole exome RNAseq matched tumor copy number segments Mayores Mayo GSE` | 12 | Unavailable |
| `Ghannam glioblastoma immunotherapy Zenodo 17460015 data availability code FACETS RNA sequencing` | 18 | Unavailable |
| `Prins Broad glioblastoma bulk RNA whole exome RNAseq FACETS Zhang Zhao copy number data access` | 15 | Unavailable |
| `Personalized OncoGenomics glioblastoma BC Cancer RNA whole genome absolute copy number segments GEO Zenodo EGA` | 19 | Unavailable |
| `UCSF glioblastoma primary whole exome RNA sequencing gene expression CNV sample dataset bulk RNA UCSF500` | 20 | Unavailable |
| `Memorial Sloan Kettering glioblastoma FACETS RNA sequencing glioma expression cBioPortal primary` | 16 | Unavailable |
| `ORIEN glioblastoma WES RNAseq Glioblastoma absolute copy number data public dbGaP Synapse` | 15 | Unavailable |
| `AACR Project GENIE glioblastoma RNA sequencing copy number continuous segments public` | 21 | Unavailable |
| `"17460015" glioblastoma files Ghannam genomic expression gene CNV` | 18 | Unavailable |
| `"Tumor transcriptional state predicts survival" "Data availability" Zenodo dbGaP Ghannam` | 13 | Unavailable |
| `"Comprehensive genomic profiling of glioblastoma tumors" RNA exome data availability accession Shen BTIC` | 13 | Unavailable |
| `"Pervasive structural heterogeneity rewires glioblastoma" GSE229966 tumor tissue cell line organoid WGS` | 15 | Unavailable |
| `"Profiling the molecular and clinical landscape" ORIEN glioblastoma data available request processed RNA sequencing` | 14 | Unavailable |
| `Personalized OncoGenomics BC Cancer public processed gene expression CNA segment data cBioPortal POG cohort whole genome` | 17 | Unavailable |
| `Prins Cloughesy glioblastoma Zhao anti PD-1 genomic DNA RNA sequencing data availability genomic landscape 2019` | 16 | Unavailable |
| `"A Patient-Derived Glioblastoma Organoid Model and Biobank" WES RNA-seq GSE sample availability Jacob Song` | 16 | Unavailable |
| `"CDKN2A deletion remodels" Minami data availability glioblastoma RNA exome R GitHub Mendeley` | 17 | Unavailable |
| `"glioblastoma" "allele-specific" "RNA-seq" "data availability" FACETS Sequenza PureCN copy number derived primary` | 15 | Unavailable |
| `"41467-024-48053-2" "primary" "WGS" "cell lines" glioblastoma` | 0 | Unavailable |
| `"A Patient-Derived Glioblastoma Organoid Model and Biobank" "copy number" "Data" FACETS CNVkit` | 18 | Unavailable |
| `"17460015" Ghannam "primary" "copy number" oncopanel RNA GBM` | 3 | Unavailable |
| `"phs003286" glioma supplementary RNA expression copy number CNVkit model patient` | 15 | Unavailable |
| `Brastianos glioblastoma copy number RNA expression absolute published segments untreated data GEO` | 18 | Unavailable |
| `glioblastoma paired tumor WES RNA-seq GEO supplemental absolute copy number CDKN2A primary IDH wildtype US sequencing NIH` | 13 | Unavailable |
| `"GSE229966" "copy number"` | 5 | Unavailable |
| `glioblastoma newly diagnosed "FACETS" "RNA-seq" "copy number" dataset github supplementary colorectal excluded` | 14 | Unavailable |
| `Ivy Atlas GBM exome DNA copy number segments Allen glioblastoma RNA ontology dbGaP absolute` | 13 | Unavailable |
| `"Tumor transcriptional state predicts survival" "absolute" "RNA" Ghannam` | 13 | Unavailable |
| `"Tumor transcriptional state predicts survival" "newly diagnosed" "RNA" Ghannam` | 12 | Unavailable |
| `"Tumor transcriptional state predicts survival" "request" "17460015"` | 1 | Unavailable |
| `"Jacob" "CNVkit" "glioblastoma organoid" copy number exome NCBI` | 16 | Unavailable |
| `"Sequencing and curation strategies for identifying candidate glioblastoma treatments" data availability RNA DNA` | 15 | Unavailable |
| `"Resolving spatial subclonal genomic heterogeneity" gliomas data availability bulk RNA copy number segments` | 15 | Unavailable |
| `Chen day Zhao glioblastoma DNA RNA POG "gene expression" supplemental "copy number" glioblastoma 2024` | 15 | Unavailable |
| `"glioma_mskcc_2019" datahub meta_cna_seg FACETS RNA expression profiles` | 15 | Unavailable |
| `ORIEN "Demetriou" glioblastoma data access consortium "available" WES 2024 dbGaP` | 11 | Unavailable |
| `"Sequencing and curation strategies" "dbGaP" glioblastoma PRJNA data` | 13 | Unavailable |
| `"glioblastoma tumors, BTICs, and xenografts" "data" EGA GEO copy number BIC-seq Shen Sahl` | 9 | Unavailable |
| `"A Patient-Derived Glioblastoma Organoid Model and Biobank" "copy number" "FACETS" "Control-FREEC"` | 0 | Unavailable |
| `"A Patient-Derived Glioblastoma Organoid Model and Biobank" "GSE" "GBOs" WES CNV data availability` | 2 | Unavailable |
| `"Pervasive structural heterogeneity rewires" "cell lines" "stem" "3D"` | 15 | Unavailable |
| `"Glioblastoma evolution and heterogeneity from a 3D whole-tumor perspective" "FACETS" "dbGaP" Shiny EGA copy number RNA` | 7 | Unavailable |
| `"Immune and genomic correlates of response to anti-PD-1" "Data availability" dbGaP "copy number" Zhao` | 18 | Unavailable |
| `"Neoadjuvant anti-PD-1 immunotherapy" "data availability" GEO GSE121810 Cloughesy Prins copy number` | 18 | Unavailable |
| `ORIEN Avatar oncology research information exchange network request data access data use agreement RNA sequencing public` | 17 | Unavailable |
| `"PMC7556703" "PRJNA595365" "copy number" "Segmentation"` | 0 | Unavailable |
| `"A Patient-Derived Glioblastoma Organoid Model" "DNAcopy" copy number genomic data Jacob` | 9 | Unavailable |
| `"s41591-019-0349-y" Github "RNA" glioblastoma zhao supplementary` | 19 | Unavailable |
| `"glioblastoma" "Poisson" paired "RNA" "copy number" Mayo "17" xenograft Vaubel parental GEO` | 16 | Unavailable |
| `Brazil glioblastoma primary tumor cohort whole exome and bulk RNA sequencing GEO allele specific copy number` | 11 | Unavailable |
| `Mexico glioblastoma primary tumor cohort whole exome bulk RNA sequencing copy number GEO data availability` | 11 | Unavailable |
| `"PRJNA595366" "copy number" Jacob "exome" open SRA` | 0 | Unavailable |
| `"NY-GGC" "data are available" glioblastoma sequencing Schadt NYGC` | 14 | Unavailable |
| `"Glioblastoma evolution and heterogeneity" Mathur "FACETS" "Shiny"` | 9 | Unavailable |
| `"EGAS00001001159" "processed" "data access" Personalized OncoGenomics` | 16 | Unavailable |
| `"Table S3. Genomic characterization" "Table S5. Transcriptome analysis" Mathur glioblastoma` | 12 | Unavailable |
| `"Genomic characterization" "FACETS" "Glioblastoma evolution and heterogeneity" "Table S3" Mathur` | 4 | Unavailable |
| `"Glioblastoma evolution and heterogeneity from a 3D whole-tumor perspective" patients newly diagnosed untreated 10 tumor Table S3 genomics` | 15 | Unavailable |
| `Mathur 3D Glioblastoma "Supplemental information" "Transcriptome analysis" "FACETS" Cell mmc` | 12 | Unavailable |
| `"PMC10832360" "Table S1" "patients" "untreated" Mathur primary recurrent` | 0 | Unavailable |
| `"Glioblastoma evolution and heterogeneity from a 3D whole-tumor perspective" "copy number" "Table S3"` | 8 | Unavailable |
| `"NIHMS1950746-supplement-Table_S3.xlsx"` | 0 | Unavailable |
| `"NIHMS1950746-supplement-Table_S5.xlsx"` | 0 | Unavailable |
| `"S-EPMC10832360" glioblastoma BioStudies supplement` | 0 | Unavailable |
| `Mathur Glioblastoma 3D whole tumor Cell 10.1016 j.cell 2023 supplements RNA WES` | 16 | Unavailable |

Direct metadata sources included [Zenodo record API](https://zenodo.org/api/records/17460015), [Ghannam source tree](https://api.github.com/repos/getzlab/gbm_icb_manuscript/git/trees/master?recursive=1), public Mathur R scripts and PMC article links, the two cBioPortal study folder listings above, GEO FTP directory listings, and the NCBI E-utilities `bioproject_sra` link counts for the two Penn BioProjects. All results are bounded by the records inspected and may change with release updates.
