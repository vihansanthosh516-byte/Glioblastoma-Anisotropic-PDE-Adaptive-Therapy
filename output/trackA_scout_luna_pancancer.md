# Track A public cohort scout: pan-cancer and model-parent routes

**Date:** 2026-12-13
**Scope:** Independent sources for primary adult IDH-wildtype glioblastoma (GBM), requiring the same human tumor specimen to have bulk RNA and DNA-derived, purity-aware absolute integer copy-number segments spanning CDKN2A. No TCGA, patient-level values or outcomes, account creation, requests, or contacts were used. HCMI, GLASS, CGGA, and CPTAC are excluded.

## Search log

Initial searches were issued in four-query batches, so their output did not expose a per-query count. To resolve that limitation, every query was rerun individually. Counts below are the number of returned records, counted as citation-marker records in each individual response; they are not index totals. Result sets can change over time.

1. “AACR Project GENIE copy number RNA sequencing cBioPortal data download absolute copy number segments” — returned 20 records.
2. “Hartwig Medical Foundation public data cancer genome RNA sequencing copy number segments access research” — returned 22 records.
3. “ICGC ARGO open data RNA sequencing copy number segments GBM data access” — returned 21 records.
4. “PCAWG non TCGA glioblastoma RNA copy number segments open data” — returned 22 records.
5. “Genomics England 100000 genomes cancer data access copy number RNA sequencing research data” — returned 28 records.
6. “Cancer Moonshot Moonshot Clinical Trials Network CMI molecular data glioblastoma RNA DNA sequencing public copy number” — returned 25 records.
7. “NCI PDMR glioblastoma RNA sequencing copy number data download” — returned 18 records.
8. “NCI exceptional responders data genomic sequencing open data copy number RNA” — returned 24 records.
9. “Count Me In Project public data glioblastoma RNA sequencing copy number Broad data portal” — returned 20 records.
10. “ORIEN Avatar project data access RNA sequencing DNA copy number public data” — returned 20 records.
11. “open OHSU pediatric young adult brain tumor genomic projects RNA sequencing copy number public data” — returned 27 records.
12. “cBioPortal glioblastoma datasets non TCGA primary RNA sequencing copy number study” — returned 24 records.
13. “OHSU brain tumor genomics datasets glioblastoma RNA DNA public open data OHSU” — returned 24 records.
14. “site:cbioportal.org glioblastoma RNA-Seq copy number MSKCC 2019” — returned 12 records.
15. “PCAWG ICGC 25K glioblastoma copy number RNA sequencing matched samples open data official” — returned 18 records.
16. “ICGC ARGO glioblastoma primary tumor RNA sequencing copy number GBM donor project” — returned 25 records.

## Candidate findings

### AACR Project GENIE

Official [GENIE data page](https://aacrprojectgenie.org/data/) describes public release 20.0 (July 2026), over 289,000 sequenced samples and access through cBioPortal or Synapse. Both access routes require an account and acceptance of terms, per the source. GENIE is largely clinical-grade targeted sequencing; its public CNA products are panel-derived, discrete gene calls and some center-specific segmented calls, not a uniform absolute integer segment product. It does not provide the required same-specimen bulk RNA expression assay as a general matched assay. Thus, scale and disease filtering do not solve the RNA/DNA modality mismatch or required absolute-CDKN2A segment reference. **Blocked; not suitable without a qualifying released paired subset and absolute segments.**

Sources: [GENIE data](https://aacrprojectgenie.org/data/); [GENIE 14.0 data guide, discrete copy-number description](https://www.aacr.org/wp-content/uploads/2023/09/14.0-data_guide.pdf).

### Hartwig Medical Foundation (HMF)

HMF is the strongest technical model-parent lead: its official [data guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html) documents clinical TSV, tumor RNA-seq FASTQ, `purple.cnv.somatic.tsv`, per-gene `purple.cnv.gene.tsv`, and PURPLE purity/QC. Yet access is by reviewed institutional data-access request, GCP account, and institutional agreement; source describes the controlled procedure. Cohort is pan-cancer, primarily metastatic routine-care specimens, so qualifying primary adult GBM and untreated status are uncertain and cannot be counted from public documentation. No publicly downloadable open matched specimen roster or numeric CDKN2A segment supplement was found. **Potentially meets assays/endpoint, but controlled access and primary untreated GBM yield are blockers.**

Sources: [HMF access guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html); [HMF data requests](https://hartwigmedicalfoundation.org/data/aanvragen-data/).

### ICGC legacy and ARGO; PCAWG

ICGC 25K documents open release products for CNA and gene expression, including a public object bucket; the portal was retired and the official [data guide](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data) points to partner repositories and a 54 MB ID-to-location crosswalk. However, the open evidence reviewed does not establish that non-TCGA GBM donors have both bulk RNA and absolute purity-aware integer segments on the same primary specimen. Raw reads and potentially identifying data are controlled; ARGO molecular access is DACO-governed. PCAWG is not a clean route for this question: its relevant glioma representation appears limited/uncertain, raw data are controlled, and open PCAWG copy-number products do not by themselves establish the exact clinical/assay intersection. No individual donor data were accessed. **Open processed products merit metadata-only follow-up; no qualifying paired count established.**

Sources: [ICGC 25K data access and products](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data); [ICGC ARGO data access](https://www.icgc-argo.org/page/155/data-access); [PCAWG data resources](https://www.nature.com/collections/afdejfafdb/datasets-and-resources).

### Genomics England 100,000 Genomes Project

Official [Research Environment data description](https://www.genomicsengland.co.uk/research/data) includes cancer germline/somatic genomes and linked clinical data, but the environment is restricted to approved researchers; patient-level results cannot be exported. The program is not publicly downloadable as a processed cohort. RNA-seq is described as enrichment, not a uniformly paired assay for this cohort. No public aggregate confirms primary adult IDH-wt GBM intersection or CDKN2A segment representation. **Blocked by controlled environment, uncertain RNA availability, and no public qualifying count.**

### Count Me In (CMI)

CMI provides open harmonized gene expression quantification and controlled WES/RNA reads via GDC, with expanded clinical data in cBioPortal. The official [GDC CMI project description](https://gdc.cancer.gov/about-gdc/contributed-genomic-data-cancer-research/count-me-cmi) identifies the projects as metastatic breast, angiosarcoma, and metastatic prostate; none is GBM. Its open expression quantification is not the requested paired RNA plus tumor absolute segment product. **Excluded by cancer type and assay endpoint.**

### NCI Patient-Derived Models Repository (PDMR)

Official [PDMR information](https://dctd.cancer.gov/drug-discovery-development/reagents-materials/pdmr/materials/request-material) says public model data include WES and RNA-seq, but sequencing is from patient-derived xenografts (PDX), a human-tumor/mouse-stroma mixture with mouse reads removed. PDX-derived RNA/DNA are model specimens, not the original primary human tumor specimen; published model-parent files cannot substitute for patient-level primary-tumor paired assays. No absolute segment product established. **Blocked by model-parent substitution and endpoint.**

### NCI Exceptional Responders Initiative (ERI)

The [GDC/AWS catalog entry](https://registry.opendata.aws/exceptional-responders/) documents a small, selected exceptional-response project with open GDC-derived resources and assay types including RNA-seq, WXS, and CNV. Its cases are selected for unusual treatment response across cancer types; no public evidence found of enough primary adult IDH-wt GBM samples with matched same-specimen bulk RNA and absolute integer CDKN2A segments. Selection on response and subset-specific additional assays further limit suitability. **Data may be open, but disease/sample intersection and required reference product remain unverified; response-selected cohort also differs from the target population.**

Source: [NCI Exceptional Responders data catalog](https://registry.opendata.aws/exceptional-responders/); [NCI ERI overview](https://www.cancer.gov/about-cancer/treatment/research/exceptional-responders-initiative-qa).

### ORIEN / Avatar

ORIEN describes prospective tumor WES, RNA-seq, and longitudinal clinical data in an institutional network. The official [OSU ORIEN page](https://cancer.osu.edu/for-cancer-researchers/resources-for-cancer-researchers/orien) describes the member research network; recent overview describes centralized, controlled-access sharing. Public sources reviewed do not show an open, patient-level absolute tumor copy-segment product or qualifying GBM same-sample intersection. **Controlled consortium access and no demonstrated absolute segment release block use.**

### OHSU and open pediatric/young-adult projects

The NCI Childhood Cancer Data Catalog documents CBTN/PNOC/CHOP-linked pediatric brain tumor collections with RNA-seq and WGS at scale, including a small number of young adults. [CBTN catalog](https://datacatalog.ccdi.cancer.gov/dataset/Kids%20First%20Data%20Resource-CBTN) and [OpenPedCan paper](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giaf093/8245684) offer open processed resources, but these are pediatric/young-adult, molecularly diverse brain tumors; they do not establish an adult IDH-wt GBM cohort. OpenPedCan integrates numerous source cohorts and RNA, but source-specific same-specimen WGS-derived absolute integer segments across CDKN2A were not verified. OHSU search did not identify an open source satisfying the full adult GBM assay join; the OHSU cBioPortal result was unrelated AML. **Useful model-parent/rare-young-adult discovery lead, not an adult cohort or proven endpoint.**

Sources: [CBTN data catalog](https://datacatalog.ccdi.cancer.gov/dataset/Kids%20First%20Data%20Resource-CBTN); [Open Pediatric Cancer Project](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giaf093/8245684).

### cBioPortal outside excluded studies

The official [cBioPortal dataset listing](https://master.cbioportal.org/datasets) tabulates per-study sample counts for CNA and RNA-Seq. This is useful for candidate discovery, but the accessed index did not yield a verified non-TCGA, non-GLASS, non-CPTAC study with the full trio of primary adult IDH-wt GBM, bulk RNA, and absolute DNA-derived integer segments. In particular, cBioPortal gene-level CNA profiles usually encode discrete thresholded calls or log-ratio data; a gene-level deletion call or arm-level loss cannot establish a purity-aware whole-gene zero-copy reference. **No qualifying cBioPortal study identified from this pass.**

## Decision

No open source identified here meets the exact evidence gate. Best potential technical candidate is HMF, because it documents matched tumor RNA and PURPLE absolute segment/per-gene products; it is controlled and the adult primary IDH-wt GBM count is unknown. ICGC legacy/PCAWG and cBioPortal are the best open processed-data metadata routes, but no exact specimen-level assay join or valid absolute segment product was verified. GENIE is not a matched bulk RNA plus absolute segment resource. Model-parent collections (PDMR, pediatric/young-adult atlases) fail the original adult primary human GBM requirement.

No access request, account, contact, or patient-level data action taken. This scout used public documentation and search snippets only; a future step can inspect metadata and supplementary tables within public sources, then report aggregate eligibility counts without opening protected or patient-level outcomes.
