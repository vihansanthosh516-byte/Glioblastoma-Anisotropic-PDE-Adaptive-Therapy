# Track A repository and BioStudies follow-up

Checked 2026-12-13. Metadata-only discovery using repository REST APIs, file manifests and GitHub repository trees. No supplementary workbook/data payloads, individual patient values, assay results, raw outcome data, accounts, applications or contacts were accessed. Excluded GLASS/Synapse and restricted sources. Queries and API responses are bounded snapshots; search ranking and live repositories can drift.

## Finding

No additional cohort was verified with open, machine-readable absolute tumor copy-number segments plus matched bulk RNA from the same eligible adult primary GBM specimens. The API follow-up resolves a delivery caveat for the already known Mathur candidate: EBI BioStudies exposes its actual supplement names and sizes. That confirms that the processed FACETS and bulk-RNA tables are publicly listed, but not that their sample join, reference genome, per-gene absolute state, quality or independence gates pass. The cohort has ten patients in the paper, hence cannot supply a powered independent test on its own.

## EBI BioStudies: direct accession and file manifests

Correct API route: `https://www.ebi.ac.uk/biostudies/api/v1/studies/{accession}` and `/files`; `/info` returns public FTP/HTTP roots. An initial `.../studies?query=glioblastoma` route returned HTTP 404. Corrected `/search?query=glioblastoma` returned HTTP 200 but 18,753 indexed hits (first 100 included reviews and cell-line studies); phrase searches using `title=` also returned implausibly large totals and unrelated first pages. This search endpoint was not treated as a cohort census. Direct accession lookups below did return verifiable file manifests.

| BioStudies accession | File listing returned by `/files` | Assessment from metadata only |
| --- | --- | --- |
| `S-EPMC10832360` (Mathur, 3D whole-tumor spatial GBM) | HTTP 200; 10 files. `NIHMS1950746-supplement-Table_S1.xlsx` 44,031 B; `Table_S2.xlsx` 821,717 B; `Table_S3.xlsx` 1,802,295 B; `Table_S4.xlsx` 2,035,219 B; `Table_S5.xlsx` 30,904,255 B; `Table_S6.xlsx` 95,883,578 B; `Table_S7.xlsx` 33,527,617 B; `Table_S8.xlsx` 30,086 B; plus PDF 11,044,376 B and video 120,187,473 B. `/info`: public, 10 files. | Table S3 and S5 are actual public workbook entries, consistent with reported FACETS and bulk RNA supplements. No workbook contents read. Table S3's build, CN quality, total/minor-copy schema and same-sample join still need a safe metadata/schema-only audit. At most 10 people, not an adequate powered confirmation cohort. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/) · [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC10832360/files) |
| `S-EPMC7556703` (Penn patient-derived GBM organoid study) | HTTP 200; 14 supplements: XLSX supplements 9–14 (18,373; 320,708; 35,995; 14,916; 110,219; 44,039 B), seven PDFs, and a video. `/info`: public, 14 files. | Public supplement package exists, but filenames alone do not identify a matched absolute allele-specific segment matrix or bulk-RNA matrix. Paper's parental tumor WES/RNA accession counts and model mix do not establish specimen eligibility. No files read. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7556703/) · [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC7556703/files) |
| `S-EPMC6810613` (Columbia anti-PD-1 GBM study) | HTTP 200; one `NIHMS1017656-supplement-Supplemental_tables.xlsx`, 81,162 B. `/info`: public, one file. | Supplement workbook existence verified; cohort is recurrent anti-PD-1 context per prior audit and does not establish eligible untreated primary cases. No file contents read. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6810613/) · [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC6810613/files) |
| `S-EPMC6485090` (NY-GGC feasibility paper) | HTTP 200; `items=[]`; `/info`: public, zero files. | No supplement files hosted under this accession. Article routes data requests through authors; not an open processed cohort. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6485090/) · [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC6485090/files) |
| `S-EPMC6754609` (Shen BTIC/xenograft study) | HTTP 200; five files: supplement PDF 3,044,302 B; four XLSX files 498,863; 583,981; 477,064; 59,357 B. `/info`: public, five files. | Public supplements exist, but filename metadata cannot establish the required same-primary-tissue bulk RNA + absolute segments specimen pair; study includes BTICs/xenografts. No contents read. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6754609/) · [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC6754609/files) |
| `S-EPMC7771338` (accession checked as a cross-check) | HTTP 200; one XLSX supplement, 22,047 B. | Accession was not tied to a qualifying cohort in this audit; one workbook name alone is not evidence of endpoint eligibility. No contents read. [BioStudies API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC7771338/files) |

## Repository API checks

### Zenodo

Queried `GET https://zenodo.org/api/records/?q={url-encoded exact query}&size=10`; logged API `hits.total`, returned 10 records, access right, title and file keys. The `total` values are broad matching-document hits, not qualifying cohorts; top results were noisy.

| Exact query | API hits.total | Returned metadata result |
| --- | ---: | --- |
| `glioblastoma FACETS bulk RNA` | 169,244 | 10; examples include a GBM immune-signature code archive, a GBM cell-line RNA dataset, and irrelevant results. No paired absolute segment + bulk-RNA primary specimen release among inspected top ten. |
| `primary glioblastoma FACETS RNA-seq` | 235,667 | 10; top results largely unrelated repositories/tutorial data; no qualifying release among inspected top ten. |
| `glioblastoma ASCAT RNA-seq segments` | 104,075 | 10; top results largely non-GBM or single-cell/cell-line content; no qualifying release among inspected top ten. |
| `glioblastoma absolute copy number segments RNA sequencing` | 522,860 | 10; includes a GBM cell-line RNA dataset and single-cell GBM data, neither satisfying same primary specimen + absolute segments. |

The unusually large totals and mismatched first page show this endpoint's full-text matching is not a denominator for this question. Records were not opened beyond API metadata/file keys; no file data downloaded.

### Figshare

POSTed JSON `{ "search_for": "..." }` to `https://api.figshare.com/v2/articles/search`.

| Exact `search_for` | Returned | Result |
| --- | ---: | --- |
| `glioblastoma` | 10 | Recent records mostly unrelated figures/tables; no qualifying assay package in the returned slice. |
| `glioblastoma RNAseq copy number` | 3 | Springer's supplementary table for an unrelated mouse study and two EGFR biomarker supplemental tables. |
| `glioblastoma FACETS` | 10 | Mostly figures and cell-model material; no absolute segment and bulk-expression package. |
| `glioma ASCAT` | 0 | No result. |

Followed the actual article file API for Figshare article `22469820`: HTTP 200, title “Supplementary Table S1 from Comparison of Biomarker Assays for EGFR: Implications for Precision Medicine in Patients with Glioblastoma,” one XLSX file (21,021 B). This is an assay-comparison supplement, not a segment-expression cohort release. No file contents read.

### Dryad

`GET https://datadryad.org/api/v2/search?query=glioblastoma%20copy%20number%20RNA-seq` returned HTTP 200, `count=20`. First ten were unrelated contemporary ecology, biology and engineering datasets; no candidate in that returned page. The initially tried host `api.datadryad.org` failed DNS resolution (`No such host is known`); corrected host is `datadryad.org`. Search response ordering provides no exhaustive negative proof.

### Mendeley Data

`GET https://api.mendeley.com/datasets?query=glioblastoma` returned HTTP 401 Unauthorized without credentials. No account or sign-in attempted. Public metadata search could not be verified through this API; make no claim that Mendeley lacks a candidate.

### OSF

`GET https://api.osf.io/v2/nodes/?filter[title]=glioblastoma&page[size]=10` returned HTTP 200 and a first result titled “Analysis plans, code and results: p53 target genes in glioblastoma myeloid and malignant cells”; its description says this is secondary analysis of public data, with no primary data redeposited. `filter[text]` returned HTTP 400 for both `glioblastoma` and `glioblastoma data RNA sequencing`. The valid title-filter response did not disclose a qualifying tumor assay package in the inspected first result; this is not an exhaustive negative.

### Harvard Dataverse

`GET https://dataverse.harvard.edu/api/search?q=glioblastoma%20FACETS%20RNA&per_page=10` returned HTTP 200, `status=OK`, `total_count=1,714`; the first ten records were irrelevant datasets, several with RNA in unrelated organisms or studies. No GBM absolute segments + matched bulk-RNA candidate appeared in the returned page. Broad terms and result ordering make this a weak exclusion only.

### GitHub repository search and actual trees

Repository search API was `GET https://api.github.com/search/repositories?q={url-encoded exact query}&per_page=10`. A phrase requiring multiple terms often gives zero because repository search ANDs words. The inspected trees are actual Git Data API tree manifests, not snippets.

| Search query | API count / result | Repository tree / file-metadata result |
| --- | --- | --- |
| `glioblastoma FACETS RNA` | 0 | — |
| `glioma FACETS` | 0 | — |
| `glioblastoma absolute copy number` | 0 | — |
| `GBM CNVkit RNAseq` | 0 | — |
| `glioblastoma RNA WES` | 2, both unrelated to specimen-segment data | — |
| `glioblastoma` | 1,098; first 10 include GBM-data longitudinal code, spatial GBM code and cell-deconvolution repositories | Tree `radhikamathur/3DSpatiallyMappedGBMs` (master): 5 entries: `.DS_Store`, `.gitignore`, `.Rproj`, `PaperFigures.R`, `Shiny_app_code.R`; no raw or segment files in repository tree. This is code that reads supplements, consistent with data being separately hosted in BioStudies. |
| direct repo tree | — | `getzlab/gbm_icb_manuscript` (master): 29 entries; contains notebooks incl. `08-dna_clustering.ipynb`, `14-longitudinal_bulk_RNA_seq_analyses.Rmd`, `src/rnaseq_analysis.py`; no listed coordinate-segment payload. Prior source review says it loads gene-level ABSOLUTE `HZ` calls and processed bulk expression, not independent coordinate segments. |
| direct repo tree | — | `ysuter/gbm-data-longitudinal` (main): 17 entries, mostly imaging/radiomics and longitudinal segmentation utilities; no bulk expression or DNA copy segment payload. |
| direct repo tree | — | `ccruizm/GBmap` (main): 58 entries, notebooks for cell/reference workflows and modified CopyKAT; single-cell/copy-inference methods are not tumor-derived absolute DNA segments matched to bulk RNA. |

Repo tree checks used `GET /repos/{owner}/{repo}` to read default branch then `GET /repos/{owner}/{repo}/git/trees/{default_branch}?recursive=1`; all four returned HTTP 200, non-truncated trees. No data files were downloaded. GitHub Code Search was not used; no GitHub account/authentication attempted.

## Exact API ledger

- BioStudies failed route: `GET /biostudies/api/v1/studies?query=glioblastoma` → HTTP 404. Correct search: `GET /biostudies/api/v1/search?query=glioblastoma&pageSize=100` → HTTP 200, reported 18,753 hits, 100 returned.
- BioStudies direct `/studies/{accession}`, `/files`, `/info` were called for `S-EPMC10832360`, `S-EPMC7556703`, `S-EPMC6810613`, `S-EPMC6485090`, `S-EPMC6754609`, `S-EPMC7771338`; all 18 requests returned HTTP 200. Individual file counts and metadata above.
- Zenodo four exact queries and API hit totals listed above; each returned 10 metadata records.
- Figshare four exact `search_for` terms listed above; 10, 3, 10 and 0 results respectively. Followed Figshare article file metadata for ID 22469820 (one file, 21,021 B).
- Dryad exact query above: HTTP 200, count 20; wrong alternate host DNS error.
- Mendeley exact query above: HTTP 401.
- OSF `filter[title]` query HTTP 200; `filter[text]` queries HTTP 400.
- Harvard Dataverse query above: HTTP 200, total_count 1,714, per_page 10.
- GitHub five exact repository-search queries and four direct repository tree checks listed above; all tree endpoints HTTP 200 and non-truncated.

## Decision

Keep the blocker in place: no newly verified open, adequately sized independent cohort. Mathur is now concretely confirmable as having public FACETS/RNA supplement files, but it is too small by patient count and unresolved on key segment/join criteria. Other checked repository returns contain files or code that are not evidence of the required assay pair. Continue only metadata-only work unless a new public release and eligible same-sample count are established; no contact or controlled-access application is implied.
