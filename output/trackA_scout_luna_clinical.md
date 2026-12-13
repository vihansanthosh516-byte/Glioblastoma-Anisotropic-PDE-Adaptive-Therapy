# Track A clinical-cohort route scout: CDKN2A DNA plus bulk RNA

**Screen result:** no confirmed public-only cohort met the frozen endpoint from public descriptions and release metadata alone. Several studies look close, but released paired tissue bulk RNA and qualifying whole-gene DNA states (whole-gene minimum and maximum copy number both 0 versus minimum ≥1) were not jointly established. This is a metadata screen only; no sample rows, assay values, outcomes, restricted files, or accounts were inspected.

## Search log

Searches used the web search interface on 2026-12-13. “Returned” means source records shown in the response, not the search engine's total index-hit estimate.

| Exact query | Returned source records | Result use |
|---|---:|---|
| `"whole-gene" CDKN2A glioblastoma bulk RNA sequencing WGS` | 18 | Found clinical OncoCopy/aCGH paper and gene-targeted assay descriptions; no verified release match. |
| `"matched bulk RNA" "whole-exome" glioma dataset CDKN2A` | 18 | Found UCLA/NCI BioProject and dbGaP/EGA descriptions; restricted access and mixed tumor/model resource. |
| `site:ega-archive.org glioblastoma whole genome RNA-seq CDKN2A primary tissue public` | 18 | Found EGA tissue datasets, including WGS/RNA GBM series; public descriptions expose controlled access. |

Returned-record counts are reproducible only as the web interface's displayed response size; they are not PubMed/EGA totals. Search interface may change its ranking or response size.

## Closest routes and decision

### 1. GLASS longitudinal clinical cohort — nearest large clinical route, not cleared

The prior public GLASS metadata audit recorded shared primary identifiers with RNA plus WES/WGS, but the downloadable TITAN copy-number segment product was not anonymously available. Its public cBioPortal CNA profile is discrete, so it cannot establish the required per-gene absolute range. The cohort is longitudinal and specimen provenance/treatment timing remain open. No data access request was made. See the [GLASS Datahub CNA profile](https://github.com/cBioPortal/datahub/blob/master/public/difg_glass/meta_cna.txt), [GLASS resource overview](https://doi.org/10.1016/j.ccell.2019.10.019), and existing project audit `output/trackA_scout_titan.md`.

### 2. UCLA/NCI glioma multi-omics release — exact modalities, wrong availability and mixed material

Official [BioProject PRJNA965892](https://www.ncbi.nlm.nih.gov/bioproject/965892) and [EGA/dbGaP description phs003286](https://ega-archive.org/studies/phs003286) describe matched bulk RNA and WES from resected gliomas plus derived glioma models. The archive identifies the human sequencing project as authorized access. The description does not establish a public specimen-level primary adult GBM intersection or a released whole-gene absolute CDKN2A copy-number classification. Treat as a lead only if a separate, already-public aggregate table is found; no account or request attempted.

### 3. 2026 ICB-treated GBM cohort — modalities present, access and clinical mix fail

The [dbGaP phs003614 study description](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003614.v1.p1) reports WES, panel sequencing and bulk RNA-seq for IDH-wildtype GBM, including newly diagnosed and recurrent disease. The companion [Nature Cancer record](https://www.nature.com/articles/s43018-026-01179-2) says raw WES and RNA data require authorized dbGaP access. Its clinical cohort includes recurrent tumors and ICB exposure; no public qualifying whole-gene CN state table was established. Excluded under the public-only rule.

### 4. EGA WGS/RNA GBM tissue series — tissue modality match, controlled access

The [EGA study record EGAS00001002709](https://www.ega-archive.org/studies/EGAS00001002709) describes matched GBM tumor, cell-line and xenograft genomic profiling, with WGS and RNA-seq for some tumor datasets. Individual dataset records state controlled access. The public descriptions do not establish adult primary-only matching, bulk RNA for the same tumor aliquots, or whole-gene CDKN2A integer states. Not a public route as currently described.

### 5. Mayo adult diffuse-glioma CDKN2A/B–MTAP series — direct pathology signal, wrong assay/release

The primary [2026 J Neuropathology & Experimental Neurology study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13197127/) is a retrospective tissue series with a substantial IDH-wildtype GBM subset and direct CDKN2A/B and MTAP copy-number assessment by chromosomal microarray; a subset also has MTAP immunohistochemistry. This is strong pathology prior art and relevant to surrogate specificity. It classifies CDKN2A/B rather than the requested isolated whole-gene CDKN2A range, uses microarray rather than the allowed diagnostic-grade WGS or gene-wide multi-exon DNA classification, and the article does not describe a matched public bulk-RNA release. It is a near-match, not an eligible validation cohort.

### 6. MTAP IHC and CDKN2A/B clinical pathology studies — surrogate-only near-matches

The [2025 European Congress of Neuropathology abstracts](https://ecnp2025.nl/wp-content/uploads/2025/06/Regular-Abstracts-CLIN-NP-online-Supplement-1.pdf) describe retrospective MTAP IHC compared with CDKN2A deletion assays. The [40-glioma assay-comparison study](https://academic.oup.com/jnen/article/84/10/847/8154080) compares FISH, NGS, SNP array and p16/MTAP staining. These offer direct clinical pathology context, but neither public description establishes matched bulk RNA plus the required whole-gene absolute endpoint. FISH/IHC itself cannot substitute for the DNA reference.

### 7. Caris high-grade glioma molecular profiling — WES and whole transcriptome, no public matched release established

The [Caris cohort paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11565242/) describes a large clinical profiling resource with WES and whole-transcriptome sequencing, including high-grade glioma. Its release description does not provide a public paired primary adult GBM roster or the required whole-gene copy-number bounds for CDKN2A. Because cohort inclusion spans high-grade glioma and assay platforms, reported gene-level calls cannot be presumed to meet the frozen endpoint. Strong candidate for prior-art review, not an open validation set on current evidence.

### 8. Clinical OncoCopy implementation — diagnostic-grade copy profile, no RNA pairing

The primary [clinical OncoCopy study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4578577/) reports diagnostic clinical copy-number profiling of adult GBM FFPE tissue by array CGH and discusses CDKN2A/B deletion. It does not provide matched bulk RNA sequencing and is not a WGS or gene-wide multi-exon sequencing classification release. It supports clinical relevance of copy-number reporting, not this paired assay question.

### 9. New WGS/RNA patient-derived glioma cell-line atlas — cultured material and controlled access

The [2024 multi-omics paper](https://www.nature.com/articles/s41467-024-51214-y) reports WGS on patient-derived glioma cell lines and RNA-seq on lines, with RNA from a subset of matched GBM tissues. Its study [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/965892) is an umbrella record tied to controlled-access dbGaP. Tumor tissue RNA is not described as paired with qualifying WGS-derived whole-gene calls in the original tumor; cultured lines are not primary tissue. Excluded.

### 10. East Asian multi-cohort landscape — bulk RNA and primary labels, no matching qualifying DNA release established

The [2025 genomic landscape paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432365/) describes bulk RNA-based molecular subtyping across East Asian and European cohorts and distinguishes primary from recurrent/secondary GBM. Public text does not establish released WGS or qualifying multi-exon CDKN2A DNA classification paired to the same primary tumor tissue. Useful RNA/prior-art route only.

## Endpoint guardrails applied

- A label such as “deep deletion,” CDKN2A/B homozygous loss, MTAP loss, FISH loss, or absent p16/MTAP protein does not prove the requested whole-CDKN2A min/max state.
- A segmented arm-level event, expression-inferred CNA, or uncorrected ratio does not meet the absolute-copy reference.
- A study's assay mix does not establish that each RNA specimen has DNA from the same primary tumor aliquot.
- Public catalog metadata for controlled-access studies is not public access to the underlying data.

## Next metadata-only lead

Continue release-document checks for GLASS/TITAN and any already-public clinical molecular report supplement. Do not open HCMI or controlled-access archives under this route. A cohort advances only after public documentation establishes the same-sample primary adult GBM pairing, bulk RNA release, exact whole-gene DNA boundary rule, and unrestricted access.
