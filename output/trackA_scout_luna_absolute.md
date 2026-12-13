# Track A scout: non-TCGA absolute-segment routes

**Date:** 2026-12-13
**Scope:** Public metadata and primary-source evidence only. Target is adult, primary, IDH-wildtype GBM with bulk RNA and DNA-derived purity-aware absolute integer copy-number segments from the same tumor specimen, including a segment that resolves zero copies across the full CDKN2A gene. No emails, accounts, restricted data, individual patient data, outcome/assay downloads, TCGA patient data, or CPTAC/TCGA reopening.
**Working tree:** `C:/Users/vihan/.codex/worktrees/a23/science`. Only this scout file was written.

## Verdict

No newly verified open cohort passes the full assay, specimen-linkage, disease, and segment gate. One high-precision European lead, the 42-sample GB-UK cohort, is explicitly untreated and IDH-wildtype, but its EGA BAMs are controlled access and public evidence reviewed here does not establish open bulk RNA or a released absolute segment table. CPCT-02 has 42 GBM WGS samples and strong DNA copy-number characterization, but Hartwig data are licensed/restricted; the paper reports RNA-seq access for only two samples, so it is not a public paired cohort. COSMIC is useful for cell-line/model checks, not primary patient tumors. ICGC/PCAWG and Japan produced no qualifying open, sample-linked absolute segment release in this pass.

## High-precision leads and limits

### GB-UK cohort (Noorani & Haughey; EGA)

EGA publicly describes 42 untreated IDH-wildtype GBM samples and corresponding BAM files in [EGAD50000001649](https://ega-archive.org/datasets/EGAD50000001649). This is a strong *biological cohort* lead. It is not an open-data lead: EGA's file page says access is for users who already have access / must be requested. Searches did not establish that the 42 have publicly accessible matched bulk RNA or a published ABSOLUTE/Sequenza/PURPLE segment file. Do not count 42 as eligible open pairs.

### CPCT-02 / Hartwig

The primary [CPCT-02 GBM WGS paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8760899/) reports 42 tumor/blood pairs and genome-wide CNA analysis. Its journal abstract says only two RNA-seq samples were available for fusion confirmation; it does not establish a broadly matched bulk RNA cohort. [CPCT data policy](https://cpct.nl/en/data) routes study data through the Hartwig database, and the related data documentation describes institutional agreement/access requirements. Existing local scout evidence also confirms HMF offers PURPLE absolute segment and gene-level files, but HMF access is controlled. Thus this is a technically strong route if the task scope ever changes to approved access, not a public source.

### ICGC 25K / PCAWG

The official [ICGC 25K data guide](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data) states that the retired portal had open CNA and gene-expression products across projects, but does not identify an eligible non-TCGA GBM specimen intersection or absolute allele-specific segment product. Official [ICGC access guidance](https://www.icgc-argo.org/page/155/data-access) separates open and controlled data; current ARGO molecular downloads require DACO approval. PCAWG was not treated as an eligible route: this search did not find a clearly separate non-TCGA primary GBM cohort with open bulk RNA plus sample-linked absolute segments. I did not inspect donor-level records or data.

### COSMIC

COSMIC's [Cell Lines Project](https://www.sanger.ac.uk/tool/cosmic/) includes cell-line CNV and expression profiles; its [download pages](https://cancer.sanger.ac.uk/cosmic/download/cell-lines-project) expose products and provide scripted downloads. This can support a model-level CDKN2A analytic check, but cell lines are not primary adult tumors. COSMIC's patient-sample curation merges published and consortium data and does not establish a downloadable, same-sample bulk RNA + DNA absolute segment matrix for independent GBM tumors. No COSMIC data were downloaded.

### Japan and hospital supplements

The recent East Asian GBM study reports WES for 183 tumors and bulk RNA-seq for 258; Sequenza estimated allele-specific CN, purity, and ploidy. Its paper lists NGDC accessions, but the prior local scout establishes controlled access for the relevant HRA deposition and no public sample-linked segment table. This is a credible *controlled* data-generation lead, not an open release: [primary paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432365/), [NGDC HRA011526](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011526). Do not treat 183, 258, or their overlap as eligible counts.

Search also found Japanese/Kansai literature using CNA calls and newer Kagoshima work with paired DNA/RNA, but not a publicly released absolute segment table joined to bulk RNA. A recently indexed 2026 Kagoshima paper states 215 adult IDH-wildtype tumors had DNA and RNA sequencing; the public evidence returned here did not expose its segment file or sample-level release, so it is a paper-level lead only: [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13751740/).

### Hospital GitHub / supplement result

A GitHub-linked CDKN2A analysis describes a gene-level rule: maximum ABSOLUTE copy number of 0 defines deep deletion. This is a useful analytic precedent, not an independent cohort lead; its described in-silico input is TCGA and is therefore excluded from this task. See the paper's [methods and code link](https://pmc.ncbi.nlm.nih.gov/articles/PMC12822722/). No GitHub-only hospital cohort surfaced with both public bulk RNA and same-specimen absolute DNA segments.

## Analytic alternative to cBioPortal discrete calls

Do not infer full-gene zero copies from a discrete `-2` alone. If source absolute segments are available, join each sample's segment intervals against the full GRCh37/GRCh38 CDKN2A gene span and require the **entire** gene span to have total absolute copy number 0. Record partial overlap, segmentation gaps, genome build, purity/ploidy source, and allele-specific major/minor CN separately. If an authoritative gene-level ABSOLUTE/PURPLE field exists, retain numeric absolute CN and define full-gene zero only where the maximum across the gene span is 0; do not reduce to the cBioPortal threshold call. ABSOLUTE-derived gene-level max-CN=0 has literature precedent, but the observed code example is TCGA-specific and is not evidence of an open eligible cohort. Where only relative log-ratio segments or threshold calls exist, they cannot establish biological zero-copy state without a defensible purity/ploidy model.

## Exact search log

Engine: web search. Counts are citation/result entries returned to this session for each individual query; they are not total index hits or cohort counts. One earlier batch had no per-query breakdown, so it is explicitly logged as one grouped result set. Counts can change over time.

| Exact query | Returned entries |
|---|---:|
| `glioblastoma ABSOLUTE segments RNA-seq German Cancer Research Center Heidelberg copy number data` | batch with next two queries: 26 combined entries |
| `glioblastoma ABSOLUTE copy number segment RNA sequencing DKFZ GitHub` | same 25-entry batch; per-query split unavailable |
| `glioblastoma WGS bulk RNA absolute copy number segments European cohort public data repository` | same 25-entry batch; per-query split unavailable |
| `"EGAD50000001649" RNA sequencing WGS GB-UK cohort glioblastoma` | batch with next three queries: 25 combined entries |
| `GB-UK cohort glioblastoma untreated IDH wildtype RNA seq whole genome sequencing data segment copy number` | same 25-entry batch; per-query split unavailable |
| `glioblastoma Japanese cohort bulk RNA sequencing WGS copy number Japanese cancer genome project public` | same 25-entry batch; per-query split unavailable |
| `glioblastoma COSMIC cell line copy number RNA expression data whole genome` | same 25-entry batch; per-query split unavailable |
| `"ABSOLUTE" "CDKN2A" "glioblastoma" segments GitHub RNA-seq` | 15 entries |
| `site:icgc-argo.org brain glioblastoma RNA copy number open project data` | 9 entries |
| `site:icgc-argo.org "glioblastoma" "RNA" copy number open data ICGC 25K` | 0 |
| `"GB-UK cohort" "RNA-seq" copy number data glioblastoma Noorani Haughey` | 1 entry (EGA search record; record itself lists 42 BAM samples) |
| `Japanese glioblastoma bulk RNA-seq "copy number" "data availability" WES` | 15 entries |
| `COSMIC database access copy number data genome-wide segmentation expression data cell lines cancer samples` | 16 entries |
| `COSMIC Cell Lines Project glioblastoma DNA copy number RNA-seq cell lines data download` | 13 entries |
| `"PRJNA1131147" glioblastoma RNA-seq Sequenza data` | batch with next two queries: 18 combined entries |
| `"CPCT-02" glioblastoma WGS RNA-seq absolute copy number segments public` | same 18-entry batch; per-query split unavailable |
| `"EGAS50000000151" glioblastoma bulk RNA sequencing copy number data availability` | same 18-entry batch; per-query split unavailable |

## Scope limits

Search-result ranking and public paper metadata cannot prove that no obscure supplement exists. No candidate file headers were inspected and no patient-level samples were enumerated. Earlier local scout notes were consulted for HMF/PURPLE, EAS-GBM, and repository near-miss context; this scout adds no qualifying open cohort or count.
