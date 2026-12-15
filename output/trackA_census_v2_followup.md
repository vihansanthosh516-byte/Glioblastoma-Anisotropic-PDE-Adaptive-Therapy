# Track A census v2 public follow-up

Public metadata and publication review, 2026-12-15 UTC. Scope covers the seven requested PMIDs. No assays, patient records, restricted accounts, outreach, TCGA or CPTAC data were accessed. No study is confirmed eligible for an untouched independent test.

## Search log

Each PubMed query below returned one record, matching the requested PMID. Counts come from NCBI ESearch (`db=pubmed`, `retmode=json`), checked individually. Additional web searches were discovery searches; the web tool did not report total hit counts. Publication links below give the retrieved record for each query.

| Query | PubMed hits | Record |
|---|---:|---|
| `32885540[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/32885540/ |
| `32743548[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/32743548/ |
| `29165638[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/29165638/ |
| `38734160[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/38734160/ |
| `40475555[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/40475555/ |
| `42296327[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/42296327/ |
| `41589214[uid]` | 1 | https://pubmed.ncbi.nlm.nih.gov/41589214/ |

ESearch endpoint https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi . Discovery searches included the PMID plus glioblastoma and RNA/copy number; study title plus data availability, accession or repository. The results below identify the relevant public sources. A paper hit is not a specimen count.

Two additional individual ESearch queries per PMID used the exact suffixes `AND (RNA OR transcriptome)` and `AND ("copy number" OR CNV OR SCNA)`. Results are PubMed index matches, not proof of data availability. Each query starts with the PMID followed by `[uid]`.

| PMID | RNA query hits | Copy-number query hits |
|---|---:|---:|
| 32885540 | 1 | 1 |
| 32743548 | 1 | 0 |
| 29165638 | 1 | 0 |
| 38734160 | 1 | 1 |
| 40475555 | 1 | 0 |
| 42296327 | 1 | 0 |
| 41589214 | 1 | 0 |

### Individual web discovery searches

These searches ran individually. Counts are the number of citation-bearing result blocks returned by the web tool, not total indexed hits. The tool does not report index totals. Result URLs used for decisions appear in the eligibility review.

| Exact query | Returned blocks |
|---|---:|
| `"32885540" "data" "available" sequencing copy number Nørøxe` | 3 |
| `"32743548" data availability dbGaP` | 13 |
| `"29165638" RNA sequencing data availability` | 17 |
| `"38734160" data availability PRJCA018782` | 18 |
| `"40475555" glioblastoma sequencing data availability` | 14 |
| `"42296327" sequencing data availability` | 12 |
| `"41589214" Caris data availability` | 14 |

## Eligibility review

Required evidence is independently public bulk RNA and DNA-derived absolute copy segments covering the entire CDKN2A gene, linked to the same specimen, with adult, primary, untreated, IDH-wildtype status. Assay use, gene-level calls, relative ratios, mutation lists and raw sequencing alone do not establish the required output.

| PMID | Evidence and status |
|---|---|
| 32885540 | Nørøxe et al. report 108 newly diagnosed treatment-naïve GBM patients and WES, SNP/transcriptome arrays and RNA-seq. Diagnostic tissue was separately preserved for assays. Public supplementary descriptions list mutation and gene lists. No public same-specimen absolute CDKN2A segment file or RNA-to-DNA specimen join was verified. **Unresolved**, with relevant prospective population. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7607169/) · [Publisher](https://doi.org/10.1002/1878-0261.12790) |
| 32743548 | Blomquist et al. sequenced matched primary and recurrent regional bulk samples from 16 patients. Article deposits data under dbGaP phs001460.v2.p1. Repository describes an authorized-access study of recurrent GBM. Primary samples do not make the deposit public; independent absolute segment release and IDH-wildtype adult subset were not verified. **Excluded from public-only route**. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7388612/) · [dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001460.v2.p1) |
| 29165638 | Pfaff et al. report 43 newly diagnosed IDH1/2-wildtype cases selected for unmethylated MGMT. WES, low-coverage WGS, RNA-seq and arrays were used. Different tissue pieces were sometimes used across platforms, and no public absolute CDKN2A segment plus same-piece RNA join was established. Public supplements describe limited tables and figures. **Unresolved**. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5961072/) |
| 38734160 | Xu et al. report 72 IDH-wildtype GBM cases, 35 long-term and 37 short-term survivors, with WES, RNA-seq and methylation. The article identifies controlled NGDC project PRJCA018782 for raw data. No independently public segment/RNA join was verified. Outcome-selected sampling also limits representativeness. **Excluded from public-only route**. [Article PDF](https://www.brainlife.org/fulltext/2024/Xu_H240510_CancerLett.pdf#page=30) · [NGDC project](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA018782) |
| 40475555 | Zhao et al. preprint reports WGS and RNA-seq among 93 primary/recurrent glioma samples, including 47 IDH-wildtype GBM samples. These are sample totals across stages, not an eligible patient count. No public absolute CDKN2A segment release or same-specimen bulk RNA join was verified. **Unresolved**. [PubMed](https://pubmed.ncbi.nlm.nih.gov/40475555/) · [Preprint](https://doi.org/10.1101/2025.05.16.654515) |
| 42296327 | Moniz Garcia et al. report spatially sampled cores and margins with WES and RNA-seq. Sequencing data are available upon request under institutional policy. Supplementary material is public, but no public absolute CDKN2A segments and same-specimen RNA join were verified. Regional specimens cannot be counted as independent patients. **Excluded from public-only route**. [Article and availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13550674/) |
| 41589214 | Aulakh et al. report DNA panel/exome and whole-transcriptome profiling of 4,800 IDH-wildtype GBM samples. Caris owns sequencing data; public supplements provide summary fusion lists. The paper requires permission for data requests. No public DNA absolute segment and RNA matrix join was verified. Primary untreated adult status for the full cohort is also unverified. **Excluded from public-only route**. [Publisher](https://academic.oup.com/noa/article/8/1/vdaf238/8322734) |

## Decision

Zero confirmed eligible specimens. This is a public-evidence finding, not proof that no suitable data exist. Prioritize 32885540, 29165638 and 40475555 only if a public processed release can establish specimen linkage, absolute DNA copy scale and eligibility. No test cohort was opened or scored. Keep the frozen criteria and spent-cohort exclusions intact.
