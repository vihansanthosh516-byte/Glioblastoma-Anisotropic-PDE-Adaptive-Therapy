# Track A trial and cohort archive scout

Checked 2026-12-13. Scope: public article metadata, repository record pages, file names/types, and GEO/EGA/Synapse descriptions only. No molecular files were downloaded or opened; no sample-level values or outcomes were inspected. TCGA excluded from candidate evidence.

## Finding

**No reviewed source currently proves the required public, sample-matched combination:** untreated primary IDH-wt GBM bulk RNA plus integer absolute whole-gene CDKN2A copy number of 0 or at least 1, with genomic reference/build and segment coordinates sufficient to determine full-gene coverage.

## Ranked leads and blockers

| Lead | Public metadata establishes | Exact gate still missing |
|---|---|---|
| **EORTC 1542 G-SAM** — [paper](https://doi.org/10.1016/j.ccell.2023.02.019), [Zenodo 7147027 CNV/purity profiles](https://doi.org/10.5281/zenodo.7147027), [Zenodo 7555173 DGE table](https://doi.org/10.5281/zenodo.7555173), [RNA EGA record](https://ega-archive.org/datasets/EGAD00001007860), [targeted exome EGA record](https://ega-archive.org/datasets/EGAD00001004593) | Paper reports 322 bulk RNA-seq samples from 172 people; analyzed 287 RNA-sequenced IDH-wt tumors from 165 people and 122 complete primary–secondary pairs. Matching targeted-exome CNV used for purity exclusion. Zenodo CNV/purity record title is “G-SAM & GLASS CNV profiles & purity fits”; API metadata lists 596 files, all .pdf. Zenodo 7555173 has one file, zenodo_tab_DGE_gene_clusters.xlsx, for differential-expression genes/clusters. EGA RNA record describes mostly matching primary/recurrent RNA sample pairs matched to earlier DNA sequencing, with 346 samples. | Zenodo 7147027 provides figure PDFs, not a numeric segment table with chromosome/build, gene-spanning coordinates and integer absolute CN. EGA RNA and DNA sequencing records are controlled access. Paper pair counts do not prove each primary RNA is linked to numeric absolute CN. No exact CDKN2A value or whole-gene segment reference verified. |
| **GLASS, including UK Leeds material** — [data resource](https://glass-consortium.org/datasets/), [Synapse portal](https://www.synapse.org/glass), [2022 data paper](https://doi.org/10.1016/j.cell.2022.04.038) | GLASS describes standardized somatic DNA copy-number segments and clinical annotation, with expression profiles for a subset. Published paper describes RNA/DNA matched to same sample and patient, aligned to b37, plus copy-number and expression tables. UK Leeds longitudinal GBM cohorts and EGA paired primary/recurrent RNA record are discoverable. | Heterogeneous consortium; bulk DNA/RNA overlap is only a subset. Segment calls plus RNA do not prove integer absolute whole-CDKN2A copy for same untreated primary. Leeds [EGAD00001005224](https://ega-archive.org/datasets/EGAD00001005224) is paired RNA-seq but controlled access; public record does not establish a matched absolute CN table. Synapse file headers, sample keys and sample-level overlap remain unchecked. |
| **N²M² / NOA-20** — [trial paper](https://doi.org/10.1038/s41591-025-03928-9), [EGA study](https://ega-archive.org/studies/EGAS00001008033), [methylation EGA record](https://ega-archive.org/datasets/EGAD00010002747) | Newly diagnosed IDH-wt GBM trial; paper says fresh tumor/blood profiling included WES, low-coverage WGS, transcriptome sequencing, expression array and copy-number variants. EGA lists panel sequencing and EPIC methylation for 228 samples. Plausible untreated-primary archive. | Visible records show controlled-access data. Public metadata exposes no processed integer segment table, same-specimen RNA/DNA join, whole-CDKN2A coverage, or reference build. Trial profiling breadth does not prove a public RNA/absolute-CN pair. |
| **EORTC-26101** — [GEO GSE237103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237103), [EGA study EGAS00001007421](https://ega-archive.org/studies/EGAS00001007421), [paper](https://doi.org/10.1158/1078-0432.CCR-23-0926) | Public processed methylation-array record for 380 diffuse IDH-wt glioma patients; paper reports methylation-based CNV profiling and EGA sequence data. | Progressive/recurrent trial context, not verified untreated primary bulk RNA. Methylation-derived CNV plots/status are not a documented integer absolute whole-gene CN plus same-sample RNA table. EGA sequences controlled. |
| **NOA-08** — [GEO GSE122920](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122920) | GEO cited for raw/processed methylation profiles from biomarker cohort. | Surfaced evidence is methylation, not paired bulk RNA plus integer absolute CDKN2A segments. Mixed anaplastic astrocytoma/GBM; no IDH-wt primary-only link established. |
| **AVAglio** — [GEO GSE150604](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150604), [GSE84010](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84010) | Public processed NanoString panel for 786 targets, including IDH-wt GBM biomarker samples. | Targeted panel, not bulk transcriptome RNA-seq; no matched DNA whole-gene absolute CN segments located. |
| **REGOMA** — [GEO GSE154041](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154041), [paper](https://doi.org/10.1093/neuonc/noaa156) | Public RNA-seq expression matrix from 71 recurrent GBM trial participants; GEO describes GRCh38 processing and sample-by-gene CPM matrix. | Recurrent/post-treatment, not untreated primary; no paired DNA copy-segment file located. |
| **GLARIUS** — [GEO GSE150612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150612), [GSE150615](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150615) | Public baseline FFPE IDH-wt expression from an 814-feature NanoString assay. | Targeted panel only; no matching DNA segments or numeric absolute CN. |
| **RTOG 0825** — [GEO search hit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7915050), [protocol](https://irochouston.mdanderson.org/RPC/CREDENTIALING/files/0825.pdf) | Protocol documents central tissue screening and banking. Search surfaced a GEO genomic record from a primary IDH-wt GBM sample mentioning array processing. | That GEO hit belongs to a different glioma/organoid publication and is DNA array material, not paired RTOG bulk RNA plus absolute segments. Trial data descriptions point to dbGaP or reasonable-request sources. No qualifying open paired archive located. |
| **GBMPurity / EORTC primary tumors** — [paper](https://doi.org/10.1093/neuonc/noaf026), [GLASS portal](https://www.synapse.org/glass) | Article says 260 EORTC IDH-wt primary bulk RNA tumors, combined FFPE DNA/RNA isolation, and matching DNA-based purity estimates for 235; targeted sequencing of 287 cancer genes. | Strong same-tissue RNA+DNA-purity lead, but cited output is purity, not integer whole-gene CDKN2A CN. No numeric CDKN2A segment table/header identified. May overlap G-SAM; no independence assumed. |

## Interpretation

G-SAM is the strongest named trial lead because the paper links primary/recurrent bulk RNA with targeted-exome CNV and deposits CNV/purity figures. But the public Zenodo inventory is PDFs, while RNA and DNA sequencing records are controlled at EGA. It is **not yet a public, file-proven qualifying dataset** under this scope.

GLASS is the best public-derived-data route to inspect next: it advertises CN segments and expression for a subset and has published same-sample RNA/DNA processing. Missing proof is a public table/header with absolute integer copy and coordinates that cover all of CDKN2A in a matching untreated primary. Specimen matching should use sample keys, not patient-level matching alone.

AVAglio/GLARIUS NanoString and REGOMA RNA-seq provide expression evidence only. N²M² has a promising prospective profiling design, but molecular records are controlled and no public derived integer CN table surfaced. NOA-08’s surfaced public resource is methylation-focused. EORTC-26101 is progressive-disease context and misses the untreated-primary requirement.

## Exact query log

Counts are search result records surfaced in the response, not total indexed documents.

| Exact query | Surfaced records |
|---|---:|
| EORTC 1542 G-SAM Zenodo 7147027 files CDKN2A copy number expression data | 18 |
| G-SAM 7147027 CNV profiles tumor purity estimates integer copy number CDKN2A segments EORTC 1542 | 18 |
| G-SAM "copy number" targeted exome RNAseq CNV profile CDKN2A primary recurrent samples | 18 |
| G-SAM bulk RNA-seq transcript_count_matrix_all_samples.tsv supplementary data Zenodo 7555173 | 18 |
| NOA-08 glioblastoma trial processed RNA expression microarray copy number deposited data CDKN2A | 19 |
| N2M2 glioblastoma trial methylation RNA sequencing copy number public processed data repository | 19 |
| AVAglio trial glioblastoma RNA sequencing copy number public repository processed data | 19 |
| REGOMA trial glioblastoma RNA sequencing copy number public dataset CDKN2A | 18 |
| N2M2 NOA-20 EGAS00001008033 EGA processed files sample RNA copy number | 18 |
| N2M2 glioblastoma trial methylation RNA sequencing copy number public processed data repository | 19 |
| AVAglio GSE150604 processed RNA expression sample table copy number paired DNA | 19 |
| REGOMA GSE154041 RNA-seq copy number DNA public processed supplementary files | 17 |
| RTOG 0825 glioblastoma trial GEO gene expression copy number processed data paired DNA RNA | 18 |
| RTOG 0825 biomarker genomic expression data GEO archival tissue trial glioblastoma copy number | 18 |
| GEINO glioblastoma trial RNA sequencing copy number dataset GEO CDKN2A processed | 20 |
| GLARIUS glioblastoma trial RNA sequencing copy number dataset GEO processed | 20 |
| GBMPurity glioblastoma copy number bulk RNA dataset | 20 |
| GBMPurity EORTC cohort synapse CNV profiles syn31121137 sample IDs processed DNA RNA | 18 |
| GLASS consortium processed copy number segments synapse table 9p21 CDKN2A samples RNAseq UK Leeds Australian glioblastoma | 18 |
| GLASS Synapse "copy_number_segments" "transcript_count_matrix_all_samples.tsv" | 0 |
| Australian glioblastoma primary WGS RNA-seq copy number cohort paired bulk RNA public data WES | 20 |
| UK glioblastoma WES bulk RNA-seq matched same tumor primary Leeds cohort public processed data copy number | 19 |

## Evidence and limitations

- G-SAM paper describes RNA alignment against hg19 / GENCODE v31lift37. That is RNA alignment metadata, not a deposited integer-CN segment table’s reference build.
- Zenodo REST metadata at https://zenodo.org/api/records/7147027 listed 596 .pdf files and no other extensions. Description says figures show purity fits and expected log2 fold-change lines for 1, 3 or 4 chromosome copies. Plot guides do not establish per-gene absolute integer CN across the entire CDKN2A locus.
- EGA RNA record EGAD00001007860 (346 samples shown) and targeted-exome record EGAD00001004593 (377 samples shown) expose controlled-study access/request mechanisms. No request submitted.
- Zenodo REST metadata at https://zenodo.org/api/records/7555173 lists a single workbook zenodo_tab_DGE_gene_clusters.xlsx; contents were not opened.
- GLASS official resource page says the release primarily contains standardized somatic SNVs, DNA copy-number segments and annotations; expression is available for a subset. This scout did not inspect Synapse file headers or download files. Sample overlap, untreated-primary status, segment reference build, and integer-versus-relative copy remain unverified.
- N²M² paper and EGA pages establish trial design/archive types; they do not expose accessible molecular file contents.
- RTOG protocol confirms tissue banking, but not a publicly linked transcriptome and copy-segment set for the trial. Protocol is not specimen-level proof.
- No reviewed RTOG, NOA-08, N²M², AVAglio, REGOMA, GEINO, GLARIUS, UK, Australian, or GLASS entry met every requirement on evidence inspected. Bounded scout result, not proof no such derived file exists elsewhere.
