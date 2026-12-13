# Track A · multi-region and spatial cohort scout

Checked 2026-12-13. Public literature, accession metadata, supplements/source-data descriptions, and linked code were screened. No restricted data were accessed, no applications or contacts were made, and no patient-level or molecular values were opened or reproduced. TCGA, CPTAC, HCMI, GLASS, and Mathur were excluded as requested.

## Finding

**No additional public cohort verified all gates:** adult primary IDH-wildtype GBM, treatment-naïve parental tumor, spatially localized multiple regions, bulk-tissue RNA, and released numeric segmented tumor DNA absolute copy number spanning the full CDKN2A locus. Two near-matches merit tracking: Hu et al. has the strongest publicly described multi-region WES/RNA overlap but lacks a verified released coordinate-segment table; Webb et al. (GSE242352) combines tumor/normal exome with bulk RNA and spatial assays, but the raw sequencing is controlled and the open processed release is spatial-transcriptomic output. A 2026 Mayo study has the right treatment-naïve sampling design and assays, but its sequencing is available only on request and its reported CN values are gene-level log2 ratios, not absolute segments.

## Closest public leads

| Study | What matches | Why it does not pass now |
|---|---|---|
| **Hu et al., 2023, MRI-mapped multi-region HGG** | Spatially annotated biopsy cohort; WES and RNA-seq across same study; tumor purity/CN called from WES with PureCN; public Synapse record and imaging-analysis GitHub repository. Article supplement/source data also advertised. [Paper/data availability](https://www.nature.com/articles/s41467-023-41559-1) · [Synapse record](https://www.synapse.org/#!Synapse:syn52256644) · [Analysis code](https://github.com/HuLiLab/Multi-Regional-GBM-Imaging-and-Genetics) | Mixed high-grade glioma cohort. Paper-level assay totals do not establish the linked, adult, treatment-naïve primary IDH-wildtype GBM intersection. No public coordinate-level absolute CN segment file spanning CDKN2A was verified; PureCN/GISTIC methods and plotted/source data are not sufficient proof of that endpoint. Synapse file-level access/contents remain unverified. |
| **Webb/Lee et al., GSE242352, 2025** | Public GEO record describes bulk RNA-seq, tumor/normal exome and spatial transcriptomics; article has source data and public analysis code. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242352) · [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12166086/) · [Analysis code](https://github.com/USCDTG/paperAnalysis_LOH) | Discovery set mixes glioma diagnoses and includes longitudinal disease; separate validation glioblastomas are described as exome plus FFPE spatial profiling, not confirmed bulk-RNA pairs. GEO's open processed files are spatial pipeline outputs. Raw sequencing, including paired tumor/normal exome and bulk RNA, is restricted at EGA. Paper shows/uses CN calls and segmentation, but no public numeric absolute-coordinate segment table was verified. |
| **Mayo multi-sampling, 2026** | Treatment-naïve, newly diagnosed IDH-wildtype GBM; MRI-guided contrast-enhancing cores and non-enhancing margins; paired tumor/normal WES and bulk RNA from tissue; code/methods detail PatternCNV. [Paper and data statement](https://academic.oup.com/neuro-oncology/article/28/9/2136/8708331) | Sequencing is available upon request to corresponding authors, so not an open public assay release. Paper reports gene-level log2 CNV ratios averaged over exons, not absolute segmented DNA CN. The studied cohort is small for an independent test. No contact made. |

## Other named routes screened

- **Multisector sequencing (Lee et al.) and multiregion IDH-wildtype WES studies:** regional sampling and exome CN analyses are relevant, but reviewed releases/papers did not establish matched bulk tissue RNA plus public absolute coordinate segments. Some sequence data are under EGA control. [Lee et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5909635/) · [IDH-wildtype multiregion WES study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122908/) · [EGA study record](https://www.ega-archive.org/studies/EGAS00001005128)
- **Sottoriva / Ravi spatial and single-cell studies:** spatial CN inference and RNA localization are useful biologically, but inferred spatial/single-cell CN or LOH does not substitute for matched bulk RNA plus released tumor DNA absolute segments. Ravi et al. is the Webb/GSE242352 lead above. [Spatial LOH paper and data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12166086/)
- **MOSAIC:** recent reports describe broad newly diagnosed IDH-wildtype WES, bulk RNA, single-cell and spatial profiling, but the relevant cohort data are access-controlled. The MOSAIC Window EGA listing describes WES/RNA/spatial data for a small GBM release and says outside researchers must apply; it does not advertise numeric absolute segmented CN. No access request made. [EGA study](https://www.ega-archive.org/studies/EGAS50000000689) · [GBM dataset](https://ega-archive.org/datasets/EGAD50000001352) · [2026 cohort paper](https://www.biorxiv.org/content/10.64898/2026.02.26.708154v1.full)
- **CARE single-nucleus atlas:** adult IDH-wildtype tissue and bulk DNA sequencing/CN segmentation are described, with de-identified CN calls and genomic tables on Synapse. The expression assay is principally single-nucleus RNA; matched whole-tumor bulk RNA plus public absolute segment rows were not established. It also spans initial disease and recurrence. [Paper](https://www.nature.com/articles/s41588-025-02167-5)
- **Fazi, Andrieux, Aubry, Darmanis, Qazi, Kim, Yale and related spatial/single-cell reports:** exact-name and topic searches returned adjacent studies, but no inspected public record met all four assay/provenance conditions. Common near-misses used spatial or single-cell RNA with expression-inferred CN, reported only gene-level CNA calls, mixed primary/recurrent or non-GBM disease, or placed raw sequencing under controlled access. This is a scoped screen, not proof that no qualifying repository exists.

## Exact web search log

Counts are citation-marked results returned by the web search tool for each separately run query; they include duplicates and irrelevant hits. Index totals were not exposed. Direct article/accession inspection is not included in these counts.

| Exact query | Returned hits |
|---|---:|
| `Hu "Integrated molecular and multiparametric MRI mapping" Synapse WES RNA segments copy number` | 18 |
| `Lee glioblastoma multisector sequencing "bulk RNA" "copy number" data availability` | 18 |
| `Aubry Andrieux Fazi glioblastoma spatial multiregional whole exome bulk RNA copy number segmented data` | 18 |
| `Sottoriva glioblastoma spatial copy number multi-region RNA sequencing data availability bulk RNA copy number segments` | 16 |
| `MOSAIC cohort 89 glioblastoma WES bulk RNA spatial transcriptomics copy number data availability` | 18 |
| `"Multi-sampling allows intra-tumoral heterogeneity querying" "data availability" copy number RNA-seq` | 8 |

Counts describe surfaced search results, not unique studies or total index coverage. The strongest follow-up is metadata-only inspection of Hu's public source-data/supplement files and a file-level public-release check for the spatial and DNA outputs. Do not treat figure-derived CNA or a gene-level ratio as the frozen absolute segment reference.
