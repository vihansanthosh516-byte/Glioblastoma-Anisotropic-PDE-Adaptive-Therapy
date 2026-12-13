# Track A GLASS 2022 DNA-reference provenance

Checked 2026-12-13 UTC. Scope was public methods, repository code, file metadata and headers. No Synapse calls, TCGA datasets, assay values, outcomes, or outside contacts. Existing [aggregate overlap audit](trackA_finish_glass.json) remains the count source.

## Decision

**The GLASS 2022 reference gate remains blocked.** The 84 non-TCGA adult primary GBM candidates in the existing metadata audit remain an upper bound. I verified the cBioPortal SEG format and its documented GATK source. I found no independently public, same-specimen 2022 product with DNA-only purity plus ploidy or absolute segment states that could establish zero total copies across CDKN2A. The need for full-gene coverage, verified specimen linkage, and eligible pretreatment status remains.

## cBioPortal release and value scale

- The curation record identifies GRCh37 and the May 31, 2022 GLASS release. Its copy-number section attributes the SEG to `variants_gatk_seg` and the separate gene-level profile to `variants_gene_copy_number.csv.gz`. The pinned Datahub metadata declares `datatype: SEG`, `reference_genome_id: hg19` and `data_cna_hg19.seg`. Both the original and pinned LFS payloads have the exact six-column header `ID | chrom | loc.start | loc.end | num.mark | seg.mean`. HTTP range checks stopped at the last header character. The portal format documentation defines this generic SEG layout. [Curation record](https://github.com/cBioPortal/datahub/pull/1914) · [Pinned SEG metadata](https://github.com/cBioPortal/datahub/blob/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/difg_glass/meta_cna_hg19_seg.txt) · [cBioPortal format documentation](https://docs.cbioportal.org/file-formats/#segmented-data)
- The GLASSx importer reads `.called.seg`, maps `MEAN_LOG2_COPY_RATIO` to `log2_copy_ratio` and `CALL` to `cnv_call`, then writes `variants.gatk_seg`. This corroborates a relative DNA log2 ratio and a categorical GATK call. There is no absolute allele or total-copy field in the public SEG header. The portal PR records the source table. The actual curation code for the SEG export and a row-level numeric equivalence check remain unverified. [GLASSx importer](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/R/add_genomes/gatk_write_seg_to_db.R#L7-L40) · [GATK workflow documentation](https://gatk.broadinstitute.org/hc/en-us/articles/360035890011--How-to-part-II-Sensitively-detect-copy-ratio-alterations-and-allelic-segments)
- The pinned object is 12,614,659 bytes with LFS SHA-256 `671c2585e11f0453b643e875df88291ac1cec588d54028ba07d928a1eae5d942`. The initial object was 12,223,210 bytes with SHA-256 `bcdefb87670d3de765269ddb1e4c67b77a9be7bbdea3d20819c7047689fe26a7`. The curation's rename commit removes the old SEG pointer and adds the new one. The matching headers and PR establish the documented source and file schema. The payloads differ, and the reason for their content difference is unverified. [Original add](https://github.com/cBioPortal/datahub/commit/523d076d5ee7576dca75d2ffd22b40761d5e558e) · [Replacement commit](https://github.com/cBioPortal/datahub/commit/cbd05042a160914acb976004decc53a1b7b37800) · [Pinned LFS pointer](https://raw.githubusercontent.com/cBioPortal/datahub/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/difg_glass/data_cna_hg19.seg)
- The public clinical attribute catalogue returned 40 definitions. `PURITY` explicitly derives from `ESTIMATE_SCORE`, which combines stromal and immune scores. The curation names `analysis_estimate_purity` among the sample annotation inputs. ESTIMATE uses gene expression, so inserting the portal purity field into a label for RNA validation would share the predictor modality. There was no ploidy attribute. The separate gene-level profile is `DISCRETE` and has no whole-gene integer coverage guarantee. [Public attribute schema](https://www.cbioportal.org/api/studies/difg_glass/clinical-attributes) · [ESTIMATE method](https://doi.org/10.1038/ncomms3612) · [Pinned gene-level profile metadata](https://github.com/cBioPortal/datahub/blob/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/difg_glass/meta_cna.txt)

## Independent public source checks

| Source | Verified evidence | Remaining gap |
|---|---|---|
| Varn et al., Cell 2022 | STAR Methods separates sequencing-based TITAN purity/ploidy from expression analysis and sends processed copy calls and downstream tables to Synapse. Official supplement captions describe S1 sequencing-center/barcode designations, S2 RNA-seq clinical characteristics, S3 single-cell signature matrix, S4 pathology, and S5–S8 transcriptional signatures and ligand–receptor results. | No absolute-copy supplement or DNA fits identified. PMC attachment requests for S2 returned HTML. The official S3 prefix had article JSON/TXT/XML only, so workbook headers for S2 remain unverified. [Article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189056/#SM1) |
| Barthel et al., Nature 2019 | Methods document TITAN v1.19.1 estimates for WGS and WES from DNA coverage and allelic counts. Public supplement metadata and headers describe sequencing centers, clinical and surgery-level records, neoantigen frequencies and summaries. S7 row 2 includes `Case barcode`, `Case project` and `Tumor Pairs`. S8 row 2 includes `Case barcode`, `Surgery number` and `Sample barcode`. The official cloud inventory has eight XLSX files and the supplement document. | Public header inspection did not find TITAN purity/ploidy or copy segments in the clinical lists. Methods direct processed variants to Synapse. Separate 2019 metadata cannot establish 2022 aliquot overlap. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6897368/) · [Supplement descriptions](https://pmc-oa-opendata.s3.amazonaws.com/PMC6897368.1/NIHMS1540824-supplement-Sup_Info.docx) · [S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC6897368.1/NIHMS1540824-supplement-Sup_Tab7.xlsx) · [S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC6897368.1/NIHMS1540824-supplement-Sup_Tab8.xlsx) |
| *Distinct aneuploid evolution of astrocytoma and glioblastoma during recurrence*, npj Precision Oncology 2023 | The in-house WES analysis uses CNVkit ratios with a pooled blood control and thresholds. The methods mention purity in an amplification threshold and cite Dataset 9. The official 13-sheet workbook labels Dataset 5 as arm-level aneuploidy and Dataset 9 as acquired canonical driver genes. | The Dataset 9 title and methods provide no per-aliquot DNA purity/ploidy table or whole-gene absolute segment schema. The in-house CNVkit sample methods do not establish GLASS SEG provenance. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10517995/) · [Official workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10517995.1/41698_2023_453_MOESM3_ESM.xlsx) |
| GLASS, GLASSx and GBM_TF_analysis repositories | GLASS importer maps TITAN segment total and allele copy fields and publishes code for deriving purity from normal contamination and reading model ploidy. GLASSx LOHHLA code likewise reads TITAN parameters. GBM_TF_analysis README names a `variants_titan_seg_filtered.txt` derived from a Synapse input. The exact filtered filename is absent from its pinned tree. | These are schema and workflow evidence. No checked-in reference-scale GLASS 2022 assay or aliquot fit identified in the pinned trees. [TITAN segment import](https://github.com/fpbarthel/GLASS/blob/333d5d01477e49bb2cf87be459d4161d4cde4483/R/misc/titan2DB.R) · [TITAN parameter import](https://github.com/fpbarthel/GLASS/blob/333d5d01477e49bb2cf87be459d4161d4cde4483/R/misc/titanparams2db.R#L15-L45) · [GLASSx purity/ploidy reader](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/R/snakemake/lohhla_titan_solutions.R#L17-L28) · [GBM_TF_analysis README](https://github.com/GliomaGenomics/GBM_TF_analysis/blob/d56156818625fb0c1ee729687bc5521047453c02/README.md#L49-L67) |

Even a paired public DNA-only purity/ploidy table would leave ratio normalization, allelic ambiguity, coverage and agreement with an independent DNA reference to verify. Segment boundaries or nonzero probe counts alone cannot guarantee the complete CDKN2A interval is measured, particularly in mixed exome and genome workflows. Keep the GLASS test sealed.

## Search and retrieval log

Counts are distinct web-search result references surfaced in each call. The interface supplies no total-hit count. For multi-query calls only the combined count is available.

| Exact query | Returned |
|---|---:|
| `GLASS Varn 2022 glioma longitudinal purity ploidy supplementary Table DNA Titan copy number Glioma longitudinal analysis consortium` | 18 |
| `GLASS Barthel 2019 longitudinal diffuse glioma purity ploidy ABSOLUTE TITAN supplementary tables` | 18 |
| `"Distinct aneuploid evolution" GLASS supplementary purity ploidy copy number` | 19 |
| `cBioPortal difg_glass GATK SEG variants_gatk_seg ploidy purity cBioPortal 1914` | 18 |
| `GLASS glioma "purity" "ploidy" "github" "CDKN2A" copy number seg` | 18 |
| `"variants_titan_seg" GLASS -synapse` | 2 |
| `"variants_titan_params" GLASS -synapse` | 0 |
| `GLASS 2022 "absolute copy number" glioma public data supplementary DNA WGS IDH wildtype GLASSx` | 18 |
| `"Distinct aneuploid evolution of astrocytoma and glioblastoma during recurrence" GLASS purity ploidy GitHub data` | 18 |
| `glioma progression Varn "purity" "ploidy" "TITAN" "S1" GLASS fsvarn` | 18 |
| `"analysis_estimate_purity" "GLASS" DNA ESTIMATE cBioPortal` | 0 |
| `GATK "MEAN_LOG2_COPY_RATIO" "CallCopyRatioSegments" ModelSegments output` | 8 |
| `"Longitudinal molecular trajectories of diffuse glioma in adults" "Supplementary Tables" "purity" "ploidy" dataset`, `"Distinct aneuploid evolution of astrocytoma and glioblastoma" "Dataset 9" "tumor purity" CNVkit`, `"Glioma progression is shaped by genetic evolution and microenvironment interactions" "Table S1" "Table S2" "Table S3" supplements Varn` | 14 combined |
| `NIHMS1803982-supplement-8.xlsx GLASS Varn Cell table S2`, `NIHMS1540824-supplement-Sup_Tab7.xlsx Barthel GLASS supplemental purity ploidy`, `41698_2023_453_MOESM3_ESM.xlsx dataset 9 purity` | 18 combined |
| `"Distinct aneuploid evolution of astrocytoma and glioblastoma" "Dataset 9" "tumor purity" CNVkit` | 4 |
| `"Longitudinal molecular trajectories of diffuse glioma in adults" "Supplementary Table 7" "Supplementary Table 8"` | 16 |
| `"Glioma progression is shaped by genetic evolution and microenvironment interactions" "Table S1" "Table S2" "Table S3" supplements Varn` | 13 |
| `S0092-8674(22)00527-4 mmc2 Varn GLASS supplementary Table S2` (candidate PII, later corrected to S0092-8674(22)00536-0 from PubMed) | 18 |
| `"glioma" "GLASS" "titan_params" ploidy GitHub` | 0 |
| `"GLASS" copy number "variants_titan_seg" Zenodo figshare dryad` | 1 |
| `glioma "GLASS" "TITAN" "purity" "ploidy" data figshare zenodo` | 18 |
| `NCBI PMC AWS S3 article supplementary materials file PMC Open Access Individual files supplementary xlsx endpoint June 2026`, `Varn 35649412 10.1016 j.cell 2022 pii Cell supplementary appendix GLASS Cell` | 18 combined |
| `ESTIMATE Yoshihara Inferring tumour purity stromal immune admixture expression data 10.1038/ncomms3612` | 17 |

The first four strings were also run together as an initial orienting batch before individual calls. That batch surfaced 19 distinct result references. Direct catalogue queries follow. URLs for article methods and supplementary objects are in the source notes above.

| Exact direct call | Response |
|---|---|
| `https://api.github.com/repos/cBioPortal/datahub/contents/public/difg_glass?ref=86690e1ed9752b1dcd50b5657f5f05eafa4b6b78` | HTTP 200, 30 paths |
| `https://api.github.com/repos/cBioPortal/datahub/contents/public/difg_glass_2022?ref=523d076d5ee7576dca75d2ffd22b40761d5e558e` | HTTP 200, 6 paths |
| `https://api.github.com/repos/cBioPortal/datahub/commits?path=public/difg_glass/data_cna_hg19.seg&sha=86690e1ed9752b1dcd50b5657f5f05eafa4b6b78` | HTTP 200, 1 commit |
| `https://api.github.com/repos/cBioPortal/datahub/commits?path=public/difg_glass_2022/data_cna_hg19.seg&sha=cbd05042a160914acb976004decc53a1b7b37800` | HTTP 200, 2 commits |
| `https://media.githubusercontent.com/media/cBioPortal/datahub/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/difg_glass/data_cna_hg19.seg` and `https://media.githubusercontent.com/media/cBioPortal/datahub/523d076d5ee7576dca75d2ffd22b40761d5e558e/public/difg_glass_2022/data_cna_hg19.seg` with `Range: bytes=0-37`, then `bytes=38-43` for each | HTTP 206, 44 header bytes each |
| `https://www.cbioportal.org/api/studies/difg_glass/clinical-attributes` | HTTP 200, 40 definitions |
| `https://api.github.com/repos/fsvarn/GLASSx/git/trees/a6eb018aa0902862eb89cc42dc5b61acfae03a70?recursive=1` | HTTP 200, 639 paths, complete tree |
| `https://api.github.com/repos/fpbarthel/GLASS/git/trees/master?recursive=1` | HTTP 200, 388 paths at `333d5d01477e49bb2cf87be459d4161d4cde4483`, complete tree |
| `https://api.github.com/repos/GliomaGenomics/GBM_TF_analysis/git/trees/main?recursive=1` | HTTP 200, 2,194 paths at `d56156818625fb0c1ee729687bc5521047453c02` |
| `https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC9189056&max-keys=30` | HTTP 200, 3 objects |
| `https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC6897368&max-keys=30` | HTTP 200, 29 objects |
| `https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC10517995&max-keys=30` | HTTP 200, 11 objects |
| `https://pmc.ncbi.nlm.nih.gov/articles/instance/9189056/bin/NIHMS1803982-supplement-8.xlsx` with and without `?download=1`, plus `https://ars.els-cdn.com/content/image/1-s2.0-S0092867422005360-mmc3.xlsx` | No Varn S2 workbook header. PMC returned HTML and Elsevier returned HTTP 403. |
