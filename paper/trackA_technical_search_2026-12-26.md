# Independent measurement checks for GLASS

[ENA metadata audit](../output/trackA_ena_technical_2026-12-26.json) verifies listed FASTQ locations, byte counts and checksum fields, not actual file integrity. No reads or assay values opened. Public metadata and listings do not establish reuse permission, patient independence or biological validation. Verify study conditions and attribution before acquisition.

| Source | Evidence | Limit |
|---|---|---|
| [GSE223064](https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223064) | 7 paired-end bulk GBM RNA runs, 30.51 GB | Regional samples can repeat donors. Prefer this for an identical-read technical comparison only. |
| [GSE287371](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287371) | 22 single-end RNA runs, 21.29 GB | Trial context and library layout differ. Do not pool with paired-end data. |
| [SEQC-II](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA489865) | 10 BioSample IDs span WXS and WGS. Entire project about 21.23 TB. | [Cell line benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC11188507/). Technical replicates and mixtures cannot count as patients. No bulk download. |
| [St. Jude clinical genomics](https://stjude.cloud/studies/clinical-genomics) | [Human three-platform program](https://pmc.ncbi.nlm.nih.gov/articles/PMC8102307/) | Pediatric, [application required](https://docs.stjude.cloud/genomics-platform/getting-started/making-a-data-request). Same aliquot and target coverage unverified. |
| [GBM ecosystem study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081307/) | Exome or genome with single-nucleus RNA | No verified dual-platform pairs and possible GLASS overlap. |
| [Glioma study](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.861078/full) | Panel and FISH | Neither establishes the required whole-gene exome reference. |

## Decision

Keep [GLASS](trackA_glass_exome_2026-12-26.md) sealed. No direct patient benchmark verified. The attempted GDC WXS workflow query failed at the network layer and cannot be counted as negative evidence.

For RNA, preserve read identity and compare the published [GLASS processing](https://www.barthel-lab.com/publications/data/2022_Cell_GLASSx.pdf) with [GDC STAR](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) before any biological test. Check library orientation, reference versions and predictor gene mapping. Report missing features and within-library expression differences without fitting a conversion or passing kallisto values into the frozen scorer. Even perfect technical agreement would not validate deletion detection. For DNA require independent matched human tumor material with documented whole-gene coverage and adjudication. No approval or access request submitted.
