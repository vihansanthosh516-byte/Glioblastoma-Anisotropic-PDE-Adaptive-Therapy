# A23 independent validation search · 2026-12-22

Download nothing yet. [Metadata counts and rules](../output/trackA_gdc_refresh_2026-12-22.json) show at most 25 additional primary sample matches against a minimum of 50 patients and 15 per class. Even pooling projects would fall short. No test or class counts opened.

| Project | Evidence and weakest point | Access |
|---|---|---|
| [HCMI-CMDC](https://portal.gdc.cancer.gov/projects/HCMI-CMDC) | 53 paired brain cases, 21 with STAR counts and AscatNGS gene calls linked to the same primary sample. Histology and independence unverified. | A metadata, open file flag |
| [CPTAC-3](https://portal.gdc.cancer.gov/projects/CPTAC-3) | 177 shared primary cases, 4 without a prior file match. Reissued files could hide overlap. Keep both prior studies closed. | A metadata, open file flag |
| [GLASS](https://www.synapse.org/glass) | RNA and DNA subsets require overlap, workflow and specimen verification. | U |
| [Samsung](https://ega-archive.org/studies/EGAS00001001800) | Longitudinal exomes and transcriptomes. Insufficient independently verified primary pairs. | [C](https://ega-archive.org/datasets/EGAD00001002143) |
| [UK glioma genomes](https://www.nature.com/articles/s41467-025-59156-9) | WGS alone cannot establish compatible RNA. | [C](https://www.genomicsengland.co.uk/research/data) |

[Reproduction](../src/trackA_gdc_refresh.py) uses live GDC brain-site metadata, inclusive of other diagnoses. Case counts include normal or model files before tracing the associated entities through aliquots to primary sample IDs. Exclude cases matching either historical file UUID. TCGA excluded before sample linkage. Site coding outside Brain and alternative processing pipelines are outside this bound. No permission for redistribution inferred. Assay download sizes and file licenses unverified. Next screen GLASS sample metadata for nonoverlap and absolute calls before considering any assay access.
