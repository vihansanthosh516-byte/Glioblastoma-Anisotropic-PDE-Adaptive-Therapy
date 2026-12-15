# MOSAIC public metadata scout

Decision: no verified public numeric absolute DNA segments with full CDKN2A coverage. Do not count as eligible.

- [Preprint v1](https://www.biorxiv.org/content/10.64898/2026.02.26.708154v1.full) reports 89 newly diagnosed IDH-wildtype GBM patients, age range 37.1–89.2, matched WES and bulk RNA, with baseline-only integration and 15 paired longitudinal samples. This supports adult primary baseline pairing at cohort level; patient-level independent matching and pretreatment status cannot be verified from public records here. The preprint says the MOSAIC data are not publicly available and a representative 60-patient subset may be requested.
- [EGA dataset EGAD50000001352](https://ega-archive.org/datasets/EGAD50000001352) describes 10 GBM patients with bulk RNA, WES, clinical and other modalities. Access requires request and approval. Public file listing shows eight files by ID/type/size, without numeric segment schema, absolute copy-number units, or locus coverage. This subset cannot be assumed identical to the 89-patient cohort or independent of other datasets.
- [MOSAIC Window](https://www.mosaic-research.com/mosaic-window) directs researchers to EGA access. [Public reproducibility repository](https://github.com/CoderJacques/traeuble_gbm_reproducibility) describes code; repository tree has no obvious segment files. Its WES notebook references `wes/cnv_data.csv`, a private mounted clinical CSV, and `CNA_Genes.txt` with GISTIC q-values. These references do not establish public availability, absolute numeric segments, or CDKN2A interval coverage. Repository attribution to authors was not independently verified.
- No assay values or patient records opened. No login or contact. TCGA/CPTAC excluded. No public segment file verified. No eligibility count inferred from modality totals.

## Search log
Counts below are distinct search-result IDs returned by the search tool per individual query, not web-wide hit totals.

| Search string | Returned count |
| --- | ---: |
| `"10.64898/2026.02.26.708154" MOSAIC data availability` | 12 |
| `MOSAIC glioblastoma 89 WES RNA 2026 data availability segments` | 18 |
| `"708154" "github" MOSAIC glioblastoma` | 6 |
| `"Korbinian Traeuble" "MOSAIC" copy number segments data github` | 12 |
| `"MOSAIC" "glioblastoma" "GISTIC" "segments" Owkin public data` | 4 |
| `"EGAD50000001352" "segments" copy number` | 1 |
| `"MOSAIC" "Traeuble" "copy number" "absolute" segments` | 2 |
| `"traeuble_gbm_reproducibility" "cnv_data.csv" segments` | 0 |
| `"MOSAIC" "GBM" "absolute copy number" segments public WES` | 12 |
