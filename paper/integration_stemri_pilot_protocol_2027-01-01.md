# Integration pilot: MR spectroscopy and biopsy MES-like RNA in STEMRI

Protocol fixed on 2027-01-01 before opening count values. This uses the same externally defined MESlike2 gene set as the Mathur pilot in a separate patient cohort. It asks about local MR spectroscopy rather than radial geometry.

## Question

Among preoperative, nonenhancing FLAIR-region biopsies, is the bulk Neftel MESlike2 expression score different between higher and lower choline-to-N-acetylaspartate-index (CNI) sites sampled within the same patient? The primary contrast is CNI+ minus CNI−. The question is two sided. The source publication reported paired differences in stem-like cell content and a related stemness RNA signature. MESlike2 represents a hypoxia- and glycolysis-associated RNA program selected for the earlier Mathur question. The two cohorts measure different imaging features.

## Data and analysis

- Use [GEO GSE239379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE239379) series-matrix metadata and the released raw-count table. The [STEMRI paper](https://doi.org/10.1126/sciadv.adi0114) defines CNI above and below 2 for image-localized biopsy groups. The series-matrix metadata contain 51 sequenced biopsies across 16 patients, with both nonenhancing FLAIR/CNI groups in 10 patients.
- Join specimen names exactly after removing the documented labels ` biopsy` from GEO sample titles and `.genes.results` from count column names. Require unique keys and full set equality. Select the two FLAIR/CNI classes by the published metadata. Use no clinical outcomes.
- Use the identical fixed 50-gene Neftel MESlike2 signature. For each symbol following the Ensembl identifier in the count row key, sum rows sharing the same exact symbol, then compute log2(CPM+1) using total counts across all rows in each sample. Score the arithmetic mean over matched genes. Stop if fewer than 40 genes match or any input count is invalid.
- Within each patient with both classes, subtract the mean CNI− score from the mean CNI+ score. Weight patients equally. Report the median, conservative sign-based 95% interval, counts by sign, and a two-sided exact sign test. Treat the contrast as inconclusive if the interval includes zero. Use leave-one-patient-out medians as a sensitivity. All of the remaining cases are excluded from the paired effect estimate.

The sample contains only 10 pairs and is from one study. CNI can reflect tissue composition, and the bulk transcript score cannot isolate malignant cells. Restrict inference to this measured regional association. Independent confirmation of the Mathur distance result would require the same MRI geometry exposure.
