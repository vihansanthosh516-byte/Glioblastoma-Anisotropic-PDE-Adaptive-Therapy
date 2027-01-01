# Integration study: regional MRI and tumor RNA in glioblastoma

**Result.** Neither of the two prespecified pilot analyses established a consistent difference in the bulk MESlike2 RNA program. MRI-derived distance from the tumor center gave mixed directions across patients. A separate cohort provided a suggestive association with MR spectroscopy in nonenhancing tissue, with uncertainty spanning zero.

## Research question and results

Can MRI-derived features track a fixed tumor-biology program across biopsy sites within the same person? We used the published hypoxia- and glycolysis-associated Neftel MESlike2 signature in both cohorts. Each patient contributed one estimate. The protocols were committed before fitting either contrast. [Neftel signature](https://doi.org/10.1016/j.cell.2019.06.024) · [Mathur protocol](integration_mri_biology_pilot_protocol_2027-01-01.md) · [STEMRI protocol](integration_stemri_pilot_protocol_2027-01-01.md)

| Study | Eligible participants and tissue | Median within-patient association | Conservative 95% interval | Directions and exact sign test |
|---|---|---:|---:|---|
| Mathur, relative distance from MRI-defined centroid. Adjusted for purity and enhancement. | 10 patients, 88 biopsies, 48/50 genes | +0.208 per 0.25 of the relative distance scale | −0.261 to +0.410 | 6 positive, 4 negative, two-sided p = 0.754 |
| STEMRI, higher versus lower choline-to-N-acetylaspartate index (CNI) within nonenhancing FLAIR. | 10 patients, 20 biopsies, 49/50 genes | +0.184 for CNI+ minus CNI− | −0.206 to +0.586 | 8 positive, 2 negative, two-sided p = 0.109 |

The table gives pilot estimates on separate expression scales. Mathur uses quantile-normalized log2(TPM+1), and STEMRI uses log2(CPM+1). The intervals are exact sign-based median intervals with 97.85% nominal coverage at 10 independent observations because the sign distribution is discrete. They describe uncertainty in the median person-level estimates. The cohort selection and the noise in each patient slope limit inference to like studies.

### MRI-defined distance

The prespecified expectation was lower MESlike2 expression nearer the periphery. Four of ten patients showed that direction. The same 4-to-6 split held before adjustment. Replacing genomic purity with histologic purity on 81 identical biopsies kept the overall sign counts, although two individual patients changed directions. Leaving out any one patient gave a median between +0.195 and +0.220. Six of ten patients preserved their adjusted sign in every estimable single-biopsy deletion. These checks support caution about a universal radial gradient. [Mathur source](https://doi.org/10.1016/j.cell.2023.12.013) · [Aggregate values](../output/integration_mathur_mes2_2027-01-01.json)

### MR spectroscopy

Among ten CNI+/CNI− pairs sampled within nonenhancing FLAIR, eight had higher MESlike2 scores at CNI+ sites. One of these eight differences was about 0.0001. Leaving out one patient at a time gave medians between +0.108 and +0.259. This is a lead about metabolic imaging and bulk RNA. A CNI contrast addresses a different imaging measure than the Mathur radial slope. [STEMRI trial](https://doi.org/10.1126/sciadv.adi0114) · [Released expression and site metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE239379) · [Aggregate values](../output/integration_stemri_mes2_2027-01-01.json)

## Prior evidence and next test

Mathur reported associations between MRI geometry and cohort-derived transcriptomic modules, including a contrast-enhancing extracellular-matrix program. Earlier spatial work reported core enrichment of hypoxia-associated MES2. STEMRI already reported enrichment of stem-like cells and a distinct stemness RNA signature in high-CNI regions. This project estimates consistency for one external RNA module with patient-level uncertainty, and gives no new-method claim. Its bulk RNA scores can reflect changes in cell composition as well as expression within cells. [Mathur](https://doi.org/10.1016/j.cell.2023.12.013) · [Prior spatial MES2 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10337060/) · [STEMRI](https://doi.org/10.1126/sciadv.adi0114)

| Candidate for more evidence | Verified fit and gap |
|---|---|
| Hu 2023 | The prior Integration gate used 95 biopsies from 25 patients. Its routine MRI and tissue features addressed new-patient transfer and all targets failed the gate. Published inputs checked here do not establish the same normalized distance or local CNI. [Previous result](integration_bamd_gate1b_result_2026-11-12.md) |
| BioNet, Columbia | Published study reports quantitative biopsy MRI and RNA-derived program scores for 69 biopsies in 31 recurrent cases plus 31 biopsies in five other patients. The published Figshare v3 record lists a data dictionary and an 11.43 GB archive, gives no license value in the API, and the direct file probes did not return a readable file. The published scores and recurrent population differ from the primary-disease MESlike2 pilots. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11490546/) · [Release metadata](https://api.figshare.com/v2/articles/23950584/versions/3) |
| STEMRI continuous measurements | The public Table S11A and GEO metadata join to 23 sequenced nonenhancing FLAIR biopsy sites in 14 patients with diffusion and spectroscopy data. This is the same cohort as the second pilot. A different contrast on these biopsies would be exploratory. [Imaging supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC10624352.1/sciadv.adi0114_sm.pdf#page=18) |
| Warsaw | The open release links preoperative MRI, tissue marker results and survival by patient. The eligibility audit found 60 clear grade 4 IDH-wildtype cases with a joined MRI radiomics record, CDKN2A/B status and usable survival fields. This supports a separate patient-level question with modest sample size. It provides no repeated MRI-localized tissue samples for these contrasts. [Release](https://zenodo.org/records/22205631) |

The two pilot experiments are complete. A confirmatory study needs a new cohort with the same imaging contrast and assay support. For the distance analysis, request the MRI-derived centroid and boundary distances, biopsy-level CE and purity, and tissue RNA linked by biopsy ID, with multiple biopsies per patient. For the spectroscopy analysis, seek paired nonenhancing high- and low-CNI biopsies and linked RNA in a new patient cohort. No matching public confirmation cohort was verified in this search.

## Reproducibility

Both scripts use Python 3.14, NumPy, SciPy and openpyxl. Supply the official source files linked in each protocol plus the pinned Neftel module TSV. The scripts reject an existing output path. Published workbooks and molecular counts are not redistributed here.

```text
python src/integration_mathur_mes2.py <Mathur-S1.xlsx> <Mathur-S5.xlsx> <Neftel-modules.tsv> <new-output.json>
python src/integration_stemri_mes2.py <STEMRI-series-matrix.txt.gz> <STEMRI-counts.tsv.gz> <Neftel-modules.tsv> <new-output.json>
```

The Mathur runner's first invocation stopped on the technical header check before loading any RNA values. The parser was corrected and committed with the analysis rules intact. Each successful scoring run wrote one aggregate result.
