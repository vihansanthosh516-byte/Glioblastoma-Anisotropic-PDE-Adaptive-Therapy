# Integration: search for a cohort to replicate the STEMRI lead (2027-01-01)

**Outcome.** No checked cohort qualified for either route. No protocol was locked, no test was run, and no expression value was opened. The STEMRI lead (8 of 10 patients, interval including zero) stays an unreplicated pilot result. This is a partial search, not proof that no cohort exists; see "Not finished".

## What a cohort had to have

- **Route 1 (spectroscopy):** new patients with glioblastoma, preoperative MR spectroscopy, high- and low-CNI biopsies from nonenhancing FLAIR tissue in the same patient, and RNA joined to each biopsy.
- **Route 2 (distance, as in Mathur):** new patients with several biopsies each, relative distance from the MRI centroid to the segmented boundary, enhancement, purity, and RNA joined to each biopsy.

## Cohorts checked

"Source file" means released metadata was read. "Paper" means only the article or its page was read, sometimes through an automated page summary, so those rows are less certain.

| Cohort | Checked in | What fits | Why it does not qualify |
|---|---|---|---|
| Odense PET biopsies, [GSE242838](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242838), [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12833548/) | Source file (series matrix) and paper | 23 RNA samples. All 6 apparent patients have at least one hypermetabolic and one hypometabolic sample. Open count table. | PET uptake, not spectroscopy. Released labels do not say whether a site was nonenhancing FLAIR. GEO has no patient field; the patient is inferred from the digit in the sample name. |
| Curtin et al., [preprint](https://www.biorxiv.org/content/10.1101/2022.03.23.485500), published 2026-12-24 as doi 10.1093/neuonc/noag329 | Paper | 58 patients, 195 image-localized RNA samples, mean 3.5 biopsies per patient, diffusion and perfusion MRI | No spectroscopy or biopsy distance reported. Purity not addressed. Part of the counts (syn52256644) is the Hu 2023 deposit this project already used. Metadata not opened (see below). |
| Amsterdam FRONTIER, [imaging](https://pmc.ncbi.nlm.nih.gov/articles/PMC7058442/), [methylation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643482/) | Paper | Closest imaging design: spectroscopy CNI plus 174 stereotactic biopsies, several per patient, coordinates and distances to the tumor surface | No RNA assay reported. CNI missing at 36 sites. About 10 IDH-wildtype glioblastoma patients, 7 in the methylation set. No data statement found. |
| Oslo MR elastography, [PMC10102831](https://pmc.ncbi.nlm.nih.gov/articles/PMC10102831/) | Paper, including its per-biopsy table | 22 RNA biopsies, 8 IDH-wildtype patients, coordinates recorded, code and data stated as released | No spectroscopy. At most 3 RNA biopsies per patient, so the Mathur model (intercept, distance, purity, enhancement) has no residual degrees of freedom when all terms vary. |
| Freiburg spectroscopy and expression, [PMC4924099](https://pmc.ncbi.nlm.nih.gov/articles/PMC4924099/) | Paper | Spectroscopy and genome-wide expression in 20 patients | Tissue came from enhancing tumor, with one selected spectrum per patient. No within-patient pair. |
| Emory spectroscopic MRI biopsy, [PMC10975697](https://pmc.ncbi.nlm.nih.gov/articles/PMC10975697/) | Paper | Cho/NAA-guided stereotactic biopsy | The biopsy is one example patient with an IDH-mutant astrocytoma. No RNA reported. |
| GLIOXY, [PMC13743575](https://pmc.ncbi.nlm.nih.gov/articles/PMC13743575/) | Paper | Nonenhancing FLAIR targets, IDH-wildtype | One hotspot per patient, no low-signal control, no transcriptomics (stated by the authors). |
| Radiological-zone biopsies, [PMC13630856](https://pmc.ncbi.nlm.nih.gov/articles/PMC13630856/) | Paper | 45 IDH-wildtype patients, 161 MRI-guided biopsies | Targeted qRT-PCR rather than transcriptome. No spectroscopy. Data on request. |

## Strongest lead for each route

**Route 2, Curtin et al.** The part that may be new is batch D6 (Synapse syn74801419). Three things are missing:

1. The per-biopsy metadata file in the authors' `LeeCurtin/HGG_Monocle_CIBERSORTx` repository. This session was refused access, and the user got a 404 page on 2027-01-01, so its columns are unknown.
2. A relative centroid-to-boundary distance and a DNA-based purity value for each biopsy. The paper reports neither.
   Update, 2027-01-01: the [supplementary methods](https://www.biorxiv.org/content/biorxiv/early/2026/09/12/2022.03.23.485500/DC2/embed/media-2.pdf) say the authors obtained three-dimensional biopsy coordinates and segmented the MRI abnormalities, so they could compute the distance. [Tables S2 and S3](https://www.biorxiv.org/content/biorxiv/early/2026/09/12/2022.03.23.485500/DC1/embed/media-1.pdf) give cohort totals only: 46 of 54 patients with known status are IDH-wildtype, 153 of 202 samples are primary, and 72 of 195 located samples are nonenhancing. No per-biopsy row, coordinate or purity value is in the supplement.
   Size: the public [Synapse page](https://www.synapse.org/Synapse:syn74801419) describes D6 as 45 biopsies from 15 high-grade glioma patients, a mean of 3 each. The Mathur model needs at least 5 biopsies in a patient when distance, purity and enhancement all vary, so D6 alone probably cannot support an exact replication. The per-patient counts are not known.
3. Proof that D6 patients are not in Hu 2023 or any other set used here. Primary and recurrent cases must also be separated (the recurrent subcohort is 38 samples from 12 patients).

Synapse needed a login for the earlier Hu counts, so the same is likely here.

**Route 1, FRONTIER.** The missing item is RNA. The question for the authors is whether frozen tissue or RNA exists for biopsies with a valid CNI value in nonenhancing FLAIR tissue.

GSE242838 could support a separate PET question. It is not a replication of CNI and must not be reported as one.

## How large a replication should be

With the same two-sided exact sign test at 0.05, and if the true share of patients with a higher high-CNI score were 80% (the pilot value, which may be too optimistic):

| Patient pairs | Needed in one direction | Chance of passing |
|---:|---:|---:|
| 6 | 6 | 26% |
| 10 | 9 | 38% |
| 20 | 15 | 80% |

A new cohort should aim for about 20 patient pairs. These figures are binomial calculations, not results from data.

## Not finished

- Two GEO keyword searches returned 29 and 60 series (overlapping). Their individual records were not all screened, so an eligible GEO series could still be there.
- The 2026 preprint by Flick et al. on MRI graph models of nonenhancing high-grade glioma (doi 10.64898/2026.06.18.733053) was seen only as an abstract. Its authors overlap with Hu 2023, so patient overlap is likely.
- The preprint by Salatino et al. on multi-region biopsies (doi 10.64898/2026.04.07.717044) was seen only as an abstract.
- EGA and dbGaP were not searched directly.

## Source record

`GSE242838_series_matrix.txt.gz`, SHA-256 `f0a0949759286932febc9fcb5530bc64d85fbb9f53fba34236a842e779f3c26b`. Only the metadata lines above the data table were read. The count workbook was not downloaded.
