# Track A brief for Dr. Rockney (2026-12-05)

## What Track A is

Track A asks whether gene expression from glioblastoma tissue can tell **tumor core** from the **infiltrating edge** (where tumor cells spread into brain and where recurrence usually starts). The right answer comes from a pathologist or from MRI-guided sampling, never from the genes themselves. Every test has a written plan locked before I look at the outcome, and is run once.

## Data I have used so far (all human patient tissue)

| Dataset | What it is | How I used it |
|---|---|---|
| GBM-Space (De Jong et al., Nature 2026; E-MTAB-17164) | 97 Visium spatial sections, 12 patients; a pathologist marked Ivy GAP regions on 32 sections from 6 patients | Main region tests |
| Ivy GAP (Allen Institute) | Laser-microdissected regions (leading edge, infiltrating, cellular tumor), about 10 tumors | Earlier exploratory edge-vs-core test |
| SNUH, Artzi, Yu, Petti and other multi-region sets | Small regional cohorts | Earlier tests, now used up |

## What I found

1. **Tumor-cell density explains most of the core/edge difference** at spot level. Density alone separated pathologist core from edge with AUROC about 0.91-0.93.
2. A published edge-vs-core gene signature ranked **backwards** (AUROC about 0.39), because its "edge" genes are malignant-cell genes, which are densest in the core. After removing density, the signatures carried little core/edge signal.
3. A model trained on one labelled section ranked core/edge well on the same patient's other sections (AUROC 0.88-0.97), but no new method beat simple baselines on fresh data.
4. Main limit: only 4-6 patients had pathologist labels at more than one site.

## Proposed research question

**How much of the reported core-vs-edge biology in glioblastoma is explained by tumor-cell content, and does any edge signal remain after accounting for it?**

## Larger human tissue datasets for this question (no cell lines, no cultured cells)

| Dataset | Patients / samples | Region label | Notes |
|---|---|---|---|
| **Gill et al. PNAS 2014, GEO GSE59612** | 27 patients, 75 tumor samples (39 enhancing, 36 non-enhancing) + 17 normal brain | MRI-localized biopsies: contrast-enhancing core vs non-enhancing FLAIR edge | Best fit. Screened before, never analyzed here. Open. |
| Ivy GAP | ~10 tumors, 122 RNA-seq samples | Pathologist-guided microdissection | Partly used before; flag as not fresh. |
| Andrieux et al. Genome Med 2023 | 10 patients | Core, rim, invasive margin + sorted 5-ALA+ / 5-ALA- cells | Sorted fractions directly separate tumor cells from mixed tissue. Accession not yet found. |
| Ravi et al. Cancer Cell 2022 (Dryad) | Visium, tumor core / infiltration codes | Whole-section labels; H&E images included | Could be pathologist-annotated per spot. |
| Darmanis 2017, GSE84465 | 4 patients, 3,589 single cells | Core vs periphery | Small, but single-cell. |
| TCGA-GBM | ~170 RNA-seq (plus arrays) | None | For building and checking a purity model on large N. |
| CPTAC-GBM | 99 tumors, RNA + proteomics | None | Protein-level check of purity effects. |
| UPenn-GBM (TCIA) | 630 patients, MRI | None | Used in my integration track; genomics breakdown not confirmed. |
| CGGA | 1,018 samples, mixed grades | None | Large, but not GBM-only and no regions. |

Counts are from the papers or portals; some (Andrieux accession, UPenn genomics, Abdelfattah design) are not yet verified.

## Questions for you

1. Does the density explanation make sense, or should edge genes still appear in mixed spots for a reason I am missing?
2. Is Gill's MRI-based enhancing vs non-enhancing split a good stand-in for core vs edge?
3. Which datasets would you add, especially human tissue with region labels?
4. What would make this result convincing to you as a reviewer?
5. Should the question be the audit of published signatures, or the search for a density-independent edge signal?
