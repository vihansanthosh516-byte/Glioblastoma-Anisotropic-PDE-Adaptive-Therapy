# Track A dataset search ledger (2026-12-06)

Five parallel searches (bulk, single-cell, spatial, MRI-guided biopsies, purity cohorts). Human patient tissue only; no cell lines, cultures, organoids or xenografts (Dr. Rockney's advice). "Verified" = checked on GEO/portal/paper this session.

## Region-labelled human GBM tissue

| Dataset | Patients / samples | Region label | Access | Status here |
|---|---|---|---|---|
| Gill 2014, GSE59612 | 27 RNA patients; 39 CE / 36 NE + 17 normal | MRI enhancing vs non-enhancing | Open | ANALYZED 2026-12-06 (density AUROC 0.89) |
| GBM-Space, E-MTAB-17164 | 12 (6 pathologist-labelled) | Pathologist Ivy GAP, per spot | Open | SPENT |
| Ivy GAP | ~10 tumors, 122-270 RNA samples | Pathologist-guided microdissection | Open | Partly exposed (SenMayo test); usable with flag |
| **Petti/Khan core-to-edge, GSE318562 (Visium) + Zenodo 20709378** | 9 IDHwt patients, 22 Visium sections; Xenium 6 patients | Core vs edge per specimen (author table `spatial_data_metadata.txt`; not in GEO fields except WU1221) | Open | **Next to analyze**: section-level core vs edge; never scored |
| Hu 2023 Nat Commun (Swanson, Mayo) | 68 HGG patients, 313 MRI-localized biopsies, RNA + CNV | Continuous MRI habitats | To check | Used in integration Gate 1b; fresh for this question only with a flag |
| Mathur 2024 Cell (3D whole tumor) | 10 GBM, ~10 navigated samples each | MRI coordinates | To check | Lead |
| Andrieux 2023 Genome Med | 10 patients; core, rim, margin, sorted 5-ALA +/- | Surgical/5-ALA | Accession not found | Lead |
| Aubry 2015 Oncotarget | neuronavigated core vs beyond margin | MRI/navigation | To check | Lead |
| Fazi 2015 Oncotarget | paired core vs peritumoral | Surgical | To check | Lead |
| Mangiola 2013, GSE13276 | 5 patients; tumor mass vs tissue 2 cm outside (non-infiltrated white matter) + 3 normal WM | Surgical distance | Open, Affy U133A | Verified; "edge" is mostly normal brain, weak fit |
| GSE197543 | 5 patients, centre vs peripheral infiltration, scRNA | Surgical | Open | Immune-focused |
| GSE84465 (Darmanis 2017) | 4 patients, ~3,589 cells, core vs front | Surgical | Open | Region in paper, not GEO |
| GSE182109 | 18 patients, 44 samples, scRNA, multi-region | "regions", not core/edge | Open | Weak label |
| Greenwald 2024, GSE237183 | ~5 surgeon-annotated tumors | Navigation regions | Open | Small |
| Sonpatki 2026, Zenodo 17572905 | 17 Visium patients | Computed, not pathologist | Open | Label quality weak |
| EGAD00001015516 | 12 tumours, multi-region scRNA | Niches | Controlled | Pending release |
| EGAD00001007860 (G-SAM) | bulk RNA, Ivy-linked labels | ? | Controlled | Lead |

## Independent purity cohorts (to validate a tumor-content score)

| Cohort | n GBM | Independent purity | Access |
|---|---|---|---|
| TCGA-GBM | ~150+ RNA-seq | ABSOLUTE, CPE (Aran 2015), methylation LUMP | Open |
| CPTAC-GBM | 99 | WES/WGS purity; pathology tumor % to check | Open |
| GLASS | 200+ | WES VAF purity | Synapse DUA |
| CGGA | 1,018 (mixed grades) | none found | Open |

Caution: RNA-based purity tools (e.g. GBMPurity) are not independent of expression.

## Next actions (in order)
1. Petti GSE318562: download RAW + author metadata; section-level density test (third cohort).
2. TCGA-GBM: download RNA + ABSOLUTE/CPE; check the 50-gene density proxy against DNA purity.
3. Check Hu 2023, Mathur 2024, Aubry 2015, Fazi 2015, Andrieux 2023 data availability.
4. Second-pass search for names not yet reached (Kim 2015, Lee 2017, Petry, Pai, Mussa, Heidelberg 5-ALA cohorts).

## 2026-12-10 search (claude) — fresh tumor-cell region data
| Dataset | Design | Status |
|---|---|---|
| GSE273274 (Nanjing 2024) | 3 pts, core vs surround, 10x | USED 2026-12-10 (1/3 eligible) |
| GSE275293 (Stanford 2024) | core vs margin | Only myeloid cells public -> unusable |
| GSE116621 (Levitin 2019) | 1 pt, MRI CE core vs margin, grade III astrocytoma | Unused, 25 MB, not GBM |
| Patel 2024 NOA (PMID 38616896) | 5-7 recurrent HGG, MRI CE vs NE, snRNA | No public accession found; ask authors |
| eLife 92678 (center/periphery) | immune focus | No accession found |
