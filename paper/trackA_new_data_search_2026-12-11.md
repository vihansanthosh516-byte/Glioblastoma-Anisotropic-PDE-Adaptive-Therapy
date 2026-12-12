# Track A new region-data search (2026-12-11)

Goal: find untouched human GBM core-vs-edge single-cell data to retest MERIT (`paper/trackA_microenv_result_2026-12-11.md`). Metadata only; no expression opened.

| Dataset | Design | Access | Status for a fresh test |
|---|---|---|---|
| Purzner et al. 2026, Research Square rs-9590848 (Toronto) | 472,089 cells, 32 biopsies, 5 GBM patients, tumour-to-brain axis | GEO accession withheld for review | **Best lead.** Not public. Needs author request. |
| Petti et al. (MGH/WashU), GSE318564 scRNA, GSE316917 + GSE335275 Xenium, GSE318562 Visium | 3 verified scRNA Core/Edge pairs (WU-1225, WU-1226, GBM034); Xenium labels only in titles for WU1221 | Public GEO + Zenodo (CC BY 4.0) | Never scored here (metadata screen only, `paper/trackA_alternate_dataset_plan_20261101.md`). Small: 3 pairs. Usable only as a small locked descriptive test. |
| Sonpatki et al. 2026 Nat Commun (Stanford), UCSC `multiomic-gbm` | 6 matched core/peri patients (core:GBM 89,892 cells; peri:GBM 52,869) | Public | **Spent.** Core/peri labels used by old scripts (`src/01_load_and_filter.py`, `src/88_cgat_leak_free.py`). |
| Pai/Tsankova 2025 Cancer Res | 4 HGG core/margin snRNA | Public | **Spent.** Already the "Pai" MERIT training cohort. |

Weakest point: the only public untouched set has 3 patient pairs, below the earlier six-donor floor. A win there would be weak evidence.
