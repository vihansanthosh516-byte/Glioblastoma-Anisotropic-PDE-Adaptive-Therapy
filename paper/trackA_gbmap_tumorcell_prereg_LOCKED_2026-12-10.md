# Track A locked pre-registration: tumor-cell-only core vs periphery in GBmap (Wu 2020, Yu 2020) (2026-12-10)

**Data.** Core GBmap (Ruiz-Moreno et al.; CELLxGENE collection 999f2a15-3d7e-440b-96ae-2c806799c08c, core_gbmap.h5ad).
Cells with obs `sector` in {Core, Periphery}. Darmanis2017 cells are EXCLUDED (already used). Remaining: Wu2020 and Yu2020 (fresh to this project).
Locked after reading obs metadata only (cell counts), before any expression value was read. One run.

**Cells.** obs annotation_level_1 == "Neoplastic" (GBmap's malignant call).
**Patients (unit = donor_id).** Eligible = >= 20 neoplastic cells in BOTH sectors. From metadata counts:
Wu2020 YCM (612/743); Yu2020 S1 (231/46), S3 (127/39), S6 (192/83), S12 (158/39). Others (LWZ, PXC, ZBY, S2, S5, S11, S13, S15) are descriptive only.

**Expression.** raw/X counts if present, else X; log2(count / cell total * 1e4 + 1); genes by var feature_name (raw/var if raw used).
**Score (frozen).** 50-gene hypoxia/MES program (`output/trackA_density_adjusted_edge/density_proxy_genes.json`),
each gene z-scored within patient across that patient's neoplastic cells; mean.

**Primary (unit = patient).** Per-patient AUROC (Core = 1). PASS = (a) core > periphery (AUROC > 0.5) in a one-sided sign test
p < 0.05 across the 5 eligible patients (needs 5/5; floor 1/32 = 0.031) AND (b) stratified AUROC (weights n_core*n_periph) >= 0.60.
**Secondary.** Bastola / Saadawy; cell-cycle (MKI67, TOP2A); GBmap annotation_level_3 MES-like fraction core vs periphery.

**Weak points stated in advance.** Sector definitions differ by study (surgical core vs periphery; not MRI-defined);
mixed platforms (Yu2020 STRT-seq; Wu2020 BD Rhapsody); small periphery cell counts; prior art already reports this gradient
(see `paper/trackA_prior_art_tumorcell_gradient_2026-12-10.md`), so this is replication only.
