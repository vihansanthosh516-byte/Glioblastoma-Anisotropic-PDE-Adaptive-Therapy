# Track A locked pre-registration: tumor-spot-only test, Greenwald GSE237183 Visium (2026-12-10)

Same samples as the spent Greenwald pseudobulk test (2026-12-09). New question. Second-tier evidence.
Locked before any spot-level expression was examined. One run.

**Patients.** ZH881, ZH916, ZH1019 (each has a T1 contrast-enhancing section = core and an infiltrating section = edge).
**Malignant spot call.** Identical rule to `paper/trackA_pai_tumorcell_prereg_LOCKED_2026-12-10.md`
(>= 500 counts; log2 CP10k+1; genes in >= 10% spots; chr7 minus chr10 mean z; 2-component GMM, posterior >= 0.95;
exclude patient if component means differ < 0.1).
**Score / primary / bar.** Frozen 50-gene hypoxia program z-scored within patient across malignant spots; stratified AUROC
(core=1), within-patient permutation 10,000 (seed 202612103). PASS = AUROC >= 0.60, p < 0.05, core > edge in all
eligible patients with >= 20 malignant spots per region.
**Weak points.** Visium spots mix 1-10 cells, so a "malignant spot" still contains normal cells; 3 patients.
