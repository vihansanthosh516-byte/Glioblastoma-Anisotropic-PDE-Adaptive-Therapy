# Track A locked pre-registration: Greenwald GSE237183 enhancing vs infiltrating (2026-12-09)

Locked before any expression value was analysed. One run. Script refuses to overwrite.

**Data.** GEO GSE237183 Visium, IDH-wt GBM sections with surgeon/navigation region labels.
Core = "T1 contrast-enhancing": ZH881, ZH916, ZH1019 (3). Edge = "infiltrating": ZH881, ZH916, ZH1007, ZH1019 (4).
Excluded: bulk, necrotic, unannotated, IDH-mutant sections. Human tissue.

**Profile.** Pseudobulk per section = sum of counts over all spots; log2 CPM+1; genes kept if log2CPM>1 in >=3 of 7.
Z-score across the 7 sections.

**Score (frozen).** 50-gene hypoxia/MES program, `output/trackA_density_adjusted_edge/density_proxy_genes.json`.
**Purity.** Frozen RNA purity model `trackA_purity_model.predict()`, not refit.

**Primary.** AUROC (core=1) of hypoxia after linear residualisation on RNA purity, exact permutation p over all
C(7,3)=35 label assignments (one-sided). PASS = AUROC >= 0.70 and p < 0.05.
**Co-primary descriptive.** Within-patient direction (core > edge after purity) in the 3 paired patients.

**Secondary.** Raw hypoxia AUROC; purity AUROC; Bastola / Saadawy raw and adjusted.

**Power limit stated in advance.** Minimum attainable p = 1/35 = 0.029 (only a perfect split passes).
Three pairs cannot reach p<0.05 by sign test (min 0.125). Residualising on 7 points is fragile.
This cohort is supporting evidence only.
