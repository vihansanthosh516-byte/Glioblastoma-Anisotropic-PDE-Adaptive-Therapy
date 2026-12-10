# Track A locked pre-registration: Pai GSE286419 core vs margin snRNA-seq (2026-12-09)

Locked before any expression value was analysed. One run. Script refuses to overwrite.

**Data.** GEO GSE286419 snRNA-seq. Region labels "Core"/"Margin" from GEO characteristics.
Eligible = IDH-wildtype GBM with both labels: patients 1, 4, 6 (3 pairs, 6 samples).
Excluded: patient 2 (IDH-mutant), patients 3 and 5 (samples "A/B", no core/margin label). Human tissue.

**Profile.** Pseudobulk per sample = sum of counts over all nuclei; log2 CPM+1; genes with log2CPM>1 in >=3 of 6.
Z-score across 6 samples.
**Score (frozen).** 50-gene hypoxia/MES program (`output/trackA_density_adjusted_edge/density_proxy_genes.json`).
**Purity.** Frozen RNA purity model `trackA_purity_model.predict()`, not refit.

**Primary.** Within-patient direction of hypoxia after linear residualisation on RNA purity (core minus margin).
PASS = core > margin in 3/3 patients AND unpaired AUROC >= 0.70.
Exact unpaired permutation p over C(6,3)=20 assignments is reported.

**Power limit stated in advance.** p floor = 0.05 (unpaired) and 0.125 (3-pair sign test): this cohort cannot reach
p < 0.05. It is directional/supporting evidence only and never counted as a significant replication.
Nuclear RNA differs from bulk RNA, so the purity model may be off-scale.
