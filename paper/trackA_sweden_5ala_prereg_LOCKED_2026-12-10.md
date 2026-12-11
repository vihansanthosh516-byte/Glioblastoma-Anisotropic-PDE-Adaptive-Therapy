# Track A locked pre-registration: tumor-cell-only test along a 5-ALA / distance gradient (CELLxGENE SL040, SL057) (2026-12-10)

**Why.** Tumor-cell-only tests remove the purity confound. Darmanis passed (2 eligible patients); Pai missed the bar.
This is FRESH data (never used in this project): 2 IDH-wt GBM patients, Swedish cohort, systematic multi-direction
sampling guided by 5-ALA fluorescence, 10x 3' v3 scRNA-seq, authors' cell-type labels.
Source: CELLxGENE collection 113a558a-e96e-4643-81db-140e95c58578 (SL040.h5ad, SL057.h5ad).

Locked after reading obs metadata only (cell counts per location), before any expression value was read. One run.

**Cells.** obs CellType == "Tumor" (authors' call).
**Groups.**
- SL040: core = Zone "High" (high 5-ALA fluorescence; 4 locations). Edge = Zone "Periphery" locations except "Cortex"
  (Anterior, Inferior, Posterior, Superior periphery). Low-fluorescence and necrotic core are used only in the gradient secondary.
- SL057: core = Zone "Bulk" (locations A, B); edge = Zone "Periphery" (locations C, D).
- A location enters only with >= 20 tumor cells (so SL040 Posterior periphery, 19 cells, is excluded; SL057 C has 20, included).

**Expression.** If X holds integers: log2(count / total_UMIs * 1e4 + 1); otherwise X used as given. Genes matched on var feature_name.
**Score (frozen).** 50-gene hypoxia/MES program `output/trackA_density_adjusted_edge/density_proxy_genes.json`,
each gene z-scored within patient across that patient's tumor cells (core + edge groups), mean.

**Primary.** Stratified cell-level AUROC (core = 1), strata = patients, weights n_core*n_edge.
p-value: exact permutation of WHOLE LOCATION labels within patient (all ways to choose which locations are "core",
group sizes fixed; SL040 C(6,4)=15 x SL057 C(4,2)=6 = 90 assignments; one-sided). Unit of inference = location, not cell.
PASS = AUROC >= 0.60 and location-level p < 0.05.
(p floor = 1/90 = 0.011.)

**Secondary (not for verdict).** SL040 gradient: Spearman rho between location mean score and zone rank
(Necrotic core 3, High 2, Low 1, Periphery 0), tumor cells, locations with >= 20 tumor cells. Per-patient AUROC.
Bastola and Saadawy signatures. Cell-cycle (MKI67, TOP2A) control.

**Weak points stated in advance.** 2 patients. Fluorescence zones are a surgical proxy, not MRI enhancement.
Peripheral tumor cells are few (SL040 ~400, SL057 540). Authors' "Tumor" label method not re-checked here.
