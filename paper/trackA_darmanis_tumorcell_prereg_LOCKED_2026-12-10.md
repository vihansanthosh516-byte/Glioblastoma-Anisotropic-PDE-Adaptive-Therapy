# Track A locked pre-registration: purity-free test in tumor cells only, Darmanis GSE84465 (2026-12-10)

**Why.** Pai (2026-12-09) suggested the "hypoxia beyond purity" signal may be leftover purity confounding.
This test removes purity by design: it compares the hypoxia program INSIDE tumor cells only (no normal cells),
core vs periphery. If the signal is real tumor-cell biology, it should survive. If it was composition, it should vanish.

Locked before any expression value was read. One run. Refuses to overwrite.

**Data.** GEO GSE84465 (Darmanis 2017, Smart-seq2 single cells, 4 IDH-wt GBM patients). Human tissue.
Cells: "cell type: Neoplastic" (authors' CNV-based call). Label: "tissue: Tumor" (core, 1) vs "Periphery" (0).
Neoplastic cell counts from GEO metadata (read before lock, no expression): S1 265/3, S2 502/29, S4 135/28, S6 127/2.
Eligible patients = >= 10 neoplastic cells in each region: BT_S2, BT_S4. Others reported only as descriptive.

**Score (frozen).** 50-gene hypoxia/MES program `output/trackA_density_adjusted_edge/density_proxy_genes.json`.
Per cell log2(CPM/10 + 1). Each gene z-scored within patient across that patient's neoplastic cells. Score = mean z.

**Primary.** Within-patient-stratified AUROC (core=1): AUROC computed per eligible patient, averaged weighted by
n_core*n_periph. One-sided p by permuting region labels within patient (10,000 perms, seed 20261210).
PASS = stratified AUROC >= 0.60 and p < 0.05 and core > periphery in both eligible patients.

**Secondary.** Per-patient AUROC; same for Bastola / Saadawy signatures; cell-cycle score (MKI67, TOP2A) as a
control for proliferation.

**Weak points stated in advance.** Only 2 eligible patients; 57 periphery tumor cells total;
"periphery" in this study is resected infiltrated brain, not MRI-defined; cell-level p-values pool cells within patient,
so the effective n is the patient count.
