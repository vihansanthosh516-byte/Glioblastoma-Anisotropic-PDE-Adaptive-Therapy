# Track A locked pre-registration: GSE116520 core vs peritumoral (2026-12-09)

Locked before any expression value of this cohort was analysed. One run. Script refuses to overwrite.

**Data.** GEO GSE116520 (Illumina HumanHT-12 v4, GPL10558, quantile-normalised log2 series matrix).
17 "Tumour Core" vs 17 "PT" (peritumoral brain zone) GBM tissue samples. 8 "Control" samples excluded.
Human tissue. Pairing of core/PT is not stated by GEO, so the primary test treats samples as unpaired.
Not used in any earlier Track A test (checked by repo grep).

**Score (frozen, unchanged).** Mean z-score of the 50-gene hypoxia/MES program in
`output/trackA_density_adjusted_edge/density_proxy_genes.json`. Probes mapped to symbols with GPL10558.annot;
multiple probes per gene averaged. Z-score across the 34 samples.

**Purity.** No DNA purity exists. Purity = frozen RNA purity model `src/trackA_purity_model.py predict()`
(trained on TCGA ABSOLUTE; validated rho 0.68 vs WES purity in Hu 2023). Not refit.

**Primary endpoint.** AUROC (core = 1) of hypoxia score after linear residualisation on RNA purity.
One-sided label-permutation p (10,000 perms, seed 20261209).
PASS = AUROC >= 0.70 and p < 0.05 (same bar as Gill / Ivy / Hu).

**Secondary (reported, not used for verdict).** Raw hypoxia AUROC; purity AUROC; rho(hypoxia, purity);
paired-by-index sign test (only if index pairing is assumed; flagged as an assumption);
Saadawy / Bastola signatures raw and purity-adjusted.

**Known weakness stated in advance.** PT is mostly brain, so purity will differ hugely between groups.
Residualising on a large-group-difference covariate can over- or under-correct. Result is interpreted with that caveat.
