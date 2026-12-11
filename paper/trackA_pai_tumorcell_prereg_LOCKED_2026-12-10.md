# Track A locked pre-registration: tumor-cell-only test in Pai GSE286419 snRNA (2026-12-10)

**Why.** Darmanis (2026-12-10) passed the purity-free tumor-cell test, but with only 2 eligible patients.
Pai has 3 IDH-wt patients with core + margin. Its pseudobulk test (2026-12-09) FAILED after purity adjustment.
This asks a different question on the same samples: inside malignant nuclei only, is hypoxia higher in core?
Status: same samples as a spent test, new question; counts as a second-tier replication, not fresh data.

Locked before any cell-level expression was examined. One run.

**Samples.** GBM1C/M, GBM4C/M, GBM6C/M (patients P1, P4, P6).
**Malignant call (fixed rule).** Per patient, pool both samples; keep nuclei with >= 500 counts; log2(CP10k+1);
genes detected in >= 10% of the patient's nuclei; z-score each gene across nuclei. Chromosome from
GPL10558.annot "Chromosome annotation". CNV score = mean z(chr7 genes) - mean z(chr10 genes).
Fit a 2-component Gaussian mixture (sklearn, seed 0) to CNV score; malignant = posterior of the high component >= 0.95.
Patient excluded if component means differ by < 0.1 (no detectable 7+/10-).

**Score.** Frozen 50-gene hypoxia/MES program, z-scored within patient across malignant nuclei, mean.
**Primary.** Stratified AUROC (core = 1) across eligible patients (weights n_core*n_margin), permutation within
patient (10,000, seed 20261210b -> 202612102). PASS = AUROC >= 0.60, p < 0.05, core > margin in all eligible patients
with >= 20 malignant nuclei per region.
**Secondary.** Malignant fraction core vs margin (sanity check: should be lower at margin); Bastola; cell-cycle control.

**Weak points stated in advance.** 3 patients; CNV call is simple (no reference set, no inferCNV);
any normal nuclei left in the malignant set could bias toward lower margin hypoxia;
cell-level p overstates n (effective n = patients).
