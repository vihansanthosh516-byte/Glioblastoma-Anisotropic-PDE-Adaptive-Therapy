# Track A: TCGA purity check of the density proxy — RESULT (2026-12-06)

One locked run (commit 7dd2c28; code SHA-256 4dbf40bf...1545). Output `output/trackA_tcga_purity/result.json`. 144 TCGA-GBM primary tumours; ABSOLUTE purity median 0.80 (IQR 0.65-0.88).

## Verdict: NOT SUPPORTED — the "density proxy" is not a purity measure

| Score | Spearman rho with DNA purity | 95% CI |
|---|---:|---|
| 50-gene GBM-Space "density proxy" | **-0.17** | -0.34 to -0.01 |
| Saadawy core score | +0.61 | 0.50 to 0.70 |
| Bastola core score | -0.23 | -0.38 to -0.06 |

## What this changes (important)

- The 50-gene proxy was chosen on GBM-Space to follow the cell2location malignant fraction. Against an independent DNA measure in bulk tumours it does **not** track purity; it is weakly opposite. Its top genes (MT2A, MT1X, PDPN, CA12, HILPDA, IGFBP5) look like a hypoxia / mesenchymal-reactive program, not tumor-cell content.
- So the earlier statement "tumor-cell density explains core vs edge" is **not established**. What is established: this hypoxia/MES-like program separates core from edge in GBM-Space (0.93) and Gill (0.89). Content B in Gill (tumor-vs-normal genes, 0.89) is a separate measure and was not checked against DNA purity.
- Saadawy's core score tracks purity strongly in bulk tumours (0.61). That fits the earlier spot-level reversal: the signature behaves like a tumor-content readout.

## Weakest points

- Bulk whole-tumour resections with a narrow, high purity range; ABSOLUTE has its own error.
- TCGA RNA was used before (integration MRI link), not for purity.

## Next

Check Gill content B and cell2location malignant fraction against DNA purity in TCGA before using either as "density"; re-label the 50-gene proxy as a hypoxia/MES-like program in all reports.
