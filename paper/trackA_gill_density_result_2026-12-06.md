# Track A: Gill GSE59612 density test — RESULT (2026-12-06)

One locked run (after Deviation 1, a loader-only fix). Plan `trackA_gill_density_prereg_LOCKED_2026-12-06.md`; code SHA-256 f0dc2765...edd9 (commit 7acb03a). Output `output/trackA_gill_density/result.json`. 39 MRI-enhancing (core) vs 36 non-enhancing (edge) human glioma samples.

## Frozen verdict: NOT SUPPORTED (H1 yes, H2 no)

| Score | AUROC core vs edge | 95% bootstrap CI |
|---|---:|---|
| Tumor content A (GBM-Space 50-gene proxy, frozen elsewhere) | 0.890 | 0.803-0.959 |
| Tumor content B (100 tumor-vs-normal genes) | 0.888 | 0.803-0.954 |
| Bastola, raw | 0.928 | 0.860-0.979 |
| Bastola, adjusted for content B / A | 0.647 / 0.651 | 0.521-0.771 (B) |
| Saadawy, raw | 0.484 | 0.348-0.625 |
| Saadawy, adjusted for content B / A | 0.528 / 0.411 | 0.395-0.662 (B) |

- H1 passed: tumor content alone separates MRI core from edge (AUROC about 0.89). This replicates the GBM-Space finding (0.91-0.93) on a second, independent, larger human cohort with a different label source (MRI instead of pathologist) and platform (bulk RNA-seq instead of Visium).
- H2 failed on a technicality-sized margin: Bastola moved strongly toward chance (0.928 to 0.647), but Saadawy started at chance (0.484) and adjustment moved it to 0.528, slightly further from 0.5. The rule required both to move toward 0.5.
- H3 failed: Bastola keeps a small edge signal after adjustment (CI 0.52-0.77, above 0.5).

## What this means

- Robust across two cohorts: tumor-cell content explains most of the core/edge expression difference.
- Bastola's signature is mostly content (0.93 raw), but a small residual edge signal remains (about 0.65).
- Saadawy's signature carries no core/edge signal here either way. On GBM-Space it ranked backwards (0.39); on bulk MRI-defined samples it is at chance.

## Weakest points

- Samples, not patients (27 patients; no crosswalk in GEO), so CIs are too narrow.
- Content B uses normal brain, which partly defines "tumor"; content A was frozen on GBM-Space and gives the same answer (0.890).
- MRI enhancement is a proxy for core.
