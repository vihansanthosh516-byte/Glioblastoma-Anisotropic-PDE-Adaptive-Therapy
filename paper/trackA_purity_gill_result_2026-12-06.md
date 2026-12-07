# Track A: DNA-anchored purity model on Gill — RESULT (2026-12-06)

One locked run (code SHA-256 a7b97ed0...8946; model SHA-256 d1fd02a2...944b). Output `output/trackA_purity_model/gill_result.json`. 39 enhancing core vs 36 non-enhancing edge samples.

| Quantity | Value |
|---|---|
| Predicted purity, core vs edge median | 0.77 vs 0.55 |
| Purity AUROC (core vs edge) | 0.741 (95% CI 0.625-0.847) — H1 missed the 0.75 bar |
| Hypoxia/MES program AUROC, raw | 0.890 |
| **Hypoxia/MES program AUROC after purity adjustment** | **0.828** — H2 passed |
| Hypoxia program vs predicted purity, Spearman | 0.65 |
| Bastola raw / purity-adjusted | 0.928 / 0.868 (CI 0.78-0.94) |
| Saadawy raw / purity-adjusted | 0.491 / 0.260 (CI 0.15-0.38) |

## Meaning

- Tumor purity (from a DNA-anchored model) differs between MRI core and edge but explains only part of the core/edge signal.
- The hypoxia/MES program and the Bastola signature keep most of their core/edge separation after removing purity (0.83, 0.87). So the core/edge expression difference is **not just tumor content**: a hypoxia/mesenchymal program marks the enhancing core beyond purity.
- Saadawy behaves as a purity readout; after removing purity it ranks backwards (0.26), i.e. its edge genes mark edge only once content is held fixed.

## Weakest points

- Purity model trained on TCGA resections (purity driven by myeloid content) and applied to biopsies with normal brain; cross-platform via ranks.
- Gill exposure: second analysis of this cohort today, new hypotheses.
- Samples, not patients.
