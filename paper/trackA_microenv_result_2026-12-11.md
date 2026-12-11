# Result: MERIT fresh locked test (region from non-tumor cells)

Prereg: `paper/trackA_microenv_fresh_prereg_LOCKED_2026-12-11.md` (commit 9d0568f). One run. Output: `output/trackA_microenv/fresh.json`.

## Primary (per-patient AUROC, core vs edge, non-malignant cells)

| Patient | n core | n edge | MERIT | Neftel (tumor cells) | Mac-minus-MG (myeloid) | Ivy CT-vs-LE |
|---|---|---|---|---|---|---|
| Patel Gr4-GBM-1 | 1696 | 333 | 0.553 | 0.561 | 0.520 | 0.393 |
| Patel Gr4-GBM-2 | 1706 | 188 | 0.534 | 0.525 | 0.765 | 0.579 |
| Patel Gr4-GBM-3 | 2269 | 1249 | 0.788 | 0.829 | 0.581 | 0.792 |
| GSE273274 R2 | 3039 | 7884 | 0.655 | 0.236 | 0.655 | 0.732 |
| **Mean** | | | **0.632** | **0.538** | **0.630** | **0.624** |

Other primary means: state_only 0.667, mac-minus-MG (all cells) 0.574, neuron+oligo 0.507, comp_only 0.492.

- `verdict_replicates` = **true** (MERIT > 0.5 in 4/4).
- `verdict_beats_neftel` = **false** (MERIT > Neftel in 2/4; the mean is higher only because Neftel is 0.236 on R2).
- `verdict_beats_best_baseline` = **true, but trivially**: 0.632 vs 0.630 (macrophage-minus-microglia). That is no real gain.
- The uniqueness goal is **NOT met**.

## Exploratory (not in verdicts)
Patel Gr4-AST 0.481 (Neftel 0.495); Gr3-ODG 0.742 (0.614). GSE273274 R1 0.475 and R3 0.867: the CNV rule called no malignant cells there, so these sets include tumor cells.

## Development (LOCO, `output/trackA_microenv/loco.json`, 26 patients)
MERIT 0.835; Mac-minus-MG (myeloid) 0.779; Ivy 0.775; Neftel tumor 0.797 on 15 paired patients (MERIT 0.849 there, higher in 12/15). The dev gain mostly did not transfer.

## Reading and weakest points
- The composition term failed on fresh data (0.492). The learned type log-odds (macrophage up in the core, oligodendrocyte and neuron down) did not hold in the snRNA-seq data. In Gr4-GBM-1, for example, neurons were enriched in CE. Composition depends on dissociation/nuclei protocol and sampling.
- The state term (0.667) carried what signal there was. It would have been the better primary (post hoc; not claimed).
- n = 4 primary patients. Patel tumors are recurrent and profiled as nuclei. Training is mostly whole-cell. The NE region is MRI-defined.
- Dev non-malignant sets for Pai/Wu2025 come from the CNV rule and may contain missed tumor cells. That could have inflated the dev numbers.
- Marker typer is ours and was not checked against author labels (we read Patel author labels but did not use them).

## Prior art (searched 2026-12-11 via web and paper-search; abstracts/snippets, not full texts)
Darmanis 2017 (core vs periphery scRNA, myeloid differences); Müller 2017 (regional TAM ontogeny: macrophages core, microglia periphery); Gill 2014 (MRI-localized biopsies, margin composition); Ivy GAP / Puchalski 2018 (anatomic-region transcriptomes); Patel/Tessema 2024 bioRxiv (snRNA CE vs NE, non-tumor landscapes); eLife RP 92678 (regional MG vs monocyte-derived TAM profiles); "Spatial multi-omics shared infiltrative signature at the resection margin"; PMC12511171 (immune distribution, core vs outer part); bioRxiv 2025.04.04.647096 (core-to-edge spatial map). These describe regional differences. We found no cross-cohort-validated classifier of region built from non-malignant cells alone. That is **unverified**: we did not read the full texts or search exhaustively. Since the method does not beat Neftel or the macrophage-vs-microglia baseline, novelty does not matter for the verdict.

## Next
A state-only model with nuclei-aware training (e.g., include snRNA-seq dev cohorts) is the only lead. It would need a new fresh cohort, because Patel and GSE273274 are now spent for this question.
