# Track A position: ceiling analysis (EXPLORATORY, 2026-12-11)

Source: `output/trackA_ceiling/result.json` (code `src/trackA_ceiling.py`). Training cache only (16 patients, 5 cohorts); gse273274 and patel2024_synapse not touched. Exploratory, post hoc, no frozen rule.

## Mean per-patient AUROC (core/inside = positive), n = 16

| Method | Mean AUROC | vs Neftel (patients better / mean diff / Wilcoxon p, 2-sided) |
|---|---|---|
| Neftel MES-(NPC+OPC) axis (no fitting) | 0.798 | - |
| Neftel 4 state scores, logistic, LOCO | 0.790 | - |
| L1 logistic on genes, LOCO | 0.818 | 9/16, +0.020, p=0.56 |
| HistGB on 50 PCs, LOCO | 0.767 | 7/16, -0.031, p=0.63 |
| HistGB on 2000 variable genes, LOCO | 0.757 | 6/16, -0.040, p=0.21 |
| ORACLE within-patient 5-fold, HistGB 50 PCs | 0.962 | - |
| ORACLE within-patient 5-fold, logistic 20 PCs | 0.967 | - |
| Genes residualised on 4 Neftel scores, L1 logistic LOCO | 0.605 | 2/16, -0.192, p=0.0017 |
| Genes residualised on 4 Neftel scores, HistGB LOCO | 0.661 | 5/16, -0.136, p=0.013 |
| ORACLE on residualised genes, HistGB / logistic | 0.934 / 0.858 | - |
| Sanity: Neftel axis on residualised genes | 0.498 | (should be ~0.5: ok) |

## Reading
- Cross-cohort: no tested method significantly beats the unfitted Neftel axis. The best (L1 logistic, 0.818) is +0.02, p=0.56. Nonlinear models are worse than Neftel (less data per cohort, more variance).
- Residual: after removing the 4 Neftel state scores within patient, LOCO AUROC falls to 0.61-0.66 (still above 0.5; about 0.19 / 0.14 below Neftel). Remaining transferable region signal exists but is weak. Patients with larger residual: Darmanis BT_S2 (0.75-0.92), Wu 6514 (0.85-0.95), Sweden SL040/SL057 for HistGB (0.67-0.80).
- Oracle 0.96 shows region is separable within a patient, but see weakest point.

## Weakest point
The oracle is optimistic and probably inflated by non-biological structure: within patient, core and margin cells come from different samples/libraries/blocks (Pai, Wu, Sweden), so within-patient CV can learn batch and local-sample effects, and neighbouring cells of one sample are correlated across folds. Oracle residual remains 0.93, which supports this (patient-specific, non-Neftel signal that does not transfer). So 0.96 is an upper bound on separability, not a bound on what a transferable method can reach. The true transferable ceiling lies between 0.82 and 0.96 and is not identified by these data. Other limits: n=16 patients, wide per-patient spread, hyperparameters not tuned for HistGB, one seed, Neftel gene lists are a third-party copy (AC 37 genes in cache), malignant calls differ by cohort, region labels differ by cohort definition.

## Verdict
Region signal in tumor cells is largely Neftel state: ~0.80 of the ~0.82 best transferable score is recovered by a fixed 4-state axis, and removing Neftel scores drops transfer to ~0.6-0.66. A small non-Neftel transferable component exists, so a tumor-cell method beating Neftel is not impossible, but the evidence gives no sign of a large margin (+0.02 observed, not significant). Any new method must be tested on the residual signal and on untouched held-out data.
