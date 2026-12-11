# Result: fresh locked test on Patel/Tessema 2024 (Synapse syn51858131)

Prereg: `paper/trackA_position_fresh_patel2024_prereg_LOCKED_2026-12-11.md` (commit 81a3a81). One run. Output: `output/trackA_position/fresh_patel2024.json`.
Note: a first launch used a Python without sklearn and crashed at import, before any score. The single scored run used `.venv/Scripts/python.exe`, as in the GSE273274 test.

## Primary (IDH-wt GBM, recurrent; CE = core vs NE = surround)

| Patient | n CE | n NE | Model AUROC | Neftel MES-(NPC+OPC) AUROC |
|---|---|---|---|---|
| Gr4-GBM-1 | 1386 | 269 | 0.581 | 0.561 |
| Gr4-GBM-2 | 1985 | 289 | 0.488 | 0.525 |
| Gr4-GBM-3 | 2368 | 1301 | 0.841 | 0.829 |
| **Mean** | | | **0.636** | **0.638** |

- `verdict_replicates` = **false** (model > 0.5 in 2 of 3).
- `verdict_beats_neftel` = **false** (model > Neftel in 2 of 3; means tied).
- Final model C = 0.001 (inner LOCO AUROC 0.847).

## Exploratory (IDH-mutant; not in verdicts)
Gr4-AST model 0.497 vs Neftel 0.495. Gr3-ODG model 0.564 vs Neftel 0.614.

## Reading
- The model and the Neftel axis behave almost the same on this fresh data. The model adds nothing over Neftel here.
- Both carry some CE-vs-NE signal in 2 of 3 GBMs; signal is strong only in Gr4-GBM-3.
- Weak points: n = 3; recurrent treated tumors; nuclei (snRNA-seq) vs mostly whole-cell training data; NE is MRI-defined (5-20 mm beyond the edge).
- Together with GSE273274 (1 eligible patient) this is the second fresh test without a win. The uniqueness goal is NOT met.
