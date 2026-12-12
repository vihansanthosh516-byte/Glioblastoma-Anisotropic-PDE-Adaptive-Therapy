# LOCKED prereg: MERIT fresh test #2 on Petti GSE318564

Locked 2026-12-11 before any Petti expression value was read. Only GEO sample titles were read. Files were downloaded and unpacked (filenames only).

## Data
GSE318564 filtered Cell Ranger matrices, 3 IDH-wildtype pairs: WU-1225 (GSM9497642 core / GSM9497643 edge), WU-1226 (GSM9497644/5, both CD45-negative sorted), GBM034 (GSM9497646/7). Never used or scored in this project before (metadata screen only, `paper/trackA_alternate_dataset_plan_20261101.md`).

## Method (frozen, unchanged)
MERIT exactly as `paper/trackA_microenv_fresh_prereg_LOCKED_2026-12-11.md`: model trained on all 26 training patients, cells >= 500 counts, fixed CNV rule splits malignant / non-malignant. MERIT and untrained baselines scored on non-malignant cells. Neftel MES-(NPC+OPC) scored on the same pair's malignant cells (position-test code path), needs >= 20 malignant cells per side.

## Primary patients
All 3 pairs if >= 20 non-malignant cells per side. WU-1226 has no immune cells on either side (CD45-neg sort); kept primary, flagged.

## Verdicts (same as test #1)
- `verdict_replicates`: MERIT > 0.5 in every primary patient (>= 2).
- `verdict_beats_neftel`: MERIT > Neftel in every primary patient with a Neftel value (>= 2).
- `verdict_beats_best_baseline`: MERIT primary mean > best untrained baseline mean.

## Known weak points
n = 3. Core and edge were dissected and processed separately, so dissociation can change composition. The CNV rule may miss tumor cells. Test #1 (Patel) already gave mixed results: MERIT 0.632 vs Neftel 0.538, better in 2 of 4.

## Run
`.venv/Scripts/python.exe -W ignore src/trackA_microenv_fresh_petti.py` once. Output `output/trackA_microenv/fresh_petti.json`, no overwrite.
