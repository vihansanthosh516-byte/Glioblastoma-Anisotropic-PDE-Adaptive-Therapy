# LOCKED prereg: fresh test of the Track A position model on Patel/Tessema 2024 (Synapse syn51858131)

Locked 2026-12-11, before any expression score was computed on this data. One run. Code: `src/trackA_position_fresh_patel2024.py` (refuses to overwrite its output).

## Data
- Synapse `syn51863514` `tumorcells.integrated.rds` (2,647,079,860 bytes), author-labeled tumor cells, snRNA-seq, **recurrent** gliomas, UCLA.
- Exported raw RNA counts + `patient`, `region` (CE/NE) by `src/trackA_patel_export.R`.
- Looked at before lock: labels only (patient x region counts). No expression, no scores.
- Never used in training. GSE84465 (Darmanis), which the paper also uses, is in training and is NOT part of this test.

## Mapping
- CE (contrast-enhancing) = core = 1. NE (non-enhancing, 5-20 mm beyond the edge) = surround = 0. Same direction as training.
- Malignant cells: author tumor-cell labels (no CNV step).
- Cell filter: total UMI >= 500 (same as training recipe). MIN_SIDE = 20 cells per region after filtering.

## Patients
- **Primary (IDH-wt GBM):** Gr4-GBM-1, Gr4-GBM-2, Gr4-GBM-3. Gr4-GBM-4 has no NE cells, so it is excluded.
- **Exploratory only (IDH-mutant, not GBM):** Gr4-AST, Gr3-ODG. Not used in the verdicts.

## Model
Frozen recipe of `src/trackA_position_loco.py`, trained on all 16 cached training patients, C chosen by inner leave-one-cohort-out (same code path as the GSE273274 test). Within-patient z-scores on log2(CP10k+1).

## Scores and verdicts (primary patients only)
- Per-patient AUROC for model and for Neftel MES-(NPC+OPC).
- `verdict_replicates` = all eligible primary patients have model AUROC > 0.5, and >= 2 eligible.
- `verdict_beats_neftel` = model AUROC > Neftel AUROC in all eligible primary patients, and >= 2 eligible.
- Also reported: mean AUROCs. No p-value is claimed with n = 3.

## Known weak points (stated before the run)
- n = 3 patients. Recurrent tumors (treated), unlike the newly diagnosed training tumors.
- snRNA-seq (nuclei), unlike most training data (whole cells).
- NE biopsies were 5-20 mm from the CE edge; region is defined by MRI, not by histology.
