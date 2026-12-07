# Track A: frozen core/edge scores on Petti/Khan GSE318562 Visium (LOCKED, 2026-12-06)

Locked before any expression value was scored (only file names and the author label table were read). Code `src/trackA_petti_core_edge_test.py`; one run; refuses to overwrite `output/trackA_petti_core_edge/result.json`.

## Data

GSE318562 Visium (IDH-wildtype GBM; Khan et al. 2025, Petti lab). Labels from the authors' table `spatial_data_metadata.txt` (Petti GitHub, Figure 2): core / intermediate core / intermediate edge / edge. Sections labelled only "margin" (B172, B176, B178) are excluded. Eligible: 6 patients, 16 sections (B185: core, int core, int edge; B186: all four levels; ST073021, WU1220, WU1221, WU1227: core + edge). Never scored before. Labels are whole-specimen (surgical sampling site), not per spot; Petti lab confirmed no pathologist Xenium annotations.

## Scores (all frozen, none trained here)

1. Hypoxia/MES-like 50-gene program (formerly "density proxy"; GBM-Space; does not track DNA purity in TCGA).
2. Saadawy core score (core genes up, leading-edge genes down).
3. Bastola core score.

## Tests

Per patient: section pseudo-bulk score, mean over core-side sections (core, int core) minus mean over edge-side sections; direction correct if > 0. Spot-level AUROC core-side vs edge-side, pooled within patient.

Primary: REPLICATED iff the hypoxia/MES program has the correct direction in all eligible patients AND mean spot AUROC >= 0.70. Sign test reported (6/6 gives one-sided p = 0.016).

Prediction from GBM-Space (0.93) and Gill (0.89): REPLICATED.

## Weak points

- Six patients; specimen-level labels from surgical site; "intermediate" levels merged into core/edge sides.
- Section-level labels confound region with section batch.
- OCT vs FFPE platforms differ by patient.
