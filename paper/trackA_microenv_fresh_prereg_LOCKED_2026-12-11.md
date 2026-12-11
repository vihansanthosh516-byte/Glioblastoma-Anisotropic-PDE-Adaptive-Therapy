# LOCKED prereg: MERIT (microenvironment region inference from non-tumor cells), fresh test

Locked 2026-12-11 before any expression of the fresh data was read. Only fresh LABELS were read (Patel non-tumor metadata: patient, author cell type, region; written to the gitignored `data/external/patel2024_synapse/export/nontumor_labels.csv`). Patel non-tumor file syn51862316, 1,278,971,184 bytes, size checked.

## Question
Can the GBM biopsy region (contrast-enhancing core vs non-enhancing edge/surround) be inferred from NON-malignant cells alone, better than the Neftel MES-(NPC+OPC) axis on the same samples' tumor cells?

## Method (code: `src/trackA_microenv_model.py`, frozen)
- Typer: fixed marker panels (microglia, macrophage, T cell, oligodendrocyte, OPC, astrocyte, neuron, endothelial, mural); argmax of mean logCP10K over markers, min 0.5, else "other". Author labels are NOT used.
- comp: per-type log-odds core vs edge, equal weight per training cohort.
- state: L1 logistic on within-patient z-scored logCP10K of all non-malignant cells; C chosen by inner leave-one-cohort-out.
- MERIT score per cell = z(comp) + z(state) (z within patient). PRIMARY. Chosen a priori (written in code before LOCO ran).
- Final model trained on all 26 training patients (`output/trackA_microenv/cache.npz`, built by `src/trackA_microenv_data.py`).

## Unit and metric
Per cell score; per patient AUROC core (1) vs edge (0) over the patient's non-malignant cells; mean over primary patients. Patients need >= 20 cells per side.

## Fresh sets and primary patients
- Patel/Tessema 2024 non-tumor nuclei: primary Gr4-GBM-1, Gr4-GBM-2, Gr4-GBM-3 (CE vs NE). Exploratory Gr4-AST, Gr3-ODG. Gr4-GBM-4 and Gr2-ODG have one region only (not scorable).
- GSE273274 (GC=1 vs GS=0), non-malignant = complement of the fixed CNV rule. Primary only if the CNV rule called >= 20 malignant cells per side (expected: R2 only; R1/R3 had 0 malignant calls in the earlier test, so their "non-malignant" sets contain tumor cells -> exploratory).

## Comparators (same patients)
- Neftel MES-(NPC+OPC) on tumor cells: AUROCs read from earlier locked outputs `output/trackA_position/fresh_patel2024.json` and `fresh_gse273274.json`.
- Untrained baselines on non-malignant cells: neuron+oligodendrocyte indicator (edge-high), macrophage-minus-microglia markers on myeloid cells (and on all cells), Ivy GAP CT-vs-LE signature. Also comp_only and state_only ablations.

## Verdicts (fixed)
- `verdict_replicates`: MERIT AUROC > 0.5 in every primary patient (>= 2 primary).
- `verdict_beats_neftel`: MERIT > Neftel in every primary patient with a Neftel value (>= 2).
- `verdict_beats_best_baseline`: MERIT primary mean > the best untrained baseline's primary mean.
The uniqueness goal counts as met only if all three are true.

## Development (LOCO, training cohorts only; `output/trackA_microenv/loco.json`)
26 patients, 5 cohorts. Mean AUROC: MERIT 0.835; state_only 0.835; comp_only 0.728; mac-minus-mg (myeloid) 0.779; Ivy CT-vs-LE 0.775; mac-minus-mg (all) 0.682; neuron+oligo 0.651. Paired with Neftel tumor-cell AUROC (15 patients): MERIT 0.849 vs Neftel 0.797, MERIT higher in 12/15. MERIT > 0.5 in 25/26 (GBmap S2 0.369).
Weak points known before the test: Pai/Wu2025 non-malignant cells come from a CNV rule and may include missed tumor cells; dissociation/sorting differences between core and edge samples can drive composition; training is mostly whole-cell scRNA-seq, Patel is snRNA-seq from recurrent tumors; n fresh primary = 3-4.

## Run
`.venv/Scripts/python.exe -W ignore src/trackA_microenv_fresh.py` once. It exports Patel counts via `src/trackA_microenv_patel_export.R` (mode counts), refuses to overwrite `output/trackA_microenv/fresh.json`.
