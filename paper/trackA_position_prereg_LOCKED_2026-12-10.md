# Track A locked pre-registration: tumor-cell position model, leave-one-cohort-out benchmark (2026-12-10)

Design: `docs/superpowers/specs/2026-12-10-trackA-tumorcell-position-design.md` (user-approved). Plan: `docs/superpowers/plans/2026-12-10-trackA-tumorcell-position.md`.
Code (pushed with this file, before the run): `src/trackA_position_data.py`, `src/trackA_position_sigs.py`, `src/trackA_position_loco.py`.
One run of `trackA_position_loco.py`; it refuses to overwrite `output/trackA_position/result.json`.

**Data.** Malignant cells; label 1 = inside enhancing tumor, 0 = outside. Cohorts: Darmanis, Pai, Sweden, GBmap (Wu2020 + Yu2020),
Wu2025. Patients with >= 20 cells per side; up to 1,000 cells per side cached (seed 20261210); within-patient z-scores.
Gene universe = genes in every cohort, detected in >= 1% of cached cells (label-free).
**Bias disclosure.** All cohorts were looked at in earlier hypoxia tests. No fresh cohort is held out. This is the main weakness.

**Model.** L1 logistic regression (liblinear), each patient equal weight with sides balanced; fitting uses up to 300 cells per side per patient
(seed 20261211). C grid [0.001, 0.003, 0.01, 0.03, 0.1], chosen by INNER leave-one-cohort-out on the training cohorts
(deviation from the design's inner leave-one-patient-out, made before the run for compute; disclosed). Genes per fold: detected in >= 5% of training cells.
**LOCO.** Each cohort held out once; its patients scored by the model trained on the other cohorts.

**Benchmarks (fixed directions).** hypoxia50, Bastola, Saadawy, Neftel MES1, MES2, AC (+), NPC1, NPC2, OPC (-), Neftel MES minus NPC/OPC,
Ivy GAP CT-vs-LE (derived from Ivy GAP bulk, independent of the single-cell data). Missing: Darmanis infiltration list (not sourceable).
Random 50-gene null, 1,000 draws.

**Primary.** Unit = patient. WIN = model mean per-patient AUROC > the best benchmark's mean (best chosen after the run, generous to benchmarks)
AND one-sided paired Wilcoxon (model > best) p < 0.05.
**Secondary.** Per-cohort means; top genes per fold and their stability.
