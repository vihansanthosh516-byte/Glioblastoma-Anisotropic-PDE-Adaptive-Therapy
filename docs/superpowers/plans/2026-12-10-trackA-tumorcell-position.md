# Tumor-cell position model Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build and benchmark an L1-logistic "inside vs outside enhancing tumor" model on malignant cells with leave-one-cohort-out (LOCO) testing against all sourceable signatures.

**Architecture:** One data module builds a per-patient cache (within-patient z-scored malignant cells, shared gene universe). One signature module loads benchmark gene sets. One LOCO script trains, scores, benchmarks and writes one result JSON.

**Tech Stack:** Python 3 (.venv), numpy, scipy, scikit-learn, h5py.

**Spec:** `docs/superpowers/specs/2026-12-10-trackA-tumorcell-position-design.md`

## Global Constraints
- Malignant cells only; patient eligible only with >= 20 malignant cells on each side.
- Within-patient z-scoring; no test-patient data in training or scaling.
- Unit of inference = patient. WIN = model mean per-patient AUROC > best benchmark AND one-sided paired Wilcoxon p < 0.05.
- Paths derived from `__file__`. The result script refuses to overwrite its output.

## Review Focus
- A patient with all cells on one side -> skipped from AUROC, not crash (covered by the eligibility filter).
- A benchmark gene list with < 5 genes in the universe -> reported as "insufficient genes", not scored.
- A gene missing in one cohort -> excluded from the universe (intersection).
- Very large cohorts (Sweden ~43k cells) -> capped at 2,000 cells per side per patient, fixed seed (builder call, disclosed).
- Regularisation grid exhausted with all-zero coefficients -> fall back to the next weaker C value; logged.

---

### Task 1: Per-patient cache (`src/trackA_position_data.py`)
**Produces:** `build_cache() -> Path` writing `output/trackA_position/cache.npz` with arrays `genes`, and per patient `Z_<cohort>_<pid>` (cells x genes, float32), `y_<cohort>_<pid>` (int8). Reuses loaders/rules from existing test scripts (Darmanis, Pai CNV rule, Sweden, GBmap, Wu2025).
- [ ] Implement; run; check every cohort appears and counts match the earlier result files.
- [ ] Commit.

### Task 2: Benchmark signatures (`src/trackA_position_sigs.py`)
**Produces:** `load_benchmarks() -> dict[str, list[tuple[str, int]]]` (gene, sign). Sources: hypoxia-50 file; Bastola/Saadawy via `trackA_region_transfer.load_sigs()`; Neftel 2019 modules, Ivy GAP LE/CT, Darmanis infiltration list from downloadable public files. Unsourceable lists are recorded as missing.
- [ ] Source, save the raw files under `data/external/position_sigs/`, implement, commit.

### Task 3: Lock and run LOCO (`src/trackA_position_loco.py`)
**Consumes:** Tasks 1-2. Fixed C grid [0.001, 0.003, 0.01, 0.03, 0.1]; inner leave-one-patient-out by mean AUROC; class/patient balancing by sample weights.
- [ ] Write the locked prereg `paper/trackA_position_prereg_LOCKED_2026-12-10.md`, commit + push with the code BEFORE the run.
- [ ] Run once; write `output/trackA_position/result.json`; write `paper/trackA_position_result_2026-12-10.md`; commit + push.
