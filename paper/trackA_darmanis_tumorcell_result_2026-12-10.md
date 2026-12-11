# Track A result: purity-free tumor-cell-only test, Darmanis GSE84465 (2026-12-10)

Protocol: `paper/trackA_darmanis_tumorcell_prereg_LOCKED_2026-12-10.md`; prereg and code pushed before run. One run, no deviations.
Output: `output/trackA_darmanis_tumorcell/result.json`.

| Metric | Value |
|---|---|
| Neoplastic cells | 1,091 (4 patients) |
| **Primary: stratified AUROC, core vs periphery tumor cells (S2, S4)** | **0.767, perm p 0.0001 -> PASS** |
| Per patient AUROC | S2 0.82 (502/29), S4 0.58 (135/28); descriptive S1 0.57 (265/3), S6 0.55 (127/2) |
| Core > periphery | 4/4 patients (2/2 eligible) |
| Bastola stratified | 0.73 |
| Saadawy stratified | 0.37 |
| Cell-cycle control (MKI67, TOP2A) | 0.53 (so not a proliferation effect) |

## Why it matters
Only tumor cells are compared, so tumor purity / normal-cell mixing cannot explain the result.
It answers the confound worry raised by Pai: inside tumor cells, the hypoxia/MES program is higher in the core.

## Weakest points
1. Only 2 eligible patients; S2 carries most of the weight (0.82). S4 is weak (0.58).
2. Cell-level permutation p treats cells as independent within patient; the effective n is 2 patients.
3. "Periphery" = resected infiltrated brain, not MRI-defined. Neoplastic calls are the authors' CNV calls.
4. Hypoxia in the core is known biology; the new part is showing it is a tumor-cell state, not composition, under a locked test.
