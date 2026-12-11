# Track A result: tumor-cell-only TC vs PT, Wu et al. Dev Cell 2025 multiome GSE274986 (2026-12-10)

Protocol: `paper/trackA_wu2025_tumorcell_prereg_LOCKED_2026-12-10.md`; prereg pushed before download, code pushed before run. One run, no deviations.
Output: `output/trackA_wu2025_tumorcell/result.json`. Fresh data. Region labels: paper Table S1 (MRI-guided: PT outside enhancement, TE at border, TC core).

| Patient | Malignant fraction TC / TE / PT | Hypoxia AUROC TC vs PT | TC vs TE | TE vs PT |
|---|---|---|---|---|
| 6419 | 0.48 / - / 0.08 | 0.79 | - | - |
| 6425 | 0.86 / 0.52 / 0.18 | 0.90 | 0.53 | 0.85 |
| 6467 | 0.46 / - / 0.04 | **0.43 (reversed)** | - | - |
| 6509 | 0.64 / 0.84 / 0.0004 (4 cells) | not eligible | 0.65 | - |
| 6514 | 0.72 / 0.59 / 0.01 (71 cells) | 0.84 | 0.58 | 0.80 |

**Primary: 4 eligible patients (fewer than the 5 required), 3/4 positive, sign test p 0.31; stratified AUROC 0.82 -> FAIL.**
Bastola 0.62; Saadawy 0.62; cell-cycle 0.50 (MKI67/TOP2A likely below the detection filter).

## Read
- Malignant-call sanity check passes: malignant fraction falls from TC to PT in every patient.
- The large step is enhancing tumor (TC or TE) vs peritumoral (PT): 0.80-0.90 in 3 patients. Core vs edge inside the enhancing
  tumor is small (0.53-0.65). So the hypoxia program marks "inside vs outside the enhancing tumor", not "deep core vs rim".
- One patient (6467) is reversed.

## Weakest points
1. Only 4 eligible patients (PT has very few malignant nuclei in 6509 and 6514). The pre-set rule needed 5.
2. Simple CNV call; nuclear RNA.
3. This cohort's own paper already describes PT tumor cells as OPC/NPC-like (prior art).

## Updated post hoc tally of tumor-cell-only analyses (not pre-registered)
Eligible patients with core > edge/PT inside tumor cells: Darmanis 2/2, Pai 3/3, Greenwald 1/1, Sweden 2/2, GBmap 4/5, Wu2025 3/4 -> 15/17.
One-sided sign test p = 154/131072 = 0.0012.
