# Track A result: tumor-cell position model, locked LOCO benchmark (2026-12-10)

Prereg: `paper/trackA_position_prereg_LOCKED_2026-12-10.md` (commit 804585c, pushed before the run). Output: `output/trackA_position/result.json`. One run.

**Verdict: NO WIN.** Model mean per-patient AUROC 0.818 vs best benchmark (Neftel MES minus NPC/OPC) 0.798. Model higher in 9/16 patients; one-sided paired Wilcoxon p = 0.28.

| Signature | Mean AUROC (16 patients, 5 cohorts) |
|---|---:|
| **Learned model (LOCO)** | **0.818** |
| Neftel MES - (NPC+OPC) | 0.798 |
| Neftel MES1 | 0.763 |
| Neftel NPC1 (reversed) | 0.748 |
| Neftel OPC (reversed) | 0.741 |
| Neftel MES2 | 0.706 |
| hypoxia50 (ours) | 0.699 |
| Ivy GAP CT vs LE (bulk-derived) | 0.683 |
| Bastola | 0.677 |
| Neftel NPC2 (reversed) | 0.571 |
| Saadawy | 0.471 |
| Neftel AC | 0.431 |
| Random 50 genes (null mean / p95) | 0.487 / 0.528 |

Missing benchmark: Darmanis infiltration list (not sourceable).

**Findings.**
1. Inside vs outside the enhancing tumor is encoded in malignant cells across 5 cohorts and 4 platforms; every MES/OPC-NPC axis signature beats the random null.
2. The published Neftel state axis (MES up, NPC/OPC down) already captures almost all of it. A learned model adds +0.02 AUROC, not significant.
3. Our hypoxia50 is not the best marker (0.70); the MES-vs-lineage contrast is better.
4. Stable learned genes (5/5 folds): PIK3R1, PEG10, SPP1, ERBB4, PLP1, CALD1, LMO3, PTPRD.

**Weakest points.** All cohorts were looked at before (no fresh hold-out). 16 patients only. Best benchmark chosen after the run (generous to benchmarks). Third-party copy of the Neftel lists.
**Uniqueness rule: NOT MET.** The method does not beat the existing Neftel axis.
