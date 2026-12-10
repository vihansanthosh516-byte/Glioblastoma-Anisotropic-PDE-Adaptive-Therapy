# Track A result: GSE116520 core vs peritumoral (2026-12-09)

Protocol: `paper/trackA_gse116520_prereg_LOCKED_2026-12-09.md` (locked and pushed before run). One run.
Output: `output/trackA_gse116520/result.json`. No deviations.

| Metric | Value |
|---|---|
| n | 17 core / 17 peritumoral (PT) |
| Hypoxia program, raw AUROC | 0.834 (perm p 0.0002) |
| **Hypoxia after RNA purity (primary)** | **0.796 (perm p 0.0009) -> PASS (bar 0.70, p<0.05)** |
| RNA purity alone, AUROC | 0.609 |
| Purity median core / PT | 0.697 / 0.685 |
| Secondary index-paired sign test | 12/17 positive, p 0.072 (pairing assumed, not stated by GEO) |
| Bastola signature raw / adj | 0.865 / 0.851 |
| Saadawy signature raw / adj | 0.478 / 0.415 |

## Weakest points (must travel with the result)
1. **Purity adjustment may be weak here.** The frozen RNA purity model barely separates core from PT
   (median 0.70 vs 0.69, AUROC 0.61). PT tissue should be much less tumor-rich. So the model may be
   miscalibrated on quantile-normalised HT-12 arrays, and "beyond purity" is less certain than in Hu 2023
   (DNA purity). No DNA purity exists for this cohort.
2. Unpaired test; GEO does not state core/PT pairing. Index-paired sensitivity is only borderline (p 0.072).
3. n = 34 samples; single centre; array platform.
4. The Bastola edge signature separates better (0.85) than the hypoxia program; the hypoxia program is not the best marker here.

## Cross-cohort table (hypoxia program after purity, all locked)
| Cohort | Purity source | AUROC | p | Bar 0.70 |
|---|---|---|---|---|
| Gill GSE59612 | RNA model | 0.83 | sig | met |
| Ivy GAP | RNA model | 0.62 | 0.003 | not met |
| Hu 2023 | WES DNA | 0.66 | 0.006 | not met |
| GSE116520 | RNA model | 0.80 | 0.0009 | met |

Read: 4/4 cohorts significant, 2/4 above the bar. The two cohorts above the bar both rely on the RNA purity
model; the DNA-purity cohort (Hu) is the strictest test and gave 0.66. Effect is real and consistent, size moderate.
