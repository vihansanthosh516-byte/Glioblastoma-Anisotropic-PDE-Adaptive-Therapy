# Track B range forecast: comparison result (2026-12-28)

Note: `result_copy.txt` in the same folder is the committed copy of `result.json`; the .json could not be uploaded from the cloud session (Git LFS host blocked).

**The gate failed (A and B). DEVELOPMENT ONLY, SPENT COHORTS.** Plan and code were pushed before the run (commit c56b1e4): `paper/trackB_range_methods_plan_2026-12-28.md`. One run. Every number is from `output/track_b_range_methods_20261228/result.json`. 1,271 pairs, 623 patients, six cohorts, one held out at a time.

## Pooled scores (patient means; lower score is better)
| Method | Score | 90% interval score | Coverage | Width |
|---|---|---|---|---|
| EMP | 0.902 | 8.68 | 0.935 | 6.58 |
| EMG | 0.902 | 8.43 | 0.914 | 5.77 |
| TLS | 0.908 | 9.00 | 0.907 | 4.99 |
| LQR | 0.913 | 8.43 | 0.897 | 5.67 |
| LOCAL | 0.915 | 8.49 | 0.886 | 5.57 |
| CQR | 0.915 | 8.40 | 0.890 | 5.52 |
| GBQ | 0.924 | 8.51 | 0.878 | 5.10 |
| QRF | 0.926 | 8.40 | 0.901 | 5.89 |
| MOND | 0.929 | 9.37 | 0.897 | 5.81 |
| CONST | 0.950 | 10.05 | 0.898 | 5.86 |
| HCP | 0.962 | 10.97 | 0.934 | 8.81 |
| GAUSS | 0.995 | 9.96 | 0.911 | 6.34 |

Score = 2 x mean pinball loss over 19 quantiles.

## Gate A: the candidate must beat all ten. Failed
EMP had the lowest score but its lead over TLS and LOCAL is not secure (95% limits cross 0). It beat the other eight. On the secondary 90% interval score EMP was not the best: QRF, CQR, LQR, EMG, LOCAL and GBQ scored lower.

| EMP minus | Difference | 95% interval |
|---|---|---|
| CONST | -0.0484 | [-0.0719, -0.0263] |
| GAUSS | -0.0937 | [-0.1142, -0.0742] |
| MOND | -0.0274 | [-0.0451, -0.0111] |
| LQR | -0.0112 | [-0.0216, -0.0018] |
| GBQ | -0.0220 | [-0.0384, -0.0067] |
| QRF | -0.0246 | [-0.0432, -0.0068] |
| CQR | -0.0137 | [-0.0244, -0.0040] |
| HCP | -0.0603 | [-0.0828, -0.0392] |
| LOCAL | -0.0131 | [-0.0316, +0.0044] |
| TLS | -0.0068 | [-0.0177, +0.0030] |
| EMG | -0.0008 | [-0.0037, +0.0022] |

EMG is the ablation (one global fit). Pooling over cohorts added nothing measurable to the score.

## Gate B: coverage in each cohort. Failed
EMP covered CFB 0.962, LUMIERE 0.911, MU 0.880, UCSD 0.952, UCSF 0.989, WAW 0.685. The target was 0.85 to 0.97 (UCSF is above it) and at least 0.80 in the two small cohorts (WAW is below it). No method reached 0.80 on WAW.

## What this shows
- Ranges that depend on tumor size and time gap score better than one fixed width (EMP minus CONST -0.048, 95% interval [-0.072, -0.026]). This is post hoc: the size effect was seen before the plan was written.
- WAW is 33 pairs from 23 patients. In 4 of the 33 the core goes to exactly zero at the next scan (`output/track_b_vig_cfb_waw_20261115/test_pairs.csv`). These jumps are among the largest misses. Whether they are repeat surgery, response or mask errors is not checked.
- A distribution-free 90% guarantee for a new hospital needs at least 9 source cohorts under standard hierarchical conformal prediction, because the new cohort carries weight 1/(K+1), which must be at most 0.10. We have 6. My HCP comparator left out that infinite-weight term, so it has no guarantee here.

## Limits
- Spent cohorts, and the candidate was designed after a look at the same errors.
- Comparators are my own simple versions, with fixed settings, not the authors' code. LOCAL uses a plain kernel, without the randomization that gives localized conformal its guarantee.
- 11 contrasts, no multiplicity correction.
- Novelty: only a search of titles, abstracts and some passages. Mixture models for tumor growth (PMID 24488234), conformal lesion-size ranges (arXiv 2609.21197), size-dependent measurement error (PMC3157977) and new-group conformal methods (arXiv 2608.15500, 2403.16336) all exist. EMP combines known parts. The uniqueness rule is not met.

## Decision
Yale stays closed. EMP is not tuned further on these cohorts.
