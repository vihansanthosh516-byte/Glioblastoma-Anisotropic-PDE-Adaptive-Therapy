# MERIT fresh test #2 (Petti GSE318564): result

Source: `output/trackA_microenv/fresh_petti.json` (one run, locked prereg `paper/trackA_microenv_petti_prereg_LOCKED_2026-12-11.md`, commit e8e3019).

| Pair | Malignant cells called (core/edge) | MERIT | state_only | best baseline (mac-minus-mg myeloid) | Neftel (tumor cells) |
|---|---|---|---|---|---|
| WU-1225 | 5983 / 399 | 0.568 | 0.765 | 0.427 | 0.623 |
| WU-1226 (CD45-neg) | 0 / 0 | 0.791 | 0.829 | 0.744 | n/a |
| GBM034 | 0 / 0 | 0.708 | 0.636 | 0.555 | n/a |
| Mean | | 0.689 | 0.743 | 0.575 | |

Locked verdicts: replicates **true** (3/3 > 0.5), beats best baseline **true** (0.689 vs 0.575), beats Neftel **false** (only 1 pair has a Neftel value; MERIT 0.568 < 0.623).

## Weakest point (critical)
The fixed CNV rule called 0 malignant cells in WU-1226 and GBM034. So their "non-malignant" sets contain the tumor cells too. In test #1 such patients were exploratory; this prereg did not carry over that rule, so by the locked text they count as primary. Read honestly: only WU-1225 is a clean non-malignant test, and there MERIT (0.568) loses to Neftel (0.623). The 2 high scores may reflect tumor-cell state, not the microenvironment. n = 3.

## Uniqueness goal
Not met. beats_neftel is false, and the positive verdicts rest on contaminated cell sets.
