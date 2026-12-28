# rowfix and CADE 6.0.0: code read and run, 2026-12-28

**Short answer: they solve two different problems. With an exact copy of the same data, CADE is better. With only a table from another lab, CADE cannot repair, and rowfix can.**

This is a check on PRACTICE tables with made-up mistakes. It is not a locked test. We did not change rowfix after it.

## What the CADE code does
`verify_deposit()` (file `R/15-deposit.R`, Zenodo 23662041, MIT license) turns the numbers of each row into a text key (up to 10 samples) and looks for the same key in the reference. So a repair needs a reference with the same samples, exactly the same numbers and the same number of rows. If one row has no exact partner, it gives no repair and says why. It uses no name orders, no shifts, and gives no confidence for each row.

## Result (3 practice tables, 10 kinds of mistake, 30 runs)
| Reference given | CADE: rows with the right name (mean) | CADE: runs with a repair |
|---|---|---|
| Exact copy | 40.0% | 12 of 30 (18 stopped: some names were lost, so the row numbers differ) |
| Exact copy, cut by us to the same rows | 100% | 30 of 30 |
| Copy rounded to 2 decimals, cut to the same rows | 0% | 0 of 30 |
| Copy on another scale, cut to the same rows | 0% | 0 of 30 (10 of these stopped because our scale change made numbers too big for one table; 20 are a fair try) |
| Table of another lab | 0% | 0 of 30 |
| Table of another lab, cut by us to the same probes and sample number | 0% | 0 of 30 |

CADE gave no wrong name in any run.

rowfix with the table of another lab, same tables and same mistakes: 83.3% right, 1.4% wrong over all 30 runs. This includes 3 runs with rows in random order, where rowfix gives no names.

## Where CADE is better
We gave rowfix the exact copy too (1 table, 3 kinds): 90.0% right for the table sorted by gene, 100.0% for names sorted in another way, 0% for rows in random order. CADE got 100% in all three with rows cut to the copy. So with an exact copy, use CADE or any exact match, not rowfix.

## Limits
- CADE was not made for a table of another lab. The 0% is a limit of its design, not a bug. Do not write "rowfix beats CADE" without this sentence.
- rowfix numbers come from its practice run, and rowfix was developed on these tables. The locked results are in `rowfix_test2_result_2026-12-27.md`.
- Only the repair part of CADE was compared. Its main work is something else (cell mixtures).
- MuFu (2004) is compared in `rowfix_vs_mufu_2026-12-28.md`.

Sources: `output/rowfix_vs_cade_cade_2026-12-28.json`, `output/rowfix_vs_cade_own_2026-12-28.json`, `output/rowfix2_practice_2026-12-26.json`. Code: `src/rowfix_vs_cade.py`, `src/rowfix_vs_cade.R`.
