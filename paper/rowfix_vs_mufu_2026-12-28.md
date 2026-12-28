# rowfix and MuFu (2004), 2026-12-28

**Short answer: on the mistakes MuFu was made for, it is a tie. On the other kinds of row mistakes, rowfix repairs many more rows and names fewer wrong.**

This is a check on 3 PRACTICE tables with made-up mistakes. It is not a locked test. rowfix was not changed for it or after it.

## The MuFu here is our copy
Tu et al. 2004 (BMC Genomics 5:64, PMC521069, full text read) give no program to download, and we found none in a web and code search. We rebuilt it from the text: cut the table into plates (384 rows, then 96), Pearson distance between each table plate and each name plate, ranks, a second pass with the plate turned by 180 degrees, 4 pairs of single arrays that must agree.

The paper gives no numbers for "outlier" and "close to the mean". We set 3.09 SD and 2.5 SD before the first run and did not change them. These strict numbers may be unfair to the original, so we also ran two more generous versions:
- **Generous rule:** a plate is repaired when table plate and name plate are the best match of each other in all 4 pairs.
- **Most help:** the same, and plates are also made from every name order that rowfix knows. The original does not do this.

## Result (mean share of rows with the right name / with a wrong name)
| Mistake | Runs | MuFu, as in the paper | MuFu, generous rule | MuFu, most help | rowfix |
|---|---|---|---|---|---|
| Plates swapped and turned, moved rows only | 3 | 18.1% / 30.6% | 94.4% / 0.0% | 94.4% / 0.0% | 97.6% / 0.2% |
| Plate skipped, moved rows only | 3 | 0.0% / 20.0% | 97.5% / 0.3% | 97.5% / 0.3% | 99.0% / 0.0% |
| Table sorted by gene | 6 | 0.0% / 17.1% | 0.0% / 9.6% | 37.1% / 13.8% | 72.9% / 6.0% |
| Older kinds (slips, lost names, other sorting) | 18 | 21.1% / 18.9% | 21.0% / 6.0% | 23.7% / 7.5% | 98.0% / 0.3% |
| No mistake | 3 | 100.0% / 0.0% | 98.5% / 0.0% | 98.5% / 0.0% | 99.4% / 0.0% |
| Rows in random order (right answer: no name) | 3 | 0.0% / 22.0% | 0.0% / 8.7% | 0.0% / 12.6% | 0.0% / 0.0% |

Over the last four lines together (30 runs): most helped MuFu 31.5% / 8.5%, rowfix 83.3% / 1.4%.

## Why
MuFu compares fixed plates. If one name is lost, all rows below move by one row, and no plate fits any more. rowfix looks for every shift.

## Limits
- Our copy, not the original program. Do not write "rowfix beats MuFu" without this sentence.
- MuFu was made for swapped, skipped and turned plates in spotted arrays with production records. The other kinds are outside its purpose.
- Plate mistakes: 3 tables only. The small lead there means nothing. Call it a tie.
- MuFu compares single arrays, as in the paper. We did not try mean values of many arrays, which could help it.
- rowfix was developed on these practice tables. Locked results: `rowfix_test2_result_2026-12-27.md`.
- The older rival "window by window" stays the strongest rival we tested (72.1% / 27.8% on the same 30 runs).

Sources: `output/rowfix_vs_mufu_mufu_2026-12-28.json`, `output/rowfix_vs_mufu_rowfix_2026-12-28.json`, `output/rowfix2_practice_2026-12-26.json`. Code: `src/rowfix_vs_mufu.py`.
