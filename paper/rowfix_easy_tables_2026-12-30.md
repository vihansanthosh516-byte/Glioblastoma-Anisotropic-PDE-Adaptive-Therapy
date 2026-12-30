# rowfix: why easy tables and exact copies got worse in test 5, and the repair (2026-12-30)

**Not a test on new data.** All 32 tables come from the locked tests 4 and 5 and are used up. The repair was made while looking at them, so there is no independent check. The mistakes are made up. Numbers: `output/rowfix_easy_2026-12-30.json`, script `src/rowfix_easy.py`. The runs that switched off one change at a time were not saved to a file.

## The causes
1. **Easy small tables.** The strong-evidence rule judged every small piece of rows by itself. Between two real small slips a piece is often too short to pass, so right names were thrown out.
2. **Exact copies of a table sorted by gene.** The new partner clue learns from the rows that look sure. In a sorted table about 10% of them are single rows with a wrong name, and these blurred the clue.

## The repair (`src/rowfix.py`)
1. If more than half of the named rows keep their given name, the rule stays as strict as before. If not, the table is clearly damaged, and pieces that differ by at most 10 rows are judged together.
2. The partner clue is learned twice. The second time without the sure rows that do not fit their name.

## Result, right / wrong in %
| | Tables | Now | Version of test 5 | Version of test 4 |
|---|---|---|---|---|
| Small, most varying: slip | 32 | 87.5 / 0.3 | 87.3 / 0.2 | 76.0 / 0.7 |
| Small, most varying: slips on both sides | 32 | 60.8 / 1.9 | 56.6 / 1.5 | 58.3 / 2.7 |
| Small, most varying: resort | 32 | 77.5 / 1.8 | 72.6 / 0.8 | 65.1 / 0.9 |
| Small, most varying: resort, many names lost | 32 | 31.1 / 1.1 | 26.9 / 0.6 | 31.2 / 1.9 |
| Small, most varying: moved block | 32 | 83.9 / 0.2 | 82.7 / 0.0 | 70.4 / 0.0 |
| Small, most varying: no mistake | 32 | 91.1 / 0.0 | 91.1 / 0.0 | 75.1 / 0.7 |
| Whole, sorted by gene, another lab | 32 | 69.8 / 4.9 | 69.1 / 5.1 | not run |
| Whole, sorted by gene, exact copy | 32 | 88.1 / 0.3 | 81.8 / 0.5 | not run |

- Net score (right minus wrong) on small tables with mistakes, most varying rows: 2.5 points above the version of test 5 (interval 1.3 to 4.1) and 8.1 above that of test 4 (3.6 to 13.5). Rows by chance: 1.5 (1.0 to 2.0) and 0.2 (-0.2 to 0.8).
- Rows in random order still get no names (64 small and 8 whole runs). Correct whole tables: 99.7% right, before 99.8% (8 tables).

## Weak points
1. **More wrong names in damaged small tables than in test 5.** Runs with more than 5% wrong: 14 of 320, against 7 (test 5) and 22 (test 4). The worst is GSE4219, resort: 44.2% right and 20.1% wrong, against 26.0% and 7.8%.
2. On rows by chance rowfix is not clearly better than the version of test 4.
3. The limits (more than half, 10 rows, two rounds) are our choice, made on these tables.
4. Earlier changes also looked good on used tables, and tests 4 and 5 still failed.

Only a new locked test can show whether this holds. Our list has 40 unused series left for GPL570 and 1 for GPL10558, so it would cover almost only one chip type.
