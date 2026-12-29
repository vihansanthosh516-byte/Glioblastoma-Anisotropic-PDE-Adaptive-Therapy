# rowfix: more names in small tables with weak levels (2026-12-29)

**Not a test on new data.** All 23 tables were used before, and the mistakes are made up. Numbers: `output/rowfix_weak_2026-12-29.json`, script `src/rowfix_weak.py`. "Before" is the version of `paper/rowfix_keep_names_2026-12-29.md`.

## The problem
With the 1,000 most varying genes, many tables got no names at all. The reason: rowfix reads the table twice. The first reading uses only how high each gene usually is. In the failing tables we looked at, its surest names were mostly right (often 99% or more, lower in a few of the harder cases). The second reading learns more clues from these sure rows. With few rows this learning was noisy, so rowfix lost the good names of the first reading or gave up.

## The change (`src/rowfix.py`)
Only for tables whose levels agree weakly with the correct table:
1. With few sure rows, the learned weights are held near the simple level clue, unless the rows clearly say otherwise.
2. If the other clues are too weak to help, rowfix keeps the first reading instead of giving up.
3. It may start from 100 sure rows instead of 200.
4. To be safe, the levels must now give almost no names for 5 random orders of the rows, not only 1.

## Result, 1,000 most varying genes, right / wrong in %
Built on 13 tables, checked afterwards on 10 others. New made-up mistakes for both.

| Case | Built on: before | now | Checked: before | now |
|---|---|---|---|---|
| Correct table | 51.8 / 0.1 | 83.3 / 0.1 | 79.3 / 0.0 | 98.7 / 0.0 |
| Slip | 54.6 / 0.1 | 69.9 / 0.2 | 90.7 / 0.1 | 95.6 / 0.2 |
| Slips on both sides | 37.4 / 1.1 | 46.0 / 1.9 | 78.9 / 1.3 | 78.8 / 1.6 |
| Resort | 50.7 / 0.4 | 56.7 / 0.5 | 87.2 / 0.4 | 92.4 / 0.4 |
| Resort, many names lost | 12.8 / 0.4 | 22.9 / 0.4 | 48.0 / 0.7 | 49.2 / 0.7 |
| Moved block | 43.5 / 0.1 | 66.0 / 0.2 | 86.2 / 0.0 | 90.1 / 0.0 |
| All together | 41.8 / 0.4 | 57.5 / 0.5 | 78.4 / 0.4 | 84.2 / 0.5 |
| Runs without any name | 70 of 156 | 37 of 156 | 18 of 120 | 8 of 120 |

- Rows in random order: still 0 names in 345 runs.
- Genes picked by chance: almost the same as before.
- Whole tables: same names in 8 of 8 runs (4 tables).

## Weak points
1. **Slips on both sides got a little worse on the check tables.** No more right names, and wrong names rose from 1.3% to 1.6%. The worst run (GSE40583) went from 6.0% to 11.7% wrong.
2. Runs with more than 5% wrong names: 2 before and 5 now on the tables it was built on, 1 before and 2 now on the check tables.
3. GSE35493 still gets no names in any of its 12 runs, GSE104291 in 8 and GSE100935 in 6. In GSE35493 the levels agree very weakly (correlation 0.17 in one draw), so there may be too little to work with.
4. The strength 25 was chosen on the tables it was built on.
5. The whole table of GSE35493 still gets 4.4% wrong names although it has no mistake. That problem is older than this change. A later change lowers it to 0.7% (`paper/rowfix_whole_tables_2026-12-29.md`).
6. Holding weights near a starting value is a standard method. We do not claim that it is new.
