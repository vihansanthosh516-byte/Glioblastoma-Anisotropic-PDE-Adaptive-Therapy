# rowfix: fewer wrong names in whole tables sorted by gene (2026-12-29)

**Not a test on new data.** All tables were used before, and the mistakes are made up. Numbers: `output/rowfix_directions_2026-12-29.json`, script `src/rowfix_directions.py`. "Before" is the version of `paper/rowfix_whole_tables_2026-12-29.md`.

## The problem
If a table was sorted by gene but its names were not, rowfix gave 3% to 11% wrong names. We looked at four such tables. Between 9% and 40% of the wrong names were another probe of the same gene. Most of the others were single rows that belong far away. The walk cannot see single rows, so each row must speak for itself, and its evidence was too weak.

## The change (`src/rowfix.py`)
1. **A stronger partner clue** (`directions()`). Before, 40 directions counted equally. Now rowfix finds the mixes of samples of both tables that agree best over the sure rows (canonical correlation), together with level and spread, and weights each by how well it agrees on other sure rows. In a side check on 6,000 left-out rows this told right from wrong pairs better in all 4 tables (this side check was not saved to a file).
2. **A limit per row in whole tables.** Some genes simply differ between two labs. One such row could push a whole stretch to a wrong place.
3. **Names back** (`refill()`). A stretch without names gets them back if the rows around it have the same shift, the names are free, and its own evidence is strong.

## Result, right / wrong in % (wrong gene in brackets)
The change was built on 4 tables. The others were run afterwards, but points 2 and 3 were made after a first look at them, so they are **not** an independent check.

| Whole tables | Runs | Before | Now |
|---|---|---|---|
| Sorted by gene, 4 tables built on | 4 | 68.9 / 7.7 (5.0) | 71.2 / 5.8 (3.6) |
| Sorted by gene, 12 other test 4 tables | 12 | 70.2 / 6.0 (4.1) | 71.5 / 4.6 (2.9) |
| Sorted by gene, 3 older tables | 6 | 73.5 / 7.8 (5.3) | 73.8 / 5.8 (3.8) |
| Correct table, 12 other test 4 tables | 12 | 96.6 / 0.1 | 99.4 / 0.0 |
| Other mistakes, 12 other test 4 tables | 36 | 95.4 / 0.1 | 98.9 / 0.1 |
| Other mistakes, 3 older tables | 24 | 98.0 / 0.3 | 98.5 / 0.2 |

- Wrong names fell in 20 of the 22 sorted runs. The worst run went from 11.4% to 7.5%.
- The hardest whole table, GSE35493, went from 64.3% to 99.4% right names when it has no mistake.
- Rows in random order still get no names (3 whole-table runs and 92 small-table runs).
- Small tables (1,000 rows) stay almost the same, because the new clue needs 1,000 sure rows.

## Weak points
1. **Sorted tables are still the weakest kind:** 4.6% to 5.8% wrong names on average, and only about 72% right.
2. In GSE100534 wrong names rose a little (3.5% to 3.6%, and 3.3% to 3.7%). In GSE63037 rowfix lost 4.4 points of right names.
3. Three Illumina tables without a mistake lose about 1.5% of their names. In the table we checked, almost all of these rows have no gene and are not in the correct table, so nothing can confirm them.
4. The made-up damage gives 10% of the probes another gene. That share is our assumption.
5. The raw score of the new clue is too sure of itself when data are not normal. rowfix scales it afterwards with sure rows.
6. Canonical correlation is an old, standard method. We do not claim that it is new, and we did not search whether it was used for this task before.
