# Why rowfix was silent on the most varying genes, and a fix (2026-12-28)

**Short answer.** rowfix took for granted that the usual levels of right pairs agree with a correlation of 0.8. Among the most varying genes the agreement was only 0.19 to 0.46 in the four silent tables, so every row looked like a stranger. rowfix now learns the agreement from the table, and gives names only if the other clues confirm them. Two of the four silent tables are now repaired. **The other two still get no names.**

Not a locked test: used tables, made-up mistakes, small tables of 1,000 rows.

## The cause
1. The right order and shift were found in all tables, also in the silent ones (seen in a one-time trace that was not saved). The loss came later, in the walk along the rows, where the state "no name" won everywhere.
2. Level agreement (`output/rowfix_small_levels_2026-12-28.json`), most varying rows: silent tables GSE45117 0.19, GSE100935 0.29, GSE62153 0.35, GSE5281 0.46. Tables that worked: 0.64 to 0.73. Rows by chance: 0.74 to 0.91, all worked.
3. A second flaw: rowfix learned from partner genes only if it had 1,000 sure rows. A table of 1,000 rows never has that many. So small tables used the level alone.

## The change (`src/rowfix.py`)
- If less than half of the rows get a name, rowfix learns the level agreement and walks again. It accepts this only if the same walk on shuffled rows gives names to less than 2% of them.
- After that, the other clues (spread, partner genes) must confirm the names on rows that were kept out of the learning. If there are fewer than 200 sure rows, or the check fails, it gives no names.
- Learning now starts at 200 sure rows, with fewer directions when there are fewer than 1,000.

## Result (right / wrong, % of rows)
`output/rowfix_small_2026-12-28.json`: 7 tables, 8 repeats, 5 kinds of rows with an order (one of them without a mistake), plus random order.

| Table, most varying rows | Before | After |
|---|---|---|
| GSE5281 (built on) | 1.3 / 0.0 | 96.4 / 0.2 |
| GSE50161 (built on) | 92.6 / 1.7 | 99.9 / 0.0 |
| GSE100935 (built on) | 1.3 / 0.1 | **0.0 / 0.0** |
| GSE62153 | 0.2 / 0.0 | 97.2 / 0.2 |
| GSE45117 | 0.0 / 0.0 | **0.0 / 0.0** |
| GSE62802 | 95.2 / 0.2 | 99.5 / 0.1 |
| GSE42669 | 95.7 / 0.1 | 99.0 / 0.1 |

- "Built on": I looked at these three tables while making the change. The other four were run only after the first version was finished. The later changes of 2026-12-29 were made while looking at all seven.
- Rows by chance: on the four other tables nothing gained (98.9 / 0.1 before, 98.8 / 0.1 after). Two tables lost a little: GSE100935 96.7 to 95.0, GSE42669 99.6 to 98.9. GSE50161 gained: 85.5 to 98.7.
- Rows in random order: no names in all 112 runs.
- Worst single run after the change: 4.4% wrong.
- **Whole tables:** the names were exactly the same before and after in 36 of 36 runs (3 used tables, 12 kinds, `output/rowfix_small_whole_tables_2026-12-28.json`). So the results of locked test 3 should not change, but only 3 of its 16 tables were run again.

## Update of 2026-12-29: a harder, more real setting
In the numbers above, the reference was cut to the same 1,000 genes, and the genes varied most in **both** tables. That is too kind. In real use the reference is a whole table, and only the lab's own table decides which genes vary most. In that setting the first version of the change was mostly silent again (seen in a trial that was not saved).

Two more changes repaired most of it: levels are now ranked only among the genes of the small table (this was already done for tables of more than 1,000 rows), and the order of the whole reference list is no longer tried for a small part of the genes. All numbers in this note are from the final version.

`output/rowfix_test4_used_tables_2026-12-29.json`, the same 7 used tables, whole reference in random row order, 5 kinds of mistakes, 3 repeats, right / wrong in %:

| Rows | rowfix before | rowfix now | Window by window |
|---|---|---|---|
| most varying | 8.5 / 0.3 | 56.5 / 0.7 | 48.2 / 42.7 |
| by chance | 87.8 / 1.2 | 92.7 / 1.0 | 67.7 / 23.3 |

GSE100935 stays silent (0 / 0), and GSE62153 gets only 23.3% right. **All 7 tables were used to make these last changes.** So only fresh tables can show if it works: see `rowfix_test4_rules_2026-12-29.md`.

## Weak points
- GSE100935 and GSE45117 stay silent. Without the check by other clues, GSE100935 got a part of its names back but also many wrong ones (roughly one wrong for every two to four right, from trial runs that were not saved), so silence is the better answer there.
- The numbers 200, 2% and one half were chosen by hand on the three "built on" tables.
- In some kinds the reference table stands in the right row order, which makes the repair easier. This was the same before and after.
- Tested once on fresh tables on 2026-12-29: **FAIL**, see `rowfix_test4_result_2026-12-29.md`.

Code: `src/rowfix.py`, `src/rowfix_small.py`, `tests/test_rowfix_small.py` (the old version fails 3 of its 6 tests).
