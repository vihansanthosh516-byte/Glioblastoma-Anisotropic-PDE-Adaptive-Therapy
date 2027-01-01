# rowfix: fewer wrong names in correct whole tables (2026-12-29)

**Not a test on new data.** All tables were used before, and the mistakes are made up. Script `src/rowfix_keep_whole.py`. Final numbers: `output/rowfix_keep_whole_2026-12-29.json`. First try: `output/rowfix_keep_whole_first_try_2026-12-29.json`.

## The problem
The whole table of GSE35493 has no mistake, but rowfix gave 4.4% of its rows a wrong name. The cause is the one we saw in small tables: groups of about 10 to 200 rows jumped to a wrong place and came back.

## The change (`pieces()` in `src/rowfix.py`)
The strong-evidence rule (`paper/rowfix_keep_names_2026-12-29.md`) now also works on whole tables, but only for jumps of more than 10 rows. Rows that fail it get no name.

**The first try was worse.** It used the rule for every small slip too. That removed all wrong names in the correct table, but tables with very many small slips lost up to 15.9 points of right names (GSE18015, "drift"). So we changed it after seeing the check tables. They are therefore no longer an independent check.

## Result, right / wrong in %
| Whole table | Without the rule | With the rule |
|---|---|---|
| GSE35493, correct | 64.3 / 4.4 | 64.3 / 0.7 |
| GSE35493, slip | 63.3 / 5.0 | 63.1 / 0.5 |
| GSE35493, hidden mistake | 61.7 / 3.0 | 61.7 / 0.2 |
| GSE35493, resort | 60.5 / 3.7 | 60.5 / 0.8 |
| GSE35493, sorted by gene | 49.9 / 9.6 | 49.8 / 9.2 |
| 9 other tables, mean of 66 runs | 89.1 / 1.4 | 89.1 / 1.4 |

The largest loss of right names in all 76 runs is 0.17 points. Wrong names did not go up in any run.

## Weak points
1. The gain is almost only in one table, GSE35493. The other 10 whole tables had few wrong names of this kind.
2. **Tables sorted by gene are not helped:** 3.3% to 10.7% wrong names in the 14 runs of the kinds "symbol" and "symbol lost". This is now the largest known weakness for whole tables.
3. The limits (10 rows, 2 times chance) are our choice. The 10 rows were chosen after we saw these tables. In whole tables the chance level comes from 3 sets of 40 shifts, to save time.
