# rowfix: no more jumps away from the given names on weak evidence (2026-12-29)

**Not a test on new data.** All 23 tables were used before, and the mistakes are made up. Numbers: `output/rowfix_keep_2026-12-29.json`, script `src/rowfix_keep.py`.

## The problem
Locked test 4 failed because rowfix gave up to 14.6% wrong names in small tables that were correct (`output/rowfix_test4_2026-12-29.json`). The wrong names came in runs of rows: a run of about 5 to 90 rows jumped to a wrong place far away and then came back. In these tables the levels agree only weakly with the reference, so a run of weak rows can fit a wrong place by chance.

## The change (`pieces()` in `src/rowfix.py`)
In a small table, each run of rows with one shift must now fit clearly better than the names given to it and than the shifts of the runs next to it. "Clearly" means 2 times the best fit that shifts far away reach by chance in the same table. If not, the run gets no name. It does not get the given name back, so the user sees "not sure".
Tables with more than half of the genes of the chip do not use this rule.

## Result, right / wrong in %
Built on: 7 older tables and the 6 test 4 tables that share one reference. Checked afterwards: the 10 other test 4 tables. The factor 2 was set before the comparison.

| 1,000 rows | Tables | Without the rule | With the rule |
|---|---|---|---|
| Mistakes, most varying genes | built on | 42.4 / 1.6 | 41.3 / 0.4 |
| Mistakes, most varying genes | checked | 79.5 / 0.8 | 77.4 / 0.5 |
| Mistakes, genes by chance | built on | 87.0 / 2.2 | 84.5 / 0.7 |
| Mistakes, genes by chance | checked | 94.2 / 0.8 | 93.2 / 0.5 |

| Correct small tables | Runs | Runs with any wrong name | Worst run, wrong names |
|---|---|---|---|
| Built on, without / with the rule | 208 | 22 / 4 | 14.6% / 1.5% |
| Checked, without / with the rule | 160 | 4 / 0 | 7.2% / 0% |

The correct tables were also tried with only 4 or 10 samples, to make the evidence weaker. Rows in random order still get no names. Whole tables: same names in 6 of 6 runs (3 tables).

## Weak points
1. The check tables gave few wrong names without the rule (4 of 160 runs), so they say little about how well the rule works. The big gain is on the tables it was built on.
2. It costs right names: 1.0 to 2.5 points in tables with mistakes.
3. The same tables are used several times, so the runs are not independent.
4. The most varying genes of the tables it was built on are still named in only about 41% of rows.
5. Asking that a run beats chance is a common idea in statistics. We do not claim that it is new, and did not search for it here.
6. The rule is off for whole tables, where wrong names also went up in 2 tables of test 4.

Only a new locked test on unused tables can show that the repair works.
