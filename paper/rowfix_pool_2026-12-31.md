# rowfix with several correct tables instead of one (2026-12-31)

**Used tables only, made-up mistakes. Not a locked test and not proof.** Vihan chose "Keep improving rowfix" after test 6 failed.
Code: `src/rowfix.py` (`pool`, `weigh`), check: `src/rowfix_pool.py`. Every number below comes from `output/rowfix_pool_2026-12-31.json`.

## Problem
rowfix compared a table with one correct table from another lab. On hard small tables that one table was often too different, so rowfix named few rows.

## Change
1. `pool()`: up to 10 correct tables of the same chip become one. Each gene is centred within its lab. A name is kept if more than half of the labs have it.
2. `weigh()`: on the sure rows rowfix learns which mix of labs is most like the damaged table. With few sure rows it stays near equal weights.

## Check
42 used tables of tests 4 to 6 (36 GPL570, 6 GPL10558). The correct tables always come from another test and another contact person than the damaged table. They were drawn at random, 10 or as many as there were (fewer than 10 for GPL10558). The method was built while looking at 5 of the 42 tables, so the table below shows only the other 37. Right / wrong in % of all rows, mean.

| Rows | Runs | rowfix, one table | rowfix, pool | Window by window, one | Window by window, pool |
|---|---|---|---|---|---|
| Small, most varying, 5 kinds of mistakes | 185 | 72.1 / 1.2 | **87.6 / 0.5** | 53.7 / 37.4 | 61.0 / 30.1 |
| Small, by chance, 5 kinds of mistakes | 185 | 89.5 / 1.2 | **94.8 / 0.6** | 67.1 / 23.9 | 68.1 / 22.8 |
| Whole, sorted by gene | 37 | 67.8 / 5.7 | **77.1 / 3.9** | 65.3 / 34.5 | 68.1 / 31.8 |
| Whole, no mistake | 8 | 99.1 / 0.01 | 100.0 / 0.00 | 85.3 / 14.5 | 97.3 / 2.5 |
| Whole, hidden mistakes | 8 | 98.6 / 0.05 | 99.9 / 0.01 | 80.2 / 19.7 | 92.8 / 7.2 |

- Gain in right names, pool minus one table, over tables (95% bootstrap interval): most varying 15.5 (7.5 to 24.6), by chance 5.3 (1.9 to 9.2), sorted by gene 9.3 (7.7 to 10.8). Wrong names go down in all three: -0.6 (-1.1 to -0.2), -0.7 (-1.2 to -0.3), -1.7 (-2.0 to -1.5).
- Sorted by gene: more right and fewer wrong names in all 37 tables.
- Rows in random order got no name at all in every run (84 small, 9 whole).
- MuFu (our copy) with the same help, sorted by gene, 37 tables: 67.1 / 18.6 with one table, 67.5 / 19.1 with the pool. It hardly gains.
- Small runs with more than 5% wrong names: 2 of 370, against 22 of 370 with one table.

## Weak points
1. **Used tables.** Changes also looked good on used tables before tests 4, 5 and 6, and those tests failed. Only a new locked test can show whether this holds.
2. **The pool can also cost names.** On most varying rows 8 of 37 tables lost right names, the worst GSE68424 by 23.8 points and GSE65363 by 20.9.
3. The worst small run is GSE68424, slips on both sides: 73.9% right and 9.3% wrong.
4. Many names lost stays hard: 58.2 / 1.1 on most varying rows. Tables sorted by gene still have 3.9% wrong names, and 7 of 37 have more than 5%.
5. It needs several correct tables of the same chip. Tried on two chip types only.
6. One draw of labs and of mistakes per table. The number 10 and the pull to equal weights are our choice, looked at on the 5 tables only.
7. CADE was not run again with the pool. Using many labs as a reference is a known idea in general; we did not search the literature for it in this use, so we claim nothing new about the pool itself.
8. The gain is partly more information, not a better method. The fair comparison is with rivals that get the same pool, as above.
