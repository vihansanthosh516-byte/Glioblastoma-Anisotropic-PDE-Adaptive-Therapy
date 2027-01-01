# rowfix, seventh fair test: FAIL (10 of 11 rules held)

Rules: `paper/rowfix_test7_rules_2026-12-31.md` (locked in commit 1694f1f before the run). Numbers: `output/rowfix_test7_2026-12-31.json`. One run, 11 fresh real tables of one chip type (GPL570), made-up mistakes, no crashes. The run was split over four commands because of a time limit; finished parts were kept, as the rules allow, and no result was looked at before the end.

## The rule that broke
**1b. On small tables, rowfix with several correct tables (the pool) is not clearly better than rowfix with one correct table.** The lead is 0.072 and the interval goes from -0.016 to 0.165. It had to be above 0. This rule was already easier than the one that broke in tests 5 and 6, as the rules say.

Why: on the most varying rows 8 of 11 tables scored higher with the pool and 3 lower. The biggest gain is GSE23935 (0% to 71.5% right). The biggest loss is GSE12949 (82.8% to 38.6%), then GSE35208 (48.5% to 38.1%). So the pool sometimes hides the one lab that fits well. We looked at this after the run.

## All rules (lead = right minus wrong, 95% interval)
| Rule | Result | |
|---|---|---|
| 1a. Most varying rows: above every rival, also with the pool, by at least 0.05 | 0.485 (0.334 to 0.647) over window by window with the pool | held |
| 1b. Small, both kinds of rows: above rowfix with one table | 0.072 (-0.016 to 0.165) | **broken** |
| 1c. Same: above rowfix of test 4 | 0.108 (0.031 to 0.193) | held |
| 2. Most varying rows: at most 3% wrong | 0.5% | held |
| 3. Mean not below one table or test 4, each kind of rows | lowest 0.063 | held |
| 4a. Whole tables: above every rival, also with the pool | 0.137 (0.126 to 0.148) over window by window with the pool | held |
| 4b. Whole tables: above rowfix with one table | 0.050 (0.036 to 0.064) | held |
| 4c. Whole tables: above rowfix of test 4 | 0.086 (0.054 to 0.123) | held |
| 5a. Small correct tables: wrong names | 0% | held |
| 5b. Whole correct tables: wrong names | worst table 0.002% | held |
| 5c. Random order | 0 names | held |

## Right / wrong in %
| | rowfix, pool | rowfix, one table | rowfix of test 4 | Window by window, pool | MuFu, pool (our copy) |
|---|---|---|---|---|---|
| Small, most varying | 76.2 / 0.5 | 68.6 / 1.0 | 61.6 / 1.1 | 59.1 / 31.9 | 16.9 / 56.4 |
| Small, by chance | 94.8 / 0.8 | 88.9 / 1.1 | 88.9 / 1.3 | 69.0 / 22.1 | 21.5 / 71.6 |
| Whole (sorted by gene, slip, hidden) | 91.7 / 1.4 | 87.3 / 2.1 | 84.8 / 3.2 | 88.2 / 11.6 | 31.3 / 31.1 |
| Whole, sorted by gene only | 75.3 / 4.2 | 63.1 / 6.2 | 64.8 / 8.9 | 68.6 / 31.3 | 68.0 / 18.7 |

## Next to it
- The old form of the broken rule (most varying rows alone, against rowfix of test 4) would have held: 0.151 (0.020 to 0.300). It was not a rule of this test, so it does not turn the fail into a pass.
- Small runs with a mistake and more than 5% wrong names: 5 of 330 with the pool, 21 with one table. The worst has 14.3% (GSE35208, slips on both sides). Looked at after the run.
- On most varying rows the pool gives only 83.1% of the names back in tables without a mistake, 85.3% with one table. It says "no name" for the rest, not a wrong name.

## What we may say
- "On fresh tables with made-up mistakes, rowfix made far fewer wrong names than the simple rivals, in tests 5, 6 and 7 (47 tables), also when the rivals got the same pool (test 7)."
- "It left correct tables alone in all three tests."
- "In whole tables, several correct tables gave a clear gain over one correct table (11 fresh tables)." This rule held inside a test that failed.

We may **not** say that test 7 passed or "almost passed", or that the pool clearly helps small tables.

## Limits
11 tables from 9 labs, one chip type, all brain tumor studies. The intervals are a bit too narrow because some tables share a lab. We made the mistakes and chose the limits. The rivals are simple methods or our own copy; CADE was not in this test. The pool consists of tables that we used while building rowfix.

## Next
Our list has no fresh series left for this chip. A further test would need new tables, for example of other diseases. Tests so far: 1 to 3 passed, 4 to 7 failed. The real cases still wait for answers of the labs.
