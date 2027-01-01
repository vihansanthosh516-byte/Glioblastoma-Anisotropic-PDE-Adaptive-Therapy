# rowfix, eighth fair test: PASS (12 of 12 rules held)

Rules: `paper/rowfix_test8_rules_2026-12-31.md` (locked in commit 1b9da4c before the run). Numbers: `output/rowfix_test8_2026-12-31.json`. One run, 28 new real tables of all diseases, two chips (GPL570 and GPL10558, 14 each), **made-up mistakes**, no crashes. After the run the code hashes were checked, and rule 1b was counted again with separate code (0.292, 0.188 to 0.405).

**Always say next to it: tests 4, 5, 6 and 7 failed. This was the fifth test since test 3.** rowfix was changed after each fail, and each test used new tables. Testing until a pass makes a lucky pass more likely. Here the leads are far from their limits, so luck is not a likely reason, but a repeat by somebody else would be stronger.

## All rules (lead = right minus wrong, 95% interval)
| Rule | Result | |
|---|---|---|
| 1a. Most varying rows: above every rival, also with the pool, by at least 0.05 | 0.614 (0.546 to 0.687) over window by window with the pool | held |
| 1b. Same: above rowfix with one table | 0.292 (0.188 to 0.404) | held |
| 1c. Same: above rowfix of test 4 | 0.343 (0.224 to 0.466) | held |
| 2. Same rows: at most 3% wrong | 1.2% | held |
| 3. By chance: not more than 0.02 below one table and test 4 | 0.062 (0.037 to 0.090) and 0.064 (0.038 to 0.096) | held |
| 4a. Whole tables: above every rival, also with the pool | 0.167 (0.155 to 0.180) over window by window with the pool | held |
| 4b. Whole tables: above rowfix with one table | 0.055 (0.044 to 0.067) | held |
| 4c. Whole tables: above rowfix of test 4 | 0.069 (0.054 to 0.086) | held |
| 5a. Small correct tables: wrong names | 0% | held |
| 5b. Whole correct tables: wrong names | worst table 0.004% | held |
| 5c. Random order | 0 names | held |
| 6. Better on each chip | yes, both | held |

## Right / wrong in %
| | rowfix, several tables | rowfix, one table | rowfix of test 4 | Window by window, pool | MuFu, pool (our copy) |
|---|---|---|---|---|---|
| Small, most varying | 84.4 / 1.2 | 54.8 / 0.8 | 49.5 / 0.5 | 56.5 / 34.6 | 19.7 / 57.0 |
| Small, by chance | 96.0 / 0.7 | 90.2 / 1.0 | 90.1 / 1.3 | 68.0 / 23.0 | 16.4 / 72.9 |
| Whole (sorted by gene, slip, hidden) | 91.8 / 1.3 | 86.6 / 1.6 | 85.9 / 2.4 | 86.8 / 13.0 | 30.3 / 39.3 |
| Whole, sorted by gene only | 75.5 / 3.8 | 61.7 / 4.8 | 62.7 / 6.8 | 64.1 / 35.8 | 62.3 / 22.9 |

## Weak points
1. **The mistakes are made up by us.** The real cases still wait for answers of the labs.
2. Small tables with many names lost stay hard: 34.2% right and 2.5% wrong on most varying rows. The worst single run has 22.1% wrong names (GSE15543). 9 of 280 small runs with a mistake have more than 5% wrong names; with one table it is 10.
3. Whole tables sorted by gene: 3.8% wrong names, a wrong gene in 2.5% of the rows. 5 of 28 tables have more than 5% wrong names, the worst 6.1%.
4. On most varying rows rowfix with several tables gives slightly more wrong names than with one table (1.2% against 0.8%), because it names many more rows.
5. "One table" is a lab drawn at random. A user who picks a well-fitting lab by hand would lose less. Part of the gain is more data, not a better method. The fair comparison is with the rivals that get the same pool.
6. The rivals are simple methods, our own copy of MuFu and our own older versions. CADE was in test 3 only.
7. Two chips, no RNA sequencing. Tables that did not look right at the entry check were left out before the test.

## What we may say
- "In a locked test on 28 new tables of all diseases and two chips, with made-up mistakes, rowfix with several correct tables put 84% of the names back in the hardest small tables and gave 1.2% wrong names. The best simple rival with the same help gave 57% right and 35% wrong."
- "It left correct tables alone and gave no names to tables in random order."
- "Four earlier versions failed their own locked tests."

We may **not** say that rowfix is proven on real mistakes, or that it works for RNA sequencing or other chips.

## Tests so far
1 to 3 passed, 4 to 7 failed, 8 passed. The 28 test tables are spent. For these two chips GEO holds thousands of series that we have not used.
