# rowfix, fifth fair test: FAIL (8 of 9 rules held)

Rules: `paper/rowfix_test5_rules_2026-12-30.md` (locked in commit 290aba8 before the run). Numbers: `output/rowfix_test5_2026-12-30.json`. One run, 16 fresh real tables, made-up mistakes, no crashes.

## The rule that broke
**1b. On the 1,000 most varying genes, rowfix is not clearly better than its own version of test 4.** The lead is 0.041, but the interval goes from -0.004 to 0.096. It had to be above 0.

Why: 5 tables got much better or better (GSE4219 14.4% to 42.1% right, GSE66354 17.7% to 40.3%, GSE29796 5.6% to 27.3%, GSE279426 42.2% to 55.1%, GSE68071 59.6% to 61.3%), 2 stayed about the same, and 9 lost 1 to 5 points of right names. We think the loss comes from the rule that asks for strong evidence, but this was not checked.

## All rules
| Rule | Result | |
|---|---|---|
| 1a. Most varying rows: above every rival, lead at least 0.05 | lead 0.495 (0.425 to 0.576) over window by window | held |
| 1b. Same rows: above rowfix of test 4 | 0.041 (-0.004 to 0.096) | **broken** |
| 2. Same rows: at most 3% wrong | 0.8% | held |
| 3. Rows by chance: not more than 0.03 below rowfix of test 4 | -0.021 (-0.028 to -0.015) | held |
| 4a. Whole tables: above every rival | 0.153 (0.128 to 0.181) | held |
| 4b. Whole tables: above rowfix of test 4 | 0.014 (0.004 to 0.026) | held |
| 5a. Small correct tables: wrong names | mean 0.003%, worst table 0.1% | held |
| 5b. Whole correct tables: wrong names | worst table 0.02% | held |
| 5c. Random order | 0 names | held |

**Rule 3 held only because we made it looser before the run.** With the limit of test 4 (0.02) it would be broken too.

## Right / wrong in %
| | rowfix now | rowfix of test 4 | Window by window | MuFu, our copy |
|---|---|---|---|---|
| Small, most varying | 67.5 / 0.8 | 63.4 / 0.8 | 54.1 / 36.9 | 12.8 / 56.1 |
| Small, by chance | 87.9 / 0.6 | 90.5 / 1.1 | 68.2 / 22.8 | 18.7 / 72.3 |
| Whole (sorted by gene, slip, hidden) | 88.4 / 1.8 | 87.8 / 2.6 | 85.6 / 14.3 | 30.6 / 32.2 |
| Whole, sorted by gene only | 66.6 / 5.3 | 67.0 / 7.4 | 66.2 / 33.6 | |

- No table stayed silent.
- Sorted by gene: a wrong gene in 3.3% of the rows, before 5.0%.
- **Sorted by gene with an exact copy got worse:** 82.3% right, before 88.0%. In GSE279426 it fell from 87.8% to 43.1%.
- Weakest kind: small tables with many names lost, 24.1% right on the most varying rows.
- 14 of 480 small runs with a mistake had more than 5% wrong names, the worst 11.6%.

## What we may say
- "On fresh tables with made-up mistakes, rowfix made far fewer wrong names than the simple rivals, and it left correct tables alone."
- "In whole tables the changes gave a small, clear gain."

We may **not** say that the test passed, that the changes help small tables in general, or that they repaired the problem of test 4. On these 16 tables the version of test 4 also left the small correct tables alone (worst table 0.1% wrong), so this test cannot show that repair.

## Limits
We made the mistakes and chose the limits. Only two chip families, all brain tumor studies. Three test tables come from one hospital, and one comes from the lab of a used table. The rivals are simple methods or our own copy.

## Next
These 16 tables are now used up. They may help to find the two losses (small tables whose levels agree well, and exact copies), but not to prove a repair.
