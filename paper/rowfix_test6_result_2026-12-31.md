# rowfix, sixth fair test: FAIL (9 of 10 rules held)

Rules: `paper/rowfix_test6_rules_2026-12-31.md` (locked in commit 118a2e6 before the run). Numbers: `output/rowfix_test6_2026-12-31.json`. One run, 20 fresh real tables of one chip type (GPL570), made-up mistakes, no crashes. The computer restarted once in the middle; finished parts were kept, as the rules allow, and no result was looked at before the end.

## The rule that broke
**1b. On the 1,000 most varying genes, rowfix is not clearly better than its own version of test 4.** The lead is 0.0190 and the interval goes from -0.0002 to 0.0449. It had to be above 0. It missed by very little, but it missed, and the same rule broke in test 5.

Why: most tables show no difference. In 10 of 20 the change is under half a point. 7 tables gained more than that (the most: GSE121718, 41.2% to 61.2% right) and 3 lost (the most: GSE75003, 40.9% to 36.0%).

## All rules
| Rule | Result | |
|---|---|---|
| 1a. Most varying rows: above every rival, lead at least 0.05 | 0.506 (0.436 to 0.568) over window by window | held |
| 1b. Same rows: above rowfix of test 4 | 0.0190 (-0.0002 to 0.0449) | **broken** |
| 2. Same rows: at most 3% wrong | 1.1% | held |
| 3. Rows by chance: not more than 0.02 below rowfix of test 4 | 0.0005 (-0.0002 to 0.0012) | held |
| 4a. Whole tables: above every rival | 0.478 (0.409 to 0.541) | held |
| 4b. Whole tables: above rowfix of test 4 | 0.027 (0.012 to 0.046) | held |
| 5a. Small correct tables: wrong names | 0% | held |
| 5b. Whole correct tables: wrong names | worst table 0.2% | held |
| 5c. Random order | 0 names | held |
| 6. Exact copy: not more than 0.02 below rowfix of test 4 | 0.009 (0.006 to 0.012) | held |

## Right / wrong in %
| | rowfix now | rowfix of test 4 | Window by window | MuFu, our copy |
|---|---|---|---|---|
| Small, most varying | 75.0 / 1.1 | 72.8 / 0.9 | 57.1 / 33.9 | 16.9 / 47.8 |
| Small, by chance | 88.6 / 0.7 | 88.7 / 0.8 | 69.0 / 21.9 | 17.3 / 76.6 |
| Whole (sorted by gene, slip, hidden) | 86.0 / 2.1 | 84.2 / 3.0 | 68.0 / 31.9 | 33.5 / 22.0 |
| Whole, sorted by gene only | 66.5 / 6.2 | 63.9 / 8.2 | 64.2 / 35.6 | |

- No table stayed silent.
- Weakest points: sorted by gene (6.2% wrong names, a wrong gene in 3.6% of the rows), and hard small tables. 20 of 600 small runs with a mistake had more than 5% wrong names (21 in the version of test 4). The worst had 23.4% (GSE11285, slip).

## What we may say
- "On fresh tables with made-up mistakes, rowfix made far fewer wrong names than the simple rivals, in tests 5 and 6 (36 tables)."
- "It left correct tables alone in both tests." In test 6 the version of test 4 gave up to 3.6% wrong names in a small correct table, and the present one gave 0. We looked at this comparison only after the run.
- "In whole tables the changes since test 4 gave a small, clear gain in both tests."

We may **not** say that test 6 passed or "almost passed", or that the changes clearly help small tables.

## Limits
One chip type, all brain tumor studies. We made the mistakes and chose the limits. The rivals are simple methods or our own copy. Three test tables come from labs of used tables.

## Next (our recommendation)
Stop changing rowfix for small tables. The remaining gain is small and sits in a few hard tables, and each new test uses up tables. Write the tool up with all six tests: 1 to 3 passed, 4 to 6 failed. The real cases still wait for answers of the labs.
