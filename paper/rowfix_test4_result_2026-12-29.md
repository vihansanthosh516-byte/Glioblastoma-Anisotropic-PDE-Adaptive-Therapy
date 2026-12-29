# rowfix, fourth fair test: FAIL (2026-12-29)

**Short answer.** The changed rowfix failed the test, because one rule was broken: it gave too many wrong names in three small tables that had **no mistake at all** (up to 14.6% of the rows of a table). The other six rules held. So the changed rowfix is not safe yet on small tables that may be correct.

Run once, on 16 fresh tables, by the rules locked in commit 627de0e (`rowfix_test4_rules_2026-12-29.md`). All hashes were checked before the run. No crashes. Made-up mistakes. Numbers: `output/rowfix_test4_2026-12-29.json`.

## The rules
| Rule | Result | Held? |
|---|---|---|
| 1. Most varying rows: above every rival, by at least 0.05 | best rival is window by window: lead 0.479 (0.390 to 0.572); old rowfix: lead 0.496 (0.319 to 0.670) | yes |
| 2. Same rows: at most 3% wrong | 1.2% | yes |
| 3. Rows by chance: not below the old rowfix by more than 0.02 | +0.003 (-0.015 to 0.026) | yes |
| 4. Whole tables: not below the old rowfix by more than 0.005 | +0.010 (0.000 to 0.031) | yes |
| 5a. Tables without a mistake: at most 1% wrong on average, 3% in each | 0.9% on average, but **14.6%, 6.8% and 5.4%** in three cases | **no** |
| 5b. Random order: at most 1% named | 0% in all runs | yes |

The three cases: GSE40904 (most varying, 14.6%), GSE43378 (most varying, 6.8%), GSE35493 (by chance, 5.4%). In the third one the old rowfix was wrong too, more often (10.7%). In the first two the old rowfix gave no wrong names, because it was mostly or fully silent. So there the changes brought the harm.

## Small tables with mistakes (right / wrong, %)
| Rows | rowfix now | rowfix before | Window by window | MuFu, our copy |
|---|---|---|---|---|
| 1,000 most varying | 59.8 / 1.2 | 9.1 / 0.1 | 50.8 / 40.2 | 13.5 / 52.3 |
| 1,000 by chance | 90.5 / 1.5 | 90.3 / 1.5 | 66.6 / 24.3 | 17.1 / 72.1 |

- 2 of the 16 tables stayed silent on the most varying rows (GSE104291, GSE35493).
- Between tables the result differs a lot: from 0% to 98.4% right.
- Weakest kind: many names lost, 37.1% right.

## Second question: an exact copy of the same data
**Yes to both.** 93.8% right and 0.1% wrong, before 78.1% and 0.9%; lead 0.163 (0.065 to 0.288). The first fix (smaller fitting steps) holds on fresh tables.

## Whole tables
Same names as before in 75 of 80 runs. The 5 others are GSE35493 (4) and GSE43378 (1). They got more right names but also more wrong ones (for example GSE35493, slip: 37.2 / 1.1 before, 65.2 / 4.2 now). The rule held, but the wrong names went up here too.

## What we may say
- "With an exact copy, the fix works on fresh tables."
- "On small tables of the most varying genes with made-up mistakes, rowfix now names far more rows right than before and than the simple rivals. But it failed the test, because it also spoiled some tables that were correct."

We may **not** say that the changed rowfix passed, or that it is safe for small tables.

## Next
These 16 tables are used up. They may now help to find the cause, but not to prove a repair. An idea, not tested: keep the given names unless the evidence against them is strong, so that a correct table is left alone. That would need a fifth test on new tables, and two chip families have no unused series left in our list.

Limits: we made the mistakes ourselves; all tables are brain tumor studies; only 2 test tables each for two chip families; the limits were our choice.
