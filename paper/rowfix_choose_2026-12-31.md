# rowfix chooses between several answers (2026-12-31)

**Used tables only, made-up mistakes. Not a locked test.** Code: `repair_many`, `agree_on` in `src/rowfix.py`; check `src/rowfix_choose.py`. Numbers: `output/rowfix_choose_2026-12-31.json`.

**Problem.** In test 7 a mix of up to 10 correct tables (the pool) sometimes did worse than one table: the mix can hide the one lab that fits well.
**Change.** For a table of at most 5,000 rows, rowfix now runs once with the pool and once with each lab alone. It takes the answer that names the most rows. Then it drops each name that most of the other answers reject. Whole tables use the pool only, as in test 7.
**Why this can work.** rowfix gives no name when it is not sure, so an answer with many names comes from a correct table that fits.

| Small tables, 5 kinds of mistakes, right / wrong in % | Most varying (50 tables) | By chance (49 tables) |
|---|---|---|
| One lab | 58.4 / 0.9 | 87.2 / 1.3 |
| Pool | 85.0 / 0.5 | 94.8 / 0.6 |
| Most names | 89.8 / 1.0 | 96.3 / 0.9 |
| **Most names, without rejected names (chosen)** | **89.6 / 0.9** | **96.1 / 0.8** |
| All answers put together | 90.9 / 1.4 | 97.3 / 1.3 |

Tables with a lower score than with one lab (by more than half a point): pool 5 and 3, chosen way 0 and 0. Rows in random order: no names with any way.

## Weak points
1. We compared ten ways on these tables and chose one, so its numbers are a bit too good.
2. The chosen way gives more wrong names than the pool alone: runs with more than 5% wrong 14 against 3 (of 250) on most varying rows.
3. "One lab" is a lab drawn at random, not the best one.
4. It is up to 11 times slower on small tables. Whole tables gain nothing from this step.
5. Voting over several runs is a general idea and not new by itself.
