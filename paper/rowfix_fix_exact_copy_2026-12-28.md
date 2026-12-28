# Why rowfix gave no names in easy cases, and the fix (2026-12-28)

**This is a bug fix found after locked test 3. It is development, not a test.** The result of test 3 stays as it is (`paper/rowfix_test3_result_2026-12-28.md`).

## The case
In test 3, rowfix got an exact copy of the same data as the correct table. When the names were only sorted in another way, it gave no names in 7 of 16 tables.

## The cause
The first pass of rowfix had already put 99% to 100% of the rows in place in all 7. Then rowfix learns from these rows how right pairs differ from wrong pairs (logistic regression). With a copy, right and wrong pairs differ almost perfectly. The fitting steps (Newton) were then too big, jumped past the answer and did not come back. rowfix saw a useless fit and refused, or lost all rows in the second pass.

The last check of single rows (`alone`) uses the same steps. There the same bug gave too many wrong names in tables sorted by gene.

## The fix
A step that makes the fit worse is halved until it does not (`newton()` in `src/rowfix.py`). This is a standard safeguard. No limit or setting was changed.

## Check on the 16 spent tables, with a copy of the same data (made-up mistakes)
| Kind | Copy | Before: right / wrong | After: right / wrong |
|---|---|---|---|
| Names sorted in another way | exact | 56.2% / 0.0% | 100.0% / 0.0% |
| Names sorted in another way | rounded | 62.5% / 0.0% | 100.0% / 0.0% |
| Sorted by gene | exact | 88.2% / 3.7% | 88.2% / 0.2% |
| Sorted by gene | rounded | 88.2% / 3.6% | 88.2% / 0.2% |

The lowest table for names sorted in another way is now 99.9% right.

- **With a table of another lab nothing changed:** the same scores in 16 of 16 runs checked (4 tables, 4 kinds). The old practice table GSE50161 gave the same numbers in 12 kinds, checked with the first half of the fix.
- **Rows in random order:** still no names, also with a copy (4 tables).
- New check on made-up numbers: `tests/test_rowfix_exact_copy.py`. The old code fails it, the new code passes.

Sources: before, `output/rowfix_test3_2026-12-28.json`; after, `output/rowfix_copy_after_fix_2026-12-28.json`.

## Limits
- All tables here were already used. The fix needs fresh tables before it counts as tested.
- Only 16 of the 192 main runs of test 3 were repeated.
- With an exact copy, an exact match (as in CADE) is still simpler. rowfix also works when the copy is rounded, where CADE gave no repair in test 3.
