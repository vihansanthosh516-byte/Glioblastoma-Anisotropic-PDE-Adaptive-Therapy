# rowfix against GromovMatcher (2026-12-28)

**Short answer.** GromovMatcher matches signals of two studies with different people, by how the signals go up and down together. Without its two extra clues (mass and time, which genes do not have) it cannot name genes between labs: at most 2.5% right in any run. rowfix was far better when there was a row order to use. **But rowfix gave almost no names in 4 of 7 small tables made of the most varying genes.**

This is not a locked test. The tables were used before, the mistakes are made up, and GromovMatcher is **our own copy written from its paper** (arXiv 2306.03218). We did not run the authors' program.

## Setup
- 7 tables with a reference from another lab: 3 practice tables of rowfix and 4 tables of locked test 3 (already used).
- Only 1,000 rows of each, because the method compares every pair of rows with every other pair. Two choices of rows: by chance, and the rows that vary most. 14 runs for each kind of mistake.
- Both tools got the same 1,000 rows of the table and of the reference.
- Help for GromovMatcher, in place of mass and time: only names with a similar usual level, only names within 100 rows in a known order, or both. Settings are those of the paper (rho 0.05, eps 0.005).

## Result (mean of 14 runs, right / wrong, % of rows)
| Tool | A few names lost | Names sorted in another way | Random order |
|---|---|---|---|
| rowfix | **68.6 / 0.5** | **67.5 / 0.3** | 0.0 / 0.0 |
| Window by window (simple) | 73.0 / 17.2 | 17.1 / 77.1 | 0.1 / 89.9 |
| GromovMatcher, plain | 0.1 / 38.2 | 0.1 / 38.2 | 0.1 / 38.2 |
| GromovMatcher, level | 0.2 / 43.5 | 0.2 / 43.5 | 0.2 / 43.5 |
| GromovMatcher, order | 0.3 / 44.7 | 0.2 / 44.8 | no order to use |
| GromovMatcher, level and order | 0.6 / 45.6 | 0.6 / 45.9 | no order to use |

Rows by chance: rowfix 95.2 / 0.7 and 96.0 / 0.5. Most varying rows: only 42.0 / 0.3 and 38.9 / 0.2.

## Is our copy right?
`output/rowfix_vs_gromov_easy_2026-12-28.json`, one table (GSE5281):
- A copy of the same data: 100% right in all 4 runs.
- Two halves of the samples, with a made-up mass that leaves about 10 names per row: 51% to 67% right.
- The same without the mass: 2% to 8% right. So the mass does most of the work, even inside one lab. A smaller eps (0.002) gave 6% to 8% instead of 2% to 3%, but far more wrong names (47% to 56%).
- **Why it fails between labs:** we gave its measure all other 999 true names. Even then the right name came out best for only 0.1% to 5.8% of the rows. The clue is too weak for single genes; it is not just a bad search.

## Weak points
- The numbers in this note are from rowfix before the fix for small tables (`rowfix_small_tables_2026-12-28.md`). The comparison was not run again after it.
- **rowfix refused almost all names in 4 of 7 tables of the most varying rows** (GSE5281, GSE100935, GSE45117, GSE62153). It gave no wrong names there. On lost names the simple window tool named more rows right than rowfix (73.0% against 68.6%), with 34 times more wrong ones. rowfix was made for whole tables; it was not tuned for 1,000 chosen rows.
- Our copy may differ from the real program. It cuts distances into 24 steps and stops after 40 rounds.
- With more rows GromovMatcher has more to work with. We did not test more than 1,000.
- In random order GromovMatcher names 0.1% to 0.2% right, about what guessing gives (0.1%). rowfix names nothing there, as it should.
- 3 of the 7 tables were used to build rowfix. This helps rowfix.

## What we may say
"A copy of GromovMatcher without mass and time could not repair gene names between labs in our test." We may not say that rowfix is better than GromovMatcher at its own job.

Code: `src/rowfix_vs_gromov.py`. Numbers: `output/rowfix_vs_gromov_test_2026-12-28.json`.
