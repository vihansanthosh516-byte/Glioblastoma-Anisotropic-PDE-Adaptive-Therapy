# rowfix, fifth fair test: LOCKED rules (2026-12-30)

Locked by the commit that adds this file, before any repair method was run on the 16 test tables. Only file sizes, names, shared samples, the usual levels, the lab and study relations, and the entry check were looked at. **Not run yet.** Vihan said yes to one run on 2026-12-30.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why.** Test 4 failed: rowfix gave wrong names in some correct small tables. After that it was changed four times, always on used tables: `rowfix_keep_names_2026-12-29.md`, `rowfix_weak_tables_2026-12-29.md`, `rowfix_whole_tables_2026-12-29.md`, `rowfix_sorted_tables_2026-12-29.md`. This test asks if the result holds on fresh ones.

## Tables
16 test tables and 2 correct tables (`output/rowfix_test5_tables_2026-12-30.tsv`): 10 GPL570 and 6 GPL10558. They are the next ones in the random order drawn for test 3, with the same entry check. **The chip families GPL96 and GPL6244 have no unused series left, so this test says nothing new about them.**
Left out: one file outside 1 to 60 MB, two that did not pass the entry check (that does not mean that their names are wrong), and GSE118790 and GSE118792, because they belong to the same study as GSE118791, which was used to improve rowfix. This last rule was made after the first download and before any repair.
Not fully independent: three test tables (GSE53800, GSE74571, GSE60706) come from one hospital, and GSE279426 comes from the lab of a used table (GSE104291). Up to three samples of each table were in the scan of 212 studies, where no repair was scored.

## Part 1: small tables of 1,000 rows
As in test 4: the 1,000 rows that vary most (**main**) and 1,000 by chance; five kinds of mistakes, plus no mistake and random order; 3 repeats. The correct table is whole, with its rows in random order.

## Part 2: whole tables
Sorted by gene, slip, hidden; plus no mistake and random order. The correct table comes from another lab. For "sorted by gene" also with an exact copy of the same data.

## Methods
rowfix now; rowfix as in test 4; window by window; one shift; MuFu, our copy, in its most generous version; nothing. CADE and GromovMatcher are left out: CADE needs an exact copy, and our copy of GromovMatcher got at most 2.5% right on used tables (`paper/rowfix_vs_gromov_2026-12-28.md`).

## Score
Share right minus share wrong (net). Equal weight for each kind and table. 95% intervals by bootstrap over the 16 tables.

## PASS needs all nine (`judge` in `src/rowfix_test5.py`)
1. Small, most varying rows, five kinds: (a) above every rival, interval above 0 and lead at least 0.05; (b) above rowfix of test 4, interval above 0.
2. Same rows: at most 3% wrong names on average.
3. Small, rows by chance: the lower end of the interval against rowfix of test 4 is above -0.03.
4. Whole tables (sorted by gene, slip, hidden): interval above 0 against (a) every rival and (b) rowfix of test 4.
5. Controls: (a) small tables without a mistake, at most 1% wrong on average and 3% in each table; (b) whole tables without a mistake, at most 1% wrong in each table; (c) random order, at most 1% named in each run.

**Rule 3 is looser than in test 4 (0.02 there).** On the used tables the lower end was -0.020. The changes give up some right names to avoid wrong ones, and we accept a loss of up to 3 points for that. The limit was changed before any result on the new tables.

## Always reported
Tables that stay silent (less than 10% of the most varying rows get a name), crashes, wrong genes in sorted tables, and the exact copy.

## What we expect
On the 16 used tables of test 4 all nine rules hold (`output/rowfix_test5_used_tables_2026-12-30.json`), but rowfix was improved on exactly these tables, so fresh ones may be worse. There: most varying rows 64.8% right and 0.8% wrong (before 57.8 and 1.1); whole tables 89.8 and 1.7 (before 87.8 and 2.4). With an exact copy of a sorted table rowfix is now 3.3 points **worse** than before.

## What a PASS would not mean
Not that rowfix repairs every table, not that such mistakes are common, nothing about RNA sequencing, other chips or other diseases. We make the mistakes ourselves and chose the limits.

**One run only.** Finished parts are kept, so a stopped test can go on. No result is looked at before the end. A crash counts as "no names" and is reported. A fail is reported as a fail.

The lock is a commit on a computer in the cloud, not yet on GitHub. A copy with its date is in the project files.

## Code (SHA-256)
- `src/rowfix.py` `9904e0eed25cd112467e345786e90126ac28811e78bd4aff6086d5ae8416c35b`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_small.py` `3dfb20bbf8176cf9f7aa5696023e175c961270303f9b17d13658700fbb9c7e71`
- `src/rowfix_test4.py` `1a341d6e64ad0ad8618f5bb490da4f75b7561e19a0e3fa297868ee44a5eef915`
- `src/rowfix_test5.py` `410a8553541a62fac571890157c659e315e391b3039e0c710c6ab6dd2f5ca28c`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `output/rowfix_test5_tables_2026-12-30.tsv` `17f98706b1813a1816d787e77cbdfee40e4ef565be241c48f841baa6236478e6`
- old rowfix: `src/rowfix.py` of commit 3ff54e5
