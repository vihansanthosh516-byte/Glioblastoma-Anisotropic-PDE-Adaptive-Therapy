# rowfix, fourth fair test: LOCKED rules (2026-12-29)

Locked by the commit that adds this file, before any repair method was run on the 16 test tables. Only file sizes, names, shared samples, the usual levels and the entry check were looked at. **Not run yet.**

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why.** After test 3 rowfix was changed three times: smaller fitting steps (`rowfix_fix_exact_copy_2026-12-28.md`), learning how well the levels agree, and ranking levels only among the genes of a small table (`rowfix_small_tables_2026-12-28.md`). All of this was made on used tables. This test asks if it holds on fresh ones.

## Tables
16 test tables and 4 correct tables (`output/rowfix_test4_tables_2026-12-29.tsv`): 6 GPL570, 2 GPL96/GPL571, 6 GPL10558, 2 GPL6244. They are the next ones in the random order that was drawn for test 3 (`output/rowfix_test4_order_2026-12-29.tsv`), with the same entry check. Left out: two files outside 1 to 60 MB, one table with shared samples, two that did not pass the entry check. That does not mean that their names are wrong. No table was used before to build or test rowfix; up to three samples of each were in the scan of 212 studies, where no repair was scored.

## Part 1: small tables of 1,000 rows
- Rows: the 1,000 that vary most in the lab's own table (**main**), and 1,000 by chance.
- The correct table of the other lab is whole, with its rows in random order.
- Five kinds of mistakes: slip; slips on both sides; names sorted another way with 0 to 8 lost; the same with up to 79 lost; moved block. Controls: no mistake, random order. 3 repeats each.
- Methods: rowfix now; rowfix as in test 3; window by window; one shift; MuFu, our copy, in its most generous version (plates of 384 and 96 do not fit such tables, so this is not its own ground); nothing. CADE needs an exact copy and is left out. GromovMatcher is left out: our copy got at most 2.5% right on used tables and takes hours.

## Part 2: whole tables
- rowfix now against rowfix as in test 3, with a table of another lab: symbol, slip, hidden, random.
- With an exact copy of the same data: symbol, resort.

## Score
Share right minus share wrong (net). Equal weight for each kind and table. 95% intervals by bootstrap over the 16 tables.

## PASS needs all of these (`judge` in `src/rowfix_test4.py`)
1. Most varying rows, five kinds: rowfix is above every rival, also above the old rowfix, with the interval above 0, and at least 0.05 above the best rival.
2. Same rows: at most 3% wrong names on average.
3. Rows by chance: the lower end of the interval against the old rowfix is above -0.02.
4. Whole tables (symbol, slip, hidden): the lower end against the old rowfix is above -0.005.
5. Controls: no mistake, at most 1% wrong on average and 3% in each table; random order, at most 1% named in each run.

## Second question, reported next to the first
With an exact copy: is rowfix now clearly above the old one, and at least 90% right?

## Always reported
How many of the 16 tables stay silent (less than 10% of the most varying rows get a name), and crashes.

## What we expect
On the 7 used tables rowfix got 56.5% right and 0.7% wrong on the most varying rows, and one table stayed silent (`output/rowfix_test4_used_tables_2026-12-29.json`). Fresh tables may be worse. 6 of the 16 tables have only 12 samples, which makes the partner genes weak.

## What a PASS would not mean
Not that rowfix repairs every small table, not that such mistakes are common, nothing about RNA sequencing. The limits were chosen by us. All tables are brain tumor studies. We make the mistakes ourselves.

**One run only.** Finished parts are kept, so a stopped test can go on. No result is looked at before the end. A crash counts as "no names" and is reported. A fail is reported as a fail.

The lock is a commit on a computer in the cloud, not yet on GitHub. A copy with its date is in the project files.

## Code (SHA-256)
- `src/rowfix.py` `6091093891de96679ce53fa2397a6821cfec768a476d432673703b22a1ea50b8`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_small.py` `3dfb20bbf8176cf9f7aa5696023e175c961270303f9b17d13658700fbb9c7e71`
- `src/rowfix_test4.py` `1a341d6e64ad0ad8618f5bb490da4f75b7561e19a0e3fa297868ee44a5eef915`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `output/rowfix_test4_tables_2026-12-29.tsv` `65429ef59061305ab5df8d7408b461c85a8693fd3a53b66bee6a8640f4e1936f`
- old rowfix: `src/rowfix.py` of commit d310d77
