# rowfix, eighth fair test: LOCKED rules (2026-12-31)

Locked by the commit that adds this file, before any repair method was run on the 28 test tables. Only file sizes, names, samples, the usual levels, the lab and study relations, near copies, and the entry check were looked at. **Not run yet.** After test 7 Vihan wrote: "until it passes keep fixing it".

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why.** Tests 4 to 7 failed, always on small tables. rowfix now chooses between several answers (`rowfix_choose_2026-12-31.md`). **This is the fifth test since test 3. If it passes, the four fails must be named next to it.** Testing again and again until a pass makes a lucky pass more likely. Against that: only new tables, more of them (28), two chips, and rules that are not easier.

## Tables
From **all** public GEO series of two chips, GPL570 and GPL10558, not only brain tumors (`src/rowfix_test8_tables.py`, list `output/rowfix_test8_tables_2026-12-31.tsv`). Random order, seed 8. By that order, for each chip: 15 library tables (correct tables), 8 practice tables, 14 test tables. Left out before that: series of earlier scans and tests, files under 1 or over 60 MB or with several chips, fewer than 12 or more than 150 samples, fewer than 20,000 names, shared samples, the same study or the same contact person as another table, and 9 that did not pass the entry check (that does not mean that their names are wrong). No sample has a near copy in another table of the same chip in this list (gene-centred correlation above 0.9). Near copies of tables from earlier tests were not looked for; shared samples were.
For each job 10 library tables are drawn. The "one table" is the first of them with nearly all names, so a lab at random. The library tables come from any tissue.

## Methods
rowfix with several tables (`repair_many`); rowfix now with one table; rowfix as in test 4 with the same one table; with one table and with the pool: window by window, one shift, MuFu (our copy); nothing.

## Parts and score
As in test 7: small tables of 1,000 rows (most varying, and by chance; 7 kinds, 1 draw) and whole tables (sorted by gene, slip, hidden, no mistake, random order). Score: share right minus share wrong, equal weight for each kind and table, 95% intervals by bootstrap over the tables.

## PASS needs all twelve (`judge` in `src/rowfix_test8.py`)
1. Small, most varying rows, five kinds: (a) above every rival (with one table or the pool), interval above 0 and lead at least 0.05; (b) above rowfix with one table, interval above 0; (c) above rowfix of test 4, interval above 0. **This is the strict form of tests 5 and 6 again,** not the easier one of test 7.
2. Same rows: at most 3% wrong names on average.
3. Small, rows by chance: the lower end of the interval against rowfix with one table and of test 4 is above -0.02 (as in test 6).
4. Whole tables: interval above 0 against (a) every rival, (b) rowfix with one table, (c) rowfix of test 4.
5. Controls: (a) small tables without a mistake, at most 1% wrong on average and 3% in each table; (b) whole tables without a mistake, at most 1% wrong in each table; (c) random order, at most 1% named in each run.
6. New: for each of the two chips the mean lead over rowfix with one table and of test 4 is above 0, on most varying rows and on whole tables.

There is no rule for an exact copy (rule 6 of test 6): that part has not changed since.

## What we expect
On 8 of the practice tables, 4 for each chip, all twelve rules hold (`output/rowfix_test8_practice_2026-12-31.json`): most varying rows 77.4% right and 1.6% wrong, against 42.2 and 1.3 with one table; sorted by gene 74.1 and 4.1. Nothing in rowfix was changed after we looked at them.

## What a PASS would not mean
Not that rowfix repairs every table, not that such mistakes are common, nothing about RNA sequencing or other chips. We make the mistakes ourselves and chose the limits. Part of the gain over rowfix with one table and of test 4 comes from more data; rules 1a and 4a are the fair ones, because the rivals get the same pool. The rivals are simple methods, our own copy and our own older versions. CADE is not in this test.

**One run only.** Finished parts are kept, so a stopped test can go on. No result is looked at before the end. A crash counts as "no names" and is reported. A fail is reported as a fail.

The lock is a commit on a computer in the cloud, not yet on GitHub. A copy with its date is in the project files.

## Code (SHA-256)
- `src/rowfix.py` `fa6e91fa3549717ae9a2b3df5e7ae452699a8a033e338eca2a26b737c19981f9`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_small.py` `3dfb20bbf8176cf9f7aa5696023e175c961270303f9b17d13658700fbb9c7e71`
- `src/rowfix_test4.py` `1a341d6e64ad0ad8618f5bb490da4f75b7561e19a0e3fa297868ee44a5eef915`
- `src/rowfix_test5.py` `410a8553541a62fac571890157c659e315e391b3039e0c710c6ab6dd2f5ca28c`
- `src/rowfix_test6.py` `6283b35a262b4a0fd0ce0d21ff4cef7cd793495d23f7875f0c9b87147b803296`
- `src/rowfix_test7.py` `bcff5cc95bf22ffcad6ef0a3f3ca52fa8a8b7e090bd624d9b819ee5add72a7d6`
- `src/rowfix_test8.py` `004e4b8ab155436c24599cef6d5464e11044db6986485c1cd2664a1db24b58c8`
- `src/rowfix_test8_tables.py` `fd45473c37b87a9c67b2edd05176bdbcb78245d9bc2fcb442ead4d72189333a8`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `output/rowfix_test8_tables_2026-12-31.tsv` `25075a396f62c82b8157af201b346a79fedaf03ae6de61fc99900df9119f8d39`
- `output/rowfix_test8_files_sha256_2026-12-31.txt` `5d7be990c7e4883adbeb05e63927ea455af81d3107e36a4b78b9e8a5ccae60be`
- old rowfix: `src/rowfix.py` of commit 3ff54e5
