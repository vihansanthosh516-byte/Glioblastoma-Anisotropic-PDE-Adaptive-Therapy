# rowfix, seventh fair test: LOCKED rules (2026-12-31)

Locked by the commit that adds this file, before any repair method was run on the 11 test tables. Only file sizes, names, samples, the usual levels, the lab and study relations, near copies of used data, and the entry check were looked at. **Not run yet.** Vihan said yes to one run on 2026-12-31.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why.** Tests 4, 5 and 6 failed. In 5 and 6 rowfix was not clearly better than its version of test 4 on small tables. Since then rowfix can use several correct tables at once (`rowfix_pool_2026-12-31.md`), which helped on used tables. **If this test passes, the three fails must be named next to it.**

## Tables
11 test tables, all of the chip GPL570 (`output/rowfix_test7_tables_2026-12-31.tsv`): every series that was left in the order drawn for test 3. Left out: 3 that hold near copies of samples of used tables (gene-centred correlation up to 0.98), 1 with shared samples or of the same study as another table, 1 that did not pass the entry check (that does not mean that its names are wrong).
Not fully independent: GSE51395 and GSE36782 come from a contact person of a used table and from the same one as each other; GSE318046 and GSE318047 come from one lab. So the 11 tables stand for 9 labs, and the intervals are a bit too narrow. Up to three samples of each table were in the scan of 212 studies, where no repair was scored.

**The correct tables are used tables of tests 4 to 6.** For each job 10 are drawn at random, never of the same study or contact person as the test table. The single correct table is the first of these 10 that holds all names. The rivals get the same pool.

## Methods
rowfix with the pool; rowfix now with one table; rowfix as in test 4 with the same one table; and each with one table and with the pool: window by window, one shift, MuFu (our copy); nothing.

## Parts and score
Small tables of 1,000 rows (most varying, and by chance; 7 kinds, 3 repeats) and whole tables (sorted by gene, slip, hidden, no mistake, random order). Score: share right minus share wrong, equal weight for each kind and table, 95% intervals by bootstrap over the tables. No exact copy this time: that part does not use the pool and is unchanged since test 6.

## PASS needs all eleven (`judge` in `src/rowfix_test7.py`)
1. (a) Small, most varying rows, five kinds: above every rival (with one table or the pool), interval above 0 and lead at least 0.05. (b) Small tables, mean of both kinds of rows: above rowfix with one table, interval above 0. (c) The same against rowfix of test 4.
2. Most varying rows: at most 3% wrong names on average.
3. The mean score is not below rowfix with one table or rowfix of test 4, for most varying rows and for rows by chance.
4. Whole tables: interval above 0 against (a) every rival, (b) rowfix with one table, (c) rowfix of test 4.
5. Controls for rowfix with the pool: (a) small tables without a mistake, at most 1% wrong on average and 3% in each table; (b) whole tables without a mistake, at most 1% wrong in each table; (c) random order, at most 1% named in each run.

## What is easier than in test 6
- Rules 1b and 1c use the mean of both kinds of rows, not the most varying rows alone. **This is the rule that broke in tests 5 and 6.** Reason: with only 11 tables, the old form would hold in about 65% of draws from the used tables even if the gain is real, and the new form in about 73% (before the 3 repeats, which should help a little). The old form is reported too.
- Rule 3 asks only for the mean, not for the lower end of an interval.
- The pool uses more data than rowfix of test 4 had. Rule 1c and 4c therefore compare the whole tool as it is now, not the method alone. Rule 1a and 4a are the fair ones: there the rivals get the same pool.

## What we expect
On 4 used tables of test 6 all eleven rules hold (`output/rowfix_test7_used_tables_2026-12-31.json`), small tables 80.2% right and 0.7% wrong against 62.6 and 1.6 with one table. But the method was built while looking at 3 of these 4 tables. Rule 1b can break by chance.

## What a PASS would not mean
Not that rowfix repairs every table, not that such mistakes are common, nothing about other chips, RNA sequencing or other diseases. We make the mistakes ourselves and chose the limits. The rivals are simple methods, our own copy and our own older versions. CADE is not in this test.

**One run only.** Finished parts are kept, so a stopped test can go on. No result is looked at before the end. A crash counts as "no names" and is reported. A fail is reported as a fail.

The lock is a commit on a computer in the cloud, not yet on GitHub. A copy with its date is in the project files.

## Code (SHA-256)
- `src/rowfix.py` `62362a979211b45c010f7f6f4185a04e4a0f0b4cb38cda77fd96f949af965b3f`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_small.py` `3dfb20bbf8176cf9f7aa5696023e175c961270303f9b17d13658700fbb9c7e71`
- `src/rowfix_test4.py` `1a341d6e64ad0ad8618f5bb490da4f75b7561e19a0e3fa297868ee44a5eef915`
- `src/rowfix_test5.py` `410a8553541a62fac571890157c659e315e391b3039e0c710c6ab6dd2f5ca28c`
- `src/rowfix_test6.py` `6283b35a262b4a0fd0ce0d21ff4cef7cd793495d23f7875f0c9b87147b803296`
- `src/rowfix_test7.py` `bcff5cc95bf22ffcad6ef0a3f3ca52fa8a8b7e090bd624d9b819ee5add72a7d6`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `output/rowfix_test7_tables_2026-12-31.tsv` `4fa4aee04401dcc79d0b6b76c7281bc24abc439e817e39120a62712db3b1111e`
- `output/rowfix_test7_files_sha256_2026-12-31.txt` `fa45368600e593dca58dbfa10d234d3bd99f62d44b84c5eb0ca3bb3d8d67234e`
- old rowfix: `src/rowfix.py` of commit 3ff54e5
