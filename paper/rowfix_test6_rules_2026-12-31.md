# rowfix, sixth fair test: LOCKED rules (2026-12-31)

Locked by the commit that adds this file, before any repair method was run on the 20 test tables. Only file sizes, names, samples, the usual levels, the lab and study relations, near copies of used data, and the entry check were looked at. **Not run yet.** Vihan said yes to one run on 2026-12-31.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why.** Test 5 failed: 8 of 9 rules held, but on small tables rowfix was not clearly better than its version of test 4. The causes were repaired on used tables (`rowfix_easy_tables_2026-12-30.md`). This is the third test of the version line that began after test 3; tests 4 and 5 failed. **If this one passes, the two fails must be named next to it.**

## Tables
20 test tables and 1 correct table, all of the chip GPL570 (`output/rowfix_test6_tables_2026-12-31.tsv`). They are the next ones in the random order drawn for test 3, with the same entry check. **The result will say something about this one chip type only.** The other chip types have at most 1 unused series left.
Left out: one table with shared samples, one that did not pass the entry check (that does not mean that its names are wrong), and GSE68029, because its samples are part of GSE68071 from test 5. No test table shares a sample with a used table, and none holds a near copy of used data (highest correlation between samples 0.992).
Not fully independent: GSE32374, GSE33331 and GSE46531 come from labs of used tables. Up to three samples of each table were in the scan of 212 studies, where no repair was scored.

## Parts, methods, score
As in test 5 (`paper/rowfix_test5_rules_2026-12-30.md`): small tables of 1,000 rows (most varying, and by chance), whole tables (sorted by gene, slip, hidden, no mistake, random order), and an exact copy for tables sorted by gene. Methods: rowfix now; rowfix as in test 4; window by window; one shift; MuFu, our copy; nothing. Score: share right minus share wrong, equal weight for each kind and table, 95% intervals by bootstrap over the tables.

## PASS needs all ten (`judge` in `src/rowfix_test6.py`)
1. Small, most varying rows, five kinds: (a) above every rival, interval above 0 and lead at least 0.05; (b) above rowfix of test 4, interval above 0.
2. Same rows: at most 3% wrong names on average.
3. Small, rows by chance: the lower end of the interval against rowfix of test 4 is above **-0.02** (as in test 4; it was 0.03 in test 5).
4. Whole tables: interval above 0 against (a) every rival and (b) rowfix of test 4.
5. Controls: (a) small tables without a mistake, at most 1% wrong on average and 3% in each table; (b) whole tables without a mistake, at most 1% wrong in each table; (c) random order, at most 1% named in each run.
6. New: whole tables sorted by gene with an exact copy: the lower end against rowfix of test 4 is above -0.02.

## What we expect
On the 16 used tables of test 5 all ten rules hold (`output/rowfix_test6_used_tables_2026-12-31.json`), but the repair was made on these tables. There: most varying rows 70.3% right and 1.2% wrong (version of test 4: 61.2 and 0.9). Wrong names are slightly higher there than in the version of test 4. The gain depends on a few hard tables, so rule 1b can break again.

## What a PASS would not mean
Not that rowfix repairs every table, not that such mistakes are common, nothing about other chips, RNA sequencing or other diseases. We make the mistakes ourselves and chose the limits. The rivals are simple methods, our own copy and our own older version.

**One run only.** Finished parts are kept, so a stopped test can go on. No result is looked at before the end. A crash counts as "no names" and is reported. A fail is reported as a fail.

The lock is a commit on a computer in the cloud, not yet on GitHub. A copy with its date is in the project files.

## Code (SHA-256)
- `src/rowfix.py` `0a7a90c0f6b51261d64033c16d81f804d45efa6f3b57be3c856271d228f2e5fc`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_small.py` `3dfb20bbf8176cf9f7aa5696023e175c961270303f9b17d13658700fbb9c7e71`
- `src/rowfix_test4.py` `1a341d6e64ad0ad8618f5bb490da4f75b7561e19a0e3fa297868ee44a5eef915`
- `src/rowfix_test5.py` `410a8553541a62fac571890157c659e315e391b3039e0c710c6ab6dd2f5ca28c`
- `src/rowfix_test6.py` `6283b35a262b4a0fd0ce0d21ff4cef7cd793495d23f7875f0c9b87147b803296`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `output/rowfix_test6_tables_2026-12-31.tsv` `b57b8706b52cd0a328579e6064e74348e7596915551592a4451516a5aa37b270`
- old rowfix: `src/rowfix.py` of commit 3ff54e5
