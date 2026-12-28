# rowfix, third fair test, against MuFu and CADE: LOCKED rules

Locked by the commit that adds this file, before any repair method was run on the 16 test tables. Only file sizes, names, shared samples and the entry check below were looked at. The draft is `paper/rowfix_test3_rules_DRAFT_2026-12-28.md`. The questions, limits and methods are the same as in the draft.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why a third test.** rowfix was compared with MuFu and CADE only on the three practice tables it was built with (`paper/rowfix_vs_mufu_2026-12-28.md`, `paper/rowfix_vs_cade_2026-12-28.md`). Fresh tables are needed. **rowfix is not changed for this test** (`src/rowfix.py` as in commit 7fe434c, confidence 0.8, with the gene list).

**What was known when this was written.** The practice results of all methods, and both locked tests. In test 2 the lead was a tie when counted by gene. The code was tried on one made-up table and on the old practice table GSE50161 (12 kinds). There it gave the same numbers as the saved practice files for rowfix, window by window and the generous MuFu, and the real CADE code ran.

## Tables
16 test tables and 4 correct tables, 5 for each chip family (GPL570; GPL96 or GPL571; GPL10558; GPL6244). All unused series of the scan list with 12 to 150 samples were put in a random order (seed 20261228, `output/rowfix_test3_order_2026-12-28.tsv`). `src/rowfix_test3_pick.py get` takes them in that order. The first good one of a family is its correct table, so the correct tables are new too.

Entry check, before any repair method runs: file of 1 to 60 MB, at least 5,000 rows, no shared samples, and the names fit the usual level of the other tables of the family (class "fits" of the scan). A table that does not pass is replaced by the next one. This check favors tables that look like the others, for every method.

**The tables** (`output/rowfix_test3_tables_2026-12-28.tsv`; correct table first): GPL570 GSE44971, then GSE62802, GSE18015, GSE45117, GSE32876; GPL96/GPL571 GSE202221, then GSE49416, GSE57091, GSE13267, GSE63037; GPL10558 GSE214832, then GSE62153, GSE159000, GSE84707, GSE249289; GPL6244 GSE108998, then GSE82139, GSE42669, GSE100534, GSE58400. One file was under 1 MB and two tables did not pass the entry check, so the next ones were taken. Not passing the check does not mean that the names of a table are wrong.

## Mistakes (one run for each table and kind, seeds 9500000 and up, 192 runs)
- Eight kinds of test 2: symbol, symbol lost, slip, drops, resort, part, hidden, drift.
- Two kinds that MuFu was made for: plates swapped and turned, plate skipped.
- Controls: no mistake, and random order.

## Methods
- **rowfix**.
- **MuFu, our copy** (the original program was not found), in four versions: as in the paper; with a generous rule; with all name orders that rowfix knows; and the same with mean values of 4 groups of samples in place of single arrays. The last two are more help than the paper gives.
- **CADE 6.0.0, real code**, with the table of the other lab cut to the same probes and the same number of samples.
- Simple ones: window by window (the best rival so far), one shift, nothing. The first two also get the gene orders.

## Score
Share of rows with the right name minus share with a wrong name (net). No name counts as neither. Each kind and each table has the same weight. 95% intervals by bootstrap over the 16 tables.

## PASS needs all of these (`src/rowfix_judge3.py`)
1. **All ten kinds together:** rowfix is above every rival with the interval above 0, and at least 0.05 above the best rival.
2. **MuFu's own ground** (two plate kinds, moved rows only): rowfix is not worse than the best MuFu version. The lower end of the interval is above -0.05. The best version is chosen on the test itself, which helps MuFu.
3. **Controls:** no mistake, at most 1% wrong names in every table; random order, at most 1% named in every table.

## Second question, with its own yes or no, always reported next to the first
**Counted by gene** (a probe of the same gene counts as right), is rowfix above every rival with the interval above 0? Asked for all ten kinds, and for the two symbol kinds alone, where test 2 was a tie. We do not expect a clear yes for the symbol kinds.

## CADE's own ground: shown, no pass rule
For the kinds symbol and resort, CADE and rowfix also get a copy of the same data, cut to the same rows: exact, and rounded to 2 decimals. We expect CADE to be right on 100% with the exact copy and rowfix to be worse. If so, the report says: with an exact copy, use CADE.

## What a PASS would and would not mean
- It would mean: on fresh tables with made-up mistakes, with only a table of another lab, rowfix repairs more than these tools, and it is not worse than our copy of MuFu on plates.
- It would **not** mean "rowfix beats CADE" without the sentence that CADE was not made for a table of another lab. CADE should score near 0 on question 1 by design, so its part of rule 1 is nearly sure.
- It would not mean that rowfix beats the original MuFu program.
- It says nothing about how often such mistakes happen, or about RNA sequencing.

## Weak points known now
We make the mistakes ourselves, and rowfix was built for the eight older kinds. Eight of ten kinds are outside MuFu's purpose. Four tables per chip family is few. The limits 0.05 are our choice. The 1 in 10 changed gene symbols is a guess. All tables are brain tumor studies. Up to three samples of each table were in the scan of 212 studies, where no repair was scored.

**One run only.** Runs that are finished are kept, so a stopped test can go on. No result is looked at before the end. A crash of rowfix counts as "no names" and is reported. A fail is reported as a fail.

## Code (SHA-256)
- `src/rowfix.py` `19f2de6610e69f581c3134bd31e40e11ce0701bf7e7438842c1f1a9154315478`
- `src/rowfix_bench.py` `b8dab7245458acdf0a0d01cd529f05ed33820d0b779cc15ed398898752191018`
- `src/rowfix_bench2.py` `8789be9e0683c1ee57a0063fdd5c1f2de0079ca0ebca8cfb62984b604b59f85e`
- `src/rowfix_bench3.py` `dd486062a8d48f010d756efea01392154bb0e9105e42465c9e3be9e9b76f3a15`
- `src/rowfix_vs_mufu.py` `43e05ac5b4afa7b3af209a4a3551685d9a6905e536834f728c50f3daa6bb74ab`
- `src/rowfix_vs_cade.R` `f0adeaa31173781eae300f33c5ff5f1af4e947a03847e4fe74d140abd4b70738`
- `src/rowfix_judge3.py` `f46ee95849ecd0aed9549b6ebd16b78e302e5cfe68b5224e093eedae432debb6`
- CADE: `cade_6.0.0.zip` from Zenodo 23662041, MD5 `23decf86024f3a69d80daca9df7db762`
