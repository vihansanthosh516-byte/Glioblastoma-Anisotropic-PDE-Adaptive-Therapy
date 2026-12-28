# rowfix, third fair test, against MuFu and CADE: DRAFT rules

**DRAFT. Not locked. No table is downloaded and nothing is run on real data.** Before the run, a final version is committed with the list of tables and the SHA-256 of the code. After that nothing changes.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why a third test.** rowfix was compared with MuFu and CADE only on the three practice tables it was built with (`paper/rowfix_vs_mufu_2026-12-28.md`, `paper/rowfix_vs_cade_2026-12-28.md`). Fresh tables are needed. **rowfix is not changed for this test** (`src/rowfix.py` as in commit 7fe434c, confidence 0.8, with the gene list).

**What was known when this was written.** The practice results of all methods, and both locked tests. In test 2 the lead was a tie when counted by gene. The code was tried on made-up numbers only (one random table), with a stand-in for CADE.

## Tables
16 test tables and 4 correct tables, 5 for each chip family (GPL570; GPL96 or GPL571; GPL10558; GPL6244). All unused series of the scan list with 12 to 150 samples were put in a random order (seed 20261228, `output/rowfix_test3_order_2026-12-28.tsv`). `src/rowfix_test3_pick.py get` takes them in that order. The first good one of a family is its correct table, so the correct tables are new too.

Entry check, before any repair method runs: file of 1 to 60 MB, at least 5,000 rows, no shared samples, and the names fit the usual level of the other tables of the family (class "fits" of the scan). A table that does not pass is replaced by the next one. This check favors tables that look like the others, for every method.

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
