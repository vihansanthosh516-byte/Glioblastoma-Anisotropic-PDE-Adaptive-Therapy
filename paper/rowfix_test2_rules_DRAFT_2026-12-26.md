# rowfix, second fair test: DRAFT rules (not locked, nothing downloaded, nothing run)

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why a second test.** After the first test the tool got a new part: it can try orders by gene symbol. That part was made on one real damaged table, so it needs fresh tables.

**Tables** (`output/rowfix_test2_list_2026-12-26.tsv`, picked by chance with a fixed seed by `src/rowfix_test2_pick.py`): 12 test tables, 3 per chip type (GPL570, GPL96/GPL571, GPL10558, GPL6244), 12 to 150 samples each. Correct tables: GSE7696, GSE87823, GSE131837 as before, and GSE66463 for GPL6244. None was used to build or test the tool. Up to three samples of each were in the scan, and all fitted their names. After the download, a table that shares samples with another one is taken out before the lock.

**Mistakes.**
- *symbol* (new, the main question): the values are sorted by gene symbol, the names by probe name. The gene list used for the damage is not the one the tool gets: 1 in 10 probes gets another symbol, as gene lists change over the years. Probes with several genes count as "no gene" or as their first gene, by chance.
- *symbol, part of the names lost*: the same, and 10 to 59 names are missing.
- The six kinds of the first test, to see that the new part does no harm.
- Controls: no mistake, and random order.

**Methods.** The changed tool; the tool as in the first test (without gene symbols); one shift, window by window, sort by level, assignment, nothing. The simple methods also get the gene symbol orders, so the comparison is fair.

**Score.** Share of rows with the right name minus share with a wrong name (net), as before.

**PASS needs all of these:**
1. On the two symbol kinds, net above every other method, 95% interval over tables (bootstrap) above 0, and at least 0.05 above the best one.
2. On the two symbol kinds, at most 1% wrong names on average.
3. On the six old kinds, net not more than 0.02 below the tool of the first test.
4. No mistake: at most 1% wrong names in every table. Random order: at most 1% of the rows named in every table.

**Weak points known now.** We make the mistakes ourselves. The 1 in 10 changed symbols is a guess. Three tables per chip type is few. The tool gets a gene list from outside; without it this kind cannot be repaired. All tables are brain tumor studies.

**Before the lock:** build and try the test code on the old practice tables only, then freeze the code and these rules in one commit, then run once.
