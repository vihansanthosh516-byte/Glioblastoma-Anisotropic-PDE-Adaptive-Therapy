# rowfix, second fair test: LOCKED rules

Locked by the commit that adds this file, before any method was run on the 12 test tables. Only sizes, names, value ranges and shared samples of these tables were looked at. The draft of these rules is `paper/rowfix_test2_rules_DRAFT_2026-12-26.md`.

**THE MISTAKES ARE MADE UP. The tables are real.**

**Why a second test.** After the first test the tool got a new part: it can repair tables whose values are sorted by gene symbol while the names are sorted by probe name. That part was made on one real damaged table and on the three practice tables, so it needs fresh tables.

**What is new in the tool since the first test** (`src/rowfix.py`, used only when a gene list is given with `symbol=`):
1. Two orders by gene symbol (`by_symbol`).
2. Probes without a gene form one big block. Inside big blocks the tool expects more small moves (`big_blocks`).
3. A last check of each single row (`alone`). A changed gene list moves single rows while all their neighbours stay right. The tool learns the share of such strangers from the table itself and lowers the confidence of rows whose own values do not fit.

**Tables** (`output/rowfix_test2_list_2026-12-26.tsv`, picked by chance with a fixed seed): GPL570 GSE15209, GSE55541, GSE34771; GPL96/GPL571 GSE26344, GSE37120, GSE24072; GPL10558 GSE60818, GSE81465, GSE300765; GPL6244 GSE140746, GSE29494, GSE74462. No two of them share samples, so all 12 stay. Correct tables: GSE7696, GSE87823, GSE131837, GSE66463. Up to three samples of each test table were in the scan of 212 studies, and all fitted their names.

**Mistakes** (`src/rowfix_bench2.py`, seeds 9400000 and up, one run per table and kind, 120 runs).
- *symbol*: values sorted by gene symbol, names sorted by probe name. 1 in 10 probes gets the symbol of another probe, as gene lists change over the years. Probes with several genes count as "no gene" or as their first gene, by chance. The tool does not know which.
- *symbol lost*: the same, and 10 to 59 names are missing.
- The six old kinds of the first test (slip, drops, resort, part, hidden, drift).
- Controls: no mistake (*none*), and *random* order.

**Methods.** rowfix (names with a confidence of 0.8 or more). Rivals: the tool of the first test (no gene list, confidence 0.95), window by window, one shift, sort by level, assignment, nothing. Window by window and one shift also get the gene symbol orders. "rowfix, level only" and "rowfix, very sure" (0.95) are parts of our tool and are only shown.

**Score.** Share of rows with the right name minus share of rows with a wrong name (net). No name counts as neither.

**PASS needs all of these** (`src/rowfix_judge2.py`):
1. On the two symbol kinds, net is above every rival with a 95% interval over tables (bootstrap) above 0, and at least 0.05 above the best rival.
2. On the two symbol kinds, the share of wrong names is at most half of that of the best rival.
3. On the six old kinds, net is not more than 0.02 below the tool of the first test.
4. No mistake: at most 1% wrong names in every table. Random order: at most 1% of the rows named in every table.

**Changed since the draft, and why.** The draft asked for at most 1% wrong names on the symbol kinds. Practice showed that this cannot be reached with useful naming: when 1 in 10 rows is a stranger, its own values are often not enough to prove it. So rule 2 now compares with the best rival, and the confidence limit is 0.8 in place of 0.95. This is an easier rule than in the draft. The made-up mistakes were not made easier. The share of wrong names will always be reported next to the result.

**Shown, but not part of PASS:** the same score by gene (a probe name of the same gene counts as right), the share of wrong names that the tool itself expects, and "very sure" names.

**Weak points known now.** We make the mistakes ourselves. The 1 in 10 changed symbols is a guess. Three tables per chip type is few. The tool needs a gene list from outside. In practice the tool expected fewer wrong names than there were, so its confidence is too high for this kind. All tables are brain tumor studies.

**One run only.** After the run nothing is changed and run again on these tables. A fail is reported as a fail.
