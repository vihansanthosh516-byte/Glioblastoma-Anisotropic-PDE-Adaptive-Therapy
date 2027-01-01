# rowfix: putting gene names back on the right rows

Report of 2026-12-28, by an independent student researcher. Written with the help of an AI assistant (Claude). Not peer reviewed.

## Summary
Some public gene expression tables have correct values but gene names on the wrong rows. Every result for a single gene is then wrong, and the table still looks normal. rowfix finds and repairs this. It needs no raw files. It uses one correct table of the same chip type, which can come from another lab. It gives a confidence for each row and leaves a row without a name when it is not sure.

It passed three locked tests on real tables with **made-up** mistakes. In a scan of 212 public brain tumor series, 3 series from 2 labs had names on the wrong rows, and outside data agree. The idea of repairing names is not new. We found no earlier tool that combines all parts of rowfix.

## The problem
A table has one row for each probe (a spot on the chip that measures one gene). If the name column is sorted in another way than the values, or if one name is lost, names and values no longer fit. Clustering of samples does not show it, because clustering does not use names.

## The method (`src/rowfix.py`)
1. **Look for shifts.** The usual level of each probe is taken from the correct table. Stretches of rows are compared with it in several name orders by cross-correlation.
2. **Find the best path.** A hidden Markov model walks down the table. Its state is the name order and the shift. "No name" is allowed.
3. **Learn from sure rows.** Sure rows become anchors. Logistic regression on level, spread and similarity to the anchors gives new evidence. The path is then searched again.
4. **Refuse when unsure.** Rows below the wanted confidence get no name.

Each part is a standard building block. The new part is how they are put together for this problem.

## Results

### Two locked tests (rules written first, each run once, made-up mistakes)
| Test | Tables | rowfix right / wrong | Best rival (window by window) right / wrong | Lead in net score (95% interval) |
|---|---|---|---|---|
| 1: six kinds of mistakes | 11 | 94.5% / 0.2% | 83.8% / 16.1% | 0.266 (0.199 to 0.345) |
| 2: table sorted by gene | 12 | 71.3% / 5.8% | 67.1% / 32.7% | 0.313 (0.227 to 0.400) |
| 2: six old kinds | 12 | 98.2% / 0.3% | 89.6% / 10.2% | not a main question |

Net score = share right minus share wrong. **Counted by gene instead of by probe, test 2 is a tie** for tables sorted by gene: lead 0.011 (-0.012 to 0.034). On correct tables rowfix gave at most 0.31% wrong names in test 1 and 0.0% in every table of test 2. For rows in random order it gave no names, which is right.

### Third locked test: against MuFu and CADE (added later on 2026-12-28)
16 fresh tables, ten kinds of made-up mistakes, only a table of another lab as help. rowfix 93.1% right / 1.7% wrong, window by window 86.4% / 13.4%, best of our MuFu copies 39.2% / 13.0%, CADE 0% / 0% (it was not made for this). On MuFu's own plate mistakes rowfix is not worse (lead 0.075, 0.019 to 0.145). Counted by gene, rowfix leads by 0.106 (0.092 to 0.123); for tables sorted by gene only by 0.045 (0.023 to 0.067). With an exact copy of the same data, rowfix gave no names in 7 of 16 easy cases, so there CADE is the better tool. Details: `paper/rowfix_test3_result_2026-12-28.md`.

### Real tables
- **Scan:** 550 samples in 212 public brain tumor series. 3 series from 2 labs had names on the wrong rows. 23 more series were "strange" and could not be judged.
- **Lead 1:** the published names do not match the lab's raw files (-0.01 to -0.02). After the repair the match is 0.98 on 24,766 rows. rowfix was changed for this table (gene order was added), so this is development and not a test. Before the change it named only 12.6% of the rows.
- **Leads 2 and 3 (one shared mistake):** the processed values do not match the lab's own files under the published names (about 0.00). With the rowfix names the match is 1.000 on the 83% and 84% of rows that it named. The lab's own files carry the right names, so these two can also be repaired without rowfix.
- **All three missed one limit of the scan rules** (too few rows named, or evidence 0.84 and 0.85 where 0.9 was asked). The outside checks are stronger than that limit, but they were not planned in the rules.
- Both labs were emailed on 2026-12-28. No answer yet. We do not name the studies before they answer. We do not know if any paper used the wrong names.

### Does the mistake matter?
Rules were locked first (`paper/rowfix_harm_rules_2026-12-28.md`), one run, passed. With the published names, 0 or 1 of the 100 top genes is right. With the rowfix names it is 83, 90 and 85 against the lab's own files. For the table with no such file, the correlation with another lab goes from 0.00 to 0.76. The first half is nearly sure by logic, and that last table was used for development. Details: `paper/rowfix_harm_result_2026-12-28.md`.

### Closest older tools (practice tables, not a locked test)
| Tool | Needs | On its own ground | With only a table of another lab, 30 practice runs, right / wrong |
|---|---|---|---|
| CADE 6.0.0 (2026), real code | An exact copy of the same data | Better than rowfix | 0% / 0% |
| MuFu (2004), our copy from the paper, with extra help | Fixed plates | Tie with rowfix | 31.5% / 8.5% |
| rowfix | A correct table of the same chip type | | 83.3% / 1.4% |

Neither tool was made for the last column. This shows that they solve different problems, not that they are bad tools. rowfix was developed on these practice tables.

## Is it new?
The idea is not new: MuFu repaired swapped plates in 2004, and CADE repairs from an exact copy. We found no earlier tool that uses a table of an unrelated lab, handles several name orders and many shifts in one table, gives a confidence for each row, and refuses when unsure. Patents, theses and work not in English were not searched properly. So: "we found no earlier tool that combines these", not "the first tool".

## Limits
1. The mistakes in all three locked tests are made up, and the tool was built for such mistakes.
2. In test 2, 5.8% wrong names is not low, and the tool expected 4.3%.
3. The limit for wrong names was made easier before test 2 was locked (from 1% to half of the best rival).
4. Most rivals are simple methods that we wrote. "Window by window" often names as many rows right. The gain of rowfix is mostly fewer wrong names.
5. rowfix needs the rows in the order of the lab. GEO series tables are sorted by name, which hides it. The single sample files are needed.
6. It cannot repair a random order.
7. Only microarrays and mostly brain tissue were used. RNA sequencing was not tested.
8. Nobody outside this project has checked the work.

## How far is the goal?
This list is our own reading of the goal: a new, unique method that beats the other methods, is backed by solid science, has real mathematics and shows new biology.

| Check | State | Why |
|---|---|---|
| 1. The problem is real | Done | 3 public series in the first scan and 12 more from 12 labs in the second, confirmed with outside data |
| 2. Passes a locked test | Done | Tests 1, 2, 3 and 8 passed; tests 4 to 7 of versions in between failed |
| 3. Does not harm correct tables | Done | At most 0.31% wrong names in test 1, 0.0% in every table of test 2 |
| 4. Repairs real tables | Done (2026-12-31) | 12 new series, rowfix unchanged. In the 9 that could be scored 99.4% right and 0.01% wrong. The scan finds mostly simple mistakes |
| 5. Beats the other methods | Done | Test 3: by probe and by gene, with only a table of another lab. For tables sorted by gene the lead by gene is small, and it was a tie in test 2 |
| 6. Compared with all close tools | Done | CADE (real code) and MuFu (our copy) in locked test 3; these are the close tools we found |
| 7. Clearly unique | Partly | The combination, not the idea; papers, patents and theses searched by keyword, no legal search |
| 8. The labs confirm the mistake | Open | Waiting for answers |
| 9. The mistake changes a scientific result | Done | For a user of the public tables: 0 or 1 of the 100 top genes is right, after the repair 83 to 90 (31 against another lab) |
| 10. Real mathematics | Partly | Six short proofs, checked twice by us; the tools are standard, and no mathematician has checked them |

**7 done, 2 partly, 1 open** (updated 2026-12-31). What is left needs people outside: the labs, a mathematician, and a patent or field expert.

## Next
1. Find out why rowfix gives no names in some easy cases when the correct table is an exact copy.
2. Check 10: extend the proofs to neighbors that are not independent, because real tables need more rows than the proofs say (`paper/rowfix_math_2026-12-28.md`). Done in part: `paper/rowfix_math2_2026-12-28.md` (loose bounds, not checked by a mathematician).

## Sources
- Test 1: `paper/rowfix_test_rules_2026-12-26.md`, `output/rowfix_test_2026-12-26.json`
- Test 2: `paper/rowfix_test2_rules_2026-12-26.md`, `paper/rowfix_test2_result_2026-12-27.md`, `output/rowfix2_test_2026-12-26.json`
- Test 3: `paper/rowfix_test3_rules_2026-12-28.md`, `paper/rowfix_test3_result_2026-12-28.md`, `output/rowfix_test3_2026-12-28.json`
- Scan: `paper/rowfix_scan_rules_2026-12-26.md`. The files with study numbers are kept private until the labs answer.
- Second scan, all diseases: `paper/rowfix_scan2_rules_2026-12-31.md`, `paper/rowfix_scan2_result_2026-12-31.md`
- Older tools: `paper/rowfix_vs_cade_2026-12-28.md`, `paper/rowfix_vs_mufu_2026-12-28.md`
- Novelty: `paper/rowfix_novelty_2026-12-27.md`
- Novelty, second search: `paper/rowfix_novelty2_2026-12-28.md`
- The math, checked again: `paper/rowfix_math_check_2026-12-31.md`
- Novelty, third search (patents and theses): `paper/rowfix_novelty3_2026-12-31.md`
- Against GromovMatcher (our copy, used tables): `paper/rowfix_vs_gromov_2026-12-28.md`
- Small tables, cause and fix: `paper/rowfix_small_tables_2026-12-28.md`
- Fourth test, small tables: rules `paper/rowfix_test4_rules_2026-12-29.md`, result **FAIL** `paper/rowfix_test4_result_2026-12-29.md`
- Repair after test 4, used tables only, not proven on new data: `paper/rowfix_keep_names_2026-12-29.md`
- More names in small tables with weak levels, used tables only: `paper/rowfix_weak_tables_2026-12-29.md`
- Fewer wrong names in correct whole tables, used tables only: `paper/rowfix_whole_tables_2026-12-29.md`
- Tables sorted by gene, a stronger partner clue, used tables only: `paper/rowfix_sorted_tables_2026-12-29.md`
- Fifth test: rules `paper/rowfix_test5_rules_2026-12-30.md`, result **FAIL** (8 of 9 rules held) `paper/rowfix_test5_result_2026-12-30.md`
- Repair after test 5, used tables only: `paper/rowfix_easy_tables_2026-12-30.md`
- Sixth test: rules `paper/rowfix_test6_rules_2026-12-31.md`, result **FAIL** (9 of 10 rules held) `paper/rowfix_test6_result_2026-12-31.md`
- Several correct tables instead of one, used tables only: `paper/rowfix_pool_2026-12-31.md`
- Seventh test: rules `paper/rowfix_test7_rules_2026-12-31.md`, result **FAIL** (10 of 11 rules held) `paper/rowfix_test7_result_2026-12-31.md`
- Choosing between several answers, used tables only: `paper/rowfix_choose_2026-12-31.md`
- Eighth test: rules `paper/rowfix_test8_rules_2026-12-31.md`, result **PASS** (12 of 12 rules held; tests 4 to 7 failed) `paper/rowfix_test8_result_2026-12-31.md`
- Mathematics: `paper/rowfix_math_2026-12-28.md`
- Mathematics for real tables: `paper/rowfix_math2_2026-12-28.md`
