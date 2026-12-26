# rowfix: rules for the one fair test (locked before the test was run, 2026-12-26)

**THE MISTAKES ARE MADE UP. The tables are real.** A pass shows that the tool repairs these kinds of mistakes. It does not show how common they are, or that it repairs every real mistake.

**Question.** An expression table has the right values, but its gene or probe names sit on the wrong rows. Can the tool put the names back without raw files, better than simple ways?

**Tool.** `src/rowfix.py`, frozen at the commit of this file. It gets the damaged table and one correct table from the same platform (another lab, often another tissue).
Standard building blocks: cross-correlation, hidden Markov model, logistic regression, matching through anchor rows. What we did not find in our search is their use to repair row names in expression tables.

**Practice.** GSE5281, GSE50161, GSE100935 (all GPL570) and one real damaged table. All choices were made there.

**Test tables (11, not used before by the tool; only size, value range, name overlap and sort order were looked at).**
- GPL570: GSE134783, GSE36245, GSE117070, GSE137905, GSE9489, GSE112825. Correct table: GSE7696.
- GPL96: GSE19027, GSE49355, GSE37200. Correct table: GSE87823.
- GPL10558 (Illumina, a new kind of chip for the tool): GSE164883, GSE112943. Correct table: GSE131837.

**Mistakes (`damage` in `src/rowfix_bench.py`, seeds from 9_200_000, one draw for each table and kind).**
| Kind | What happens |
|---|---|
| slip | 1 to 3 names lost at one place, all names below move up |
| drops | 10 to 59 names lost at many places |
| resort | names sorted in another way than the values, up to 79 names missing |
| part | one stretch of 5 to 30% of the table is turned within itself |
| hidden | like resort, and big pieces of the value rows changed places |
| drift | like hidden, and 1 in 100 single rows sits up to 150 rows away from its place |
| none | no mistake (control) |
| random | values in random order; the right answer is "no name" (control) |

**Other methods (our own code).** nothing (names as published); sort by level; linear assignment on level, spread and skew; one shift (the best of all orders and all single shifts, what a careful person does);
window by window (each 150 rows take their own best order and shift). They get the same name orders and the same correct table.
`rowfix, level only` is the tool after its first pass: a plain sequence alignment by level. It is reported and used only for the secondary question.
Graph matching (FAQ), optimal transport (fused Gromov-Wasserstein) and seeded matching use no order. They are too slow for whole tables, so they are only described, on 1,000 rows, with help.

**Score.** Net = share of rows with the right name minus share with a wrong name, averaged over the six repairable kinds. No name counts as 0. A crash of the tool counts as no names.

**PASS needs all five:**
1. Net of the tool above every other method, 95% interval over tables (bootstrap, 10,000 draws) above 0.
2. At least 0.05 above the best other method.
3. On average at most 1% wrong names in the six repairable kinds.
4. Clean tables: at most 1% wrong names in every table.
5. Random order: at most 1% of the rows named in every table.

**Secondary:** the full tool above `rowfix, level only`, interval above 0. If not, the second clue (partner genes) is not shown to help.

**Weak points known now.**
- We made the mistakes ourselves, and the tool was built for this kind of mistake. Real mistakes can be different.
- 11 tables and only 3 correct tables, so the interval is rough. 6 of 11 tables use the practice platform.
- In "part" and "slip" the original order is still a standard one, so one good re-sort or one shift can be nearly enough.
- The tool needs a correct table of the same platform and a name order that is at least partly known. It cannot repair a random order.
- The rivals are simple. No published tool for this problem was found, but the search was not complete.

One run. No change of the tool and no rerun on these tables afterwards.

## Result (one run, 88 damaged copies of 11 real tables, MADE-UP mistakes): PASS on all five rules, and on the secondary question
Source: `output/rowfix_test_2026-12-26.json` (rules locked in commit 1541ae5). No crash. Mean over tables and the six repairable kinds.

| Method | Right names | Wrong names | Net | Tool higher by (95% interval over tables) |
|---|---|---|---|---|
| **rowfix** | 94.5% | 0.2% | 0.943 | |
| rowfix, level only (first pass) | 77.8% | 0.4% | 0.773 | 0.169 (0.089 to 0.260) |
| window by window (best other method) | 83.8% | 16.1% | 0.677 | 0.266 (0.199 to 0.345) |
| one shift | 37.0% | 54.9% | -0.179 | 1.122 (1.057 to 1.182) |
| nothing | 19.3% | 80.7% | -0.613 | 1.556 (1.502 to 1.606) |
| sort by level, assignment | 0.0% | 100.0% | -1.0 | 1.942 (1.904 to 1.972) |

- The net of the tool was the highest in each of the 11 tables, also on the Illumina chip.
- Clean tables: at most 0.31% wrong names (GSE49355), 0.00% in the other ten. Random order: no row named in any table.
- By kind, right names: slip, drops, resort and part 97%, hidden 96%, drift 84%.

**Weak points**
- **Drift is the hardest kind** (84% right, 1% wrong), and the real case we know looks like that kind.
- **It leaves rows without a name.** In GSE37200 it named only 84% of the rows even though nothing was wrong; in GSE112943 93%.
- On "part", one single re-sort was better than the tool (100% against 97% right), because those tables were in a standard order.
- On clean or lightly damaged tables, window by window sometimes gave slightly more right names (GSE19027, GSE49355, GSE112943), with more wrong ones.
- Net counts a wrong name as badly as a right name counts well. Compared by right names only, the lead is 94.5% against 83.8%.
- We made the mistakes, the rivals are our own simple versions, and only 3 correct tables were used.
- Matching without order (graph matching, optimal transport) got 0 to 5% on 1,000 rows. These were short trials with one setting each, not tuned.
- Parts are standard. No published tool for this problem was found in a limited search, so "new" is not proven.
