# rowfix, locked test 3, against MuFu and CADE: PASS (run once, 2026-12-28)

Rules: `paper/rowfix_test3_rules_2026-12-28.md` (commit 6534472, before the run; all code hashes checked after it). Numbers: `output/rowfix_test3_2026-12-28.json`, judged by `src/rowfix_judge3.py`.
16 fresh brain tumor tables, 4 new correct tables, **made-up mistakes**, 192 runs, no crash. rowfix was not changed. Every method got only the table of another lab.

## Main question: all ten kinds of mistakes
| Method | Right | Wrong | rowfix higher in net score (95% interval) |
|---|---|---|---|
| **rowfix** | **93.1%** | **1.7%** | |
| Window by window (simple, best rival) | 86.4% | 13.4% | 0.183 (0.167 to 0.203) |
| MuFu copy, most helped version by net score (all name orders) | 39.2% | 13.0% | 0.652 (0.601 to 0.707) |
| MuFu copy, as in the paper | 25.9% | 15.3% | 0.807 (0.778 to 0.835) |
| CADE 6.0.0 | 0% | 0% | 0.914 (0.905 to 0.922), **not what CADE was made for** |

rowfix is higher in 16 of 16 tables against every rival.

## The other rules
- **MuFu's own ground** (plates, moved rows only): rowfix 99.8% right and 0.0% wrong, best MuFu copy 93.9% and 1.6%. Lead 0.075 (0.019 to 0.145). The rule asked only for "not worse".
- **Correct tables:** 0.0% wrong names in every table. **Random order:** no row named in any table.

## Second question: counted by gene: yes
- All ten kinds: rowfix 95.0% right and 1.1% wrong, window by window 90.9% and 7.6%. Lead 0.106 (0.092 to 0.123).
- Tables sorted by gene only: lead 0.045 (0.023 to 0.067), in 13 of 16 tables. **This is small, and it was a tie in test 2** (0.011, -0.012 to 0.034). rowfix has fewer right names here (81.4% against 85.1%) and fewer wrong ones (4.8% against 12.9%).

## CADE's own ground: a copy of the same data (2 kinds, 16 tables, no pass rule)
| Copy | CADE right / wrong | rowfix right / wrong |
|---|---|---|
| Exact | 56.3% / 0.0% | 72.2% / 1.8% |
| Rounded to 2 decimals | 0.0% / 0.0% | 75.3% / 1.8% |

**Do not read the first line as a win over CADE.** CADE was 100% right in 9 of 16 tables and refused the other 7 because some rows were equal. In 4 of these 7 we caused that: our cleaning step (log scale, values under 1 set to 1) made rows equal. With the original values CADE is 100% right in those 4 too (checked after the test, not part of it). So a fair number for CADE is 13 of 16 tables. In the last 3 tables the lab's own values hold 557 equal rows. We had expected CADE to reach 100% and it did not.

**A weakness of rowfix found here:** with an exact copy and names that are only sorted in another way, rowfix gave no names at all in 7 of 16 tables (6 of 16 with the rounded copy). That is an easy case. We do not know why yet. So with an exact copy, use CADE or an exact match.

## Limits
1. The mistakes are made up, and rowfix was built for eight of the ten kinds. Eight of ten are outside MuFu's purpose.
2. MuFu is our copy. The original program was not found. Do not write "rowfix beats MuFu" without this.
3. CADE cannot use a table of another lab, so its 0% was nearly sure before the test.
4. The closest rival is still a simple method: window by window. The gain is fewer wrong names more than more right ones.
5. Tables sorted by gene stay the weak kind: about 72% right and 7% wrong by probe.
6. rowfix is too sure of itself: over the ten kinds it expected 0.9% wrong names, there were 1.7%.
7. All 16 tables passed an entry check, so they look like the other tables of their chip. All are brain tumor microarrays.
8. Correction to the rules file: it says one file was under 1 MB. More than one was skipped for its size: the last GPL96/GPL571 table was number 10 in the random order. The order was followed as locked.
