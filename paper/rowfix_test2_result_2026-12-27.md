# rowfix, locked test 2: PASS (run once, 2026-12-27)

Rules: `paper/rowfix_test2_rules_2026-12-26.md` (commit f9d1172, before the run).
Numbers: `output/rowfix2_test_2026-12-26.json`, judged by `src/rowfix_judge2.py test`.
12 brain tumor tables not used before, 10 kinds of made-up mistakes, 120 runs.
The first start was stopped (low battery) before it ended. No results were looked at. The same code was started again.

| Kind | Method | Right | Wrong | Net |
|---|---|---|---|---|
| Sorted by gene | rowfix | 71.3% | 5.8% | 0.656 |
| Sorted by gene | rowfix, very sure | 42.8% | 1.9% | 0.409 |
| Sorted by gene | window by window (best rival) | 67.1% | 32.7% | 0.343 |
| Sorted by gene | rowfix of test 1 | 1.0% | 0.4% | 0.005 |
| Six old kinds | rowfix | 98.2% | 0.3% | 0.979 |
| Six old kinds | window by window | 89.6% | 10.2% | 0.795 |

Sorted by gene, rowfix is above window by window by 0.313 net (95% interval 0.227 to 0.400), in 12 of 12 tables.
All rules passed. Clean tables: 0.0% wrong names. Random order: 0.0% named.

## Limits
- The mistakes are made up. The rivals are simple methods that we wrote, not published tools for this problem.
- Counted by gene and not by probe, the lead over window by window is only 0.011 (interval -0.012 to 0.034). That is a tie. rowfix has fewer right (78.3% against 86.0%) and fewer wrong (3.8% against 12.5%).
- On some tables window by window names more probes right. The gain comes mostly from fewer wrong names.
- 5.8% wrong is not low. The tool expects 4.3%, so it is too sure of itself.
- The limit for wrong names was made easier before the lock (from 1% to half of the best rival).
- Novelty is not proven. Only a small search was done.
