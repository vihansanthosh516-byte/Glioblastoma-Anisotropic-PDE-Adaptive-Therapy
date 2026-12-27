# Track C locked test 236 result (2026-12-26)

Simulation only. Run once with the rules in `paper/trackc_large_rivals_test_plan_2026-12-26.md`.
Source: `output/trackc_large_rivals_test_2026-12-26/results.json`. 149 new worlds (new3 73 + new4 76).

PRIMARY: PASS. Bonferroni lower bound > 0 against all 10 rivals.

| rival | mean gain (d) | Bonferroni lower | worlds ours better |
|---|---|---|---|
| history (GRU-PPO) | 0.99 | 0.49 | 98/149 |
| robust | 0.74 | 0.44 | 109/149 |
| partial | 1.53 | 0.98 | 129/149 |
| gallagher | 1.68 | 1.07 | 106/149 |
| ppo | 1.78 | 1.20 | 139/149 |
| pomcp | 2.65 | 2.24 | 141/149 |
| best_rule | 6.14 | 5.27 | 147/149 |
| best_fixed | 7.82 | 6.89 | 147/149 |
| houy | 8.70 | 7.57 | 147/149 |
| zade | 13.68 | 12.54 | 149/149 |

Weak points: simulator worlds, not patients. The 5 d per course cost is assumed. Gains vs the
strongest rivals are about 1 day out of a 730 d cap. This is the third locked test: 231 PASS, 234 FAIL
(history, bound -0.02 on 70 worlds). The controller (T5v3) did not change between 234 and 236; only the
number of worlds grew. Rivals are our rebuilds of published methods, not the authors' code.

## Cost check (post hoc, same 149 worlds, `src/236b_trackc_cost_check.py`)

The same Bonferroni rule applied to the per-world gains at other assumed costs per course:
- cost 0 d: pass vs all 10 (weakest pomcp, mean 0.53, bound 0.10)
- cost 2 d: pass vs all 10 (weakest history, mean 0.87, bound 0.43)
- cost 5 d (primary): pass vs all 10 (weakest robust, bound 0.44)
- cost 10 d: FAIL vs gallagher (mean 0.40, bound -0.47)

So the win holds for costs 0 to 5 d. It does not hold at 10 d. The controller was trained at 5 d.
