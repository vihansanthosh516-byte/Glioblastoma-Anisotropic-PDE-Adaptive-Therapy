# Track C + EARF evaluation: RESULT (2026-12-04)

> **Read the newer write-up first:** [integration_december_simulation_2027-01-02.md](integration_december_simulation_2027-01-02.md). The result below is inconclusive, its unit is days of score (time minus 5 per course), and a later check found design flaws.

Simulation only. Tufts HPC evaluation (array 7790899, reruns 7790900-7790917), m = 2 patients per cohort, 317 worlds per family (634 per cell), frozen code and config. Every cell completed 634 of 634 worlds after reruns (logs in the user's archive; archive SHA-256 in `output/trackc_v2_eval_analysis_2026-12-04/archive_sha256.txt`). Frozen analysis `src/trackc_v2_analysis.py` (GE-betting interval, 95% familywise, positive iff both lower bounds > 0 and both half-widths <= 14 days). Outputs: `output/trackc_v2_eval_analysis_2026-12-04/<cell>_analysis.json`.

## Primary result: NOT POSITIVE (inconclusive, precision not met)

Primary contrast, uncertainty-aware minimax MPC minus its d0 variant, days of progression-free time:
- single family: mean -5.1, interval [-17.1, 7.9], half-width 12.5
- mixture family: mean 0.8, interval [-15.5, 14.2], half-width 14.9 (above the 14-day target)

The controller did not show a benefit. Both intervals include 0, and the mixture interval missed the precision target by 0.9 days.

## Integration (signal value), primary cell: NOT POSITIVE

Combined signals vs molecular-only, MRI-only and no-signal: all inconclusive; point estimates mostly negative (e.g., vs MRI-only single -10.8 [-24.3, 2.2]).

## EARF (locked integration test): NOT POSITIVE

EARF vs full minimax: single +2.0 [-10.9, 14.3], mixture -4.7 [-18.6, 8.9] (not positive). EARF vs no signal: single -5.8 [-18.8, 7.7], mixture -10.5 [-28.6, 3.4] (half-width 16.0, precision not met). Overall: inconclusive, not positive.

## Sensitivity cells (descriptive)

scan28, scan112, miss10, penalty0, penalty10: not positive; scan56: precision not met. No cell shows both lower bounds above 0. In penalty0 and penalty10 the combined-signal arm was worse than no signal in the mixture family (upper bounds -1.2 and -1.4 days).

## Weakest points

- Simulation only; assumed parameter ranges; no clinical claim.
- The simulator models TMZ courses only, not radiotherapy.
- Several cells missed the 14-day precision target, so "inconclusive" rather than a firm negative for those contrasts.

## Conclusion

Under the frozen rule, neither the adaptive controller (Track C) nor the evidence-anchored integration (EARF) beat its comparators in simulation. Point estimates are near zero to slightly negative.
