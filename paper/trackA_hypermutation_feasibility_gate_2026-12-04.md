# Track A hypermutation feasibility gate (fixed before counting, 2026-12-04)

Fixed before any count is seen:

- Eligible pair: IDH-wildtype GBM, same patient, primary sample before TMZ plus recurrence sample after TMZ, with primary RNA expression and recurrence mutation calls.
- Hypermutant label for counting only: recurrence flagged hypermutant by the source study, or recurrence mutation burden >= 10 mut/Mb when no flag exists.
- Go: at least 40 eligible pairs AND at least 10 hypermutant AND at least 10 non-hypermutant.
- No-go: below any minimum. Then search for another source before changing the question. Do not lower these numbers.
- Only counts are read. No expression values are analyzed.

## Result

Source: cBioPortal public study `difg_glass` (693 samples), patient flag from `difg_glass_2019`. Script: scratchpad `glass_pairs.py` (counts only; no expression values read).

- IDH-wildtype patients with primary + recurrence: 166.
- Plus primary RNA and recurrence mutation calls: **97 eligible pairs** (83 with TMZ recorded "Yes").
- Source hypermutation flag among the 97: Yes 9, No 48, missing 40.
- Recurrence MUTATION_COUNT shows a clear gap: highest non-high value 154, next value 361. **11 pairs** are at or above 361.

Verdict: **borderline Go, not final.**
- With the flag alone: 9 hypermutant, below the minimum of 10 (no-go).
- With the count rule: 11 hypermutant vs 86 not, which passes. But MUTATION_COUNT is a raw count, not mut/Mb. The 10 mut/Mb conversion needs the exome target size, which is unverified. The gap at 154 to 361 fits a hypermutator split, but this is not yet a check against the rule.
- 11 events give low power. A 95% CI on AUROC will be wide.

## Unit check (2026-12-04)

- GLASS definition: hypermutation = recurrent tumor with more than 10 mutations per Mb sequenced (Barthel et al. 2019, Nature, Methods "Mutational burden"; https://pmc.ncbi.nlm.nih.gov/articles/PMC6897368/). So the source flag already uses the gate's 10 mut/Mb rule.
- Overlap (script `scripts/trackA/glass_overlap.py`): 8 of the 9 flagged patients are among the 11 high-count pairs. All 11 high-count pairs had TMZ recorded "Yes".
- 3 high-count pairs have no flag (counts 2504, 2062, 853). Each is above the lowest flagged count (361), so each is very likely above 10 mut/Mb. Per-sample Mb sequenced is not in cBioPortal, so this stays an inference.
- 1 conflict: GLSS-MD-0035 is flagged "Yes" at patient level but its recurrence sample here has count 52. The flag may come from a different recurrence sample. Treat it as ambiguous.

Gate rule applied as written (flag first, count rule when no flag): 9 flagged + 3 unflagged high = **12 hypermutant, 85 not**. Excluding the ambiguous patient: 11 vs 85.

**Final verdict: Go (narrow).** Every minimum is met under both readings. Weakest point: only 11-12 events, so any AUROC will have a wide interval, and the 3 unflagged labels rest on an inference about sequencing size.
