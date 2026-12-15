# Track B exposure note (plan loop 5, section 13; lock step 1)

Recorded 2026-12-15 by the coding agent on the author's instruction, which the coordinator relayed in chat. The content below is the author's account of what was seen. It was written before any label cell was read for the Track B audit.

## What was seen
On 2026-12-12 a verification agent inventoried all 180 rows of `data/external/burdenko_clinical.csv`. The agent did this, not the author directly. The resulting counts were relayed to the author in chat:

- 756 labels in total;
- 96 patients with at least one progression label;
- 40 of those 96 patients with a later non-progression label;
- 33 patients with any "pseudo progression" label;
- 78 death dates;
- per-label vocabulary counts: stable 246, response 192, progression 162, pseudo progression 35, distant progression 9, and the three compound labels 4 / 2 / 1.

Recording agent's arithmetic note: the listed vocabulary counts sum to 651 of the 756. The relayed message did not say which compound label has which of the counts 4, 2 and 1, or what the remaining 105 are. The remaining 105 are probably blank label cells, but that is not verified.

## What was NOT seen
- No per-patient label sequences.
- No visit-level counts and no timing-stratified counts.
- No counts restricted to the IDH-negative subset (the n = 100 analysis population).

## Consequence (plan section 13)
- **B1 is reported as partly exposed.** Crude all-row counts of progression labels and of later non-progression labels (40/96) were seen. The B1 denominator, the next-labelled-visit rule and the n = 100 population were not.
- **B2 is reported as exposed.** A patient count for pseudoprogression labels (33 of 180 rows) and a label count (35) were seen. The B2 denominator (first suspicious visit, n = 100 population) was not.
- B is not confirmatory. Every write-up states this exposure.
- The audit script's fixed `b2_exposure_status` field reads "possibly exposed unless …". This note settles that field: **B2 is exposed.**
