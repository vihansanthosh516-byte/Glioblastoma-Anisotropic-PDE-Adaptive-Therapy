# Rules for the one-time Integration test (GBMatch), locked before the run

Vihan approved locking and running this once on 2027-01-02. The only run so far used gene scores shuffled between patients. No real gene score has been compared with MRI size, treatment or outcome by us.

## Question
In glioblastoma patients operated twice, is a lower CDKN2A (9p21) DNA signal at the first operation (A) tied to a bigger tumor on the scan at the second operation (B), after the recorded treatment is taken into account (C)?

## Data
GBMatch, Klughammer et al. 2018, PMC6181207: DNA from GEO GSE100351; MRI sizes and treatment from github.com/epigen/GBMatch, commit 5a46bda. Inputs are public and stay out of the repo.

Who counts: IDH wild-type, MRI size at both operations, both dates, TMZ cycles recorded, and at least one first-operation DNA sample with noise below 0.30. This gives **41 patients** (126 operated twice, 116 IDH wild-type, 61 with both sizes and treatment).

## Measurements
- **A:** log2 DNA read level at chr9 21.5-22.5 Mb minus the nearby parts of 9p, averaged over a patient's usable samples. Lower means more likely lost.
- **B:** enhancing tumor volume at the second operation.
- **C and other adjustments:** TMZ cycles, extent of first resection, time between operations, and enhancing volume at the first operation. Radiotherapy is not adjusted for because 39 of 41 had it.

## Test
Partial rank correlation, with 100,000 shuffles for p. Code: `src/integration_gbmatch_test.py`.

**PASS needs both:**
1. Two-sided p below 0.05 and a negative correlation (lower signal, bigger tumor).
2. The link at CDKN2A is stronger, in that direction, than at 95% or more of 1,000 same-size places elsewhere in the genome.

Anything else is a FAIL. Total tumor size and a version without the time adjustment are reported as description only and cannot change the verdict. No second run and no new settings afterwards.

## Known before the run
- **The gene signal is weak.** CDKN2A varies more than 99.7% of random places, so there is real signal, but scores do not split into clear "lost" and "kept" groups, so the score is used as a scale and not yes/no. Two samples from one operation agree only partly (r = 0.37, 17 pairs, deep low-noise samples). Several windows and noise settings were looked at with DNA only; the window from the first full-data script was kept.
- **The test is small.** It has an 80% chance of finding only a measured correlation of about 0.45 or more. With this much gene noise, the true link would need to be about 0.7. A FAIL will therefore mean "not shown", not "no link".
- All patients were fit for a second operation, which is a selected group. The size left after the first operation is not recorded.
- CDKN2A is read from DNA here, not with Track A's RNA rule. This tests the idea that joins the tracks, not Track A's, B's or C's own tools.
- It is an association in past patients. It cannot show that treatment should change.
