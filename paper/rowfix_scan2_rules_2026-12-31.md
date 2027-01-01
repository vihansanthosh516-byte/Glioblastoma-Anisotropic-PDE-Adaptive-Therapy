# Second scan for real mistakes, all diseases: rules (written before the scan ran)

**Question.** How many public expression series have probe names on the wrong rows? The first scan (`rowfix_scan_rules_2026-12-26.md`) looked at 212 brain tumor series and found 3.

**Data.** Every series that the GEO server lists in the head of the family files of seven human chips: GPL570 (5,730), GPL10558 (2,975), GPL6244 (1,892), GPL96 (1,128), GPL571 (645), GPL6947 (545), GPL6884 (324), 13,239 entries. Three samples each (first, middle, last). Left out: matrix files over 40 MB, no file, no table. The 212 series of the first scan are part of it.

**Step 1** (`src/rowfix_scan2.py step1`). The series matrix. Each sample is compared with the usual level of each probe (median of up to 25 random series of the chip, which agree with each other). Checkable: at least 5,000 rows and 1,000 different values, under 20% negative values. Flag: correlation under 0.5 or 0.25 under the middle sample of that chip, or over 30% poor windows of 400 rows.

**Step 2.** The family file has the rows in the lab's own order. The check of the first scan (`rowfix_scan.screen`) runs on the first three samples of each flagged series. *Suspect*: at least 3 windows agree on the same other place.

**Leads that are followed.** (A) Suspect in at least two samples. (B) Not suspect, correlation under 0.2 in all looked-at samples: the names could be in a strange order that the check does not know, or the values are something else.

**A real mistake** is counted only when an outside check agrees: the lab's raw files, or another copy of the data, fit the values at other rows than the published ones (correlation at least 0.9 at the repaired places and under 0.5 under the published names). Without such a file it stays "possible".

**Private.** Series numbers and labs stay out of this repo until the labs are told. Only counts go in.

**Limits known now.** Three samples can miss a mistake in others. Step 1 misses mistakes in a small part of the rows, above all when the lab's order is not by name. Ratio and centred tables are not checkable. A count is a lower limit. Practice used 105 series from the end of the random lists and the three known mistakes; all three were flagged in step 1 and suspect in step 2. They will be found again, so they do not count as new.
