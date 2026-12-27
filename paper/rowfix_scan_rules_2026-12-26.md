# Scan of public brain tumor tables for misplaced gene names: rules (written before any scanned table was looked at)

**Question.** How many public brain tumor expression series in GEO have probe names on the wrong rows?

**Data.** `output/rowfix_scan_list_2026-12-26.tsv`: series with a brain tumor word in the title, 8 to 2,000 samples, human, ten chip types. Up to three samples per series (first, middle, last accession). 550 samples in 212 series. REMBRANDT (GSE108474) and the 16 series used to build and test rowfix are left out.

**Check** (`src/rowfix_scan.py`). Each sample is compared with the usual level of each probe in the other series (median, never the same series). Windows of 400 rows. A window is "low" when its correlation is under 0.4, or 0.25 below the middle window of that sample. Up to 80 low windows are searched in several name orders for a better place (correlation at least 0.4 and at least 0.25 better than under the given names).

**Classes, per sample**
- *suspect*: at least 3 windows agree on the same other place (within 200 rows).
- *strange*: not suspect, but over 30% of windows are low, or the total correlation is under 0.5. This can have many harmless reasons (ratios to a control, centered values, other tissue, few reference series).
- *fits*: the rest. *too few rows*: not checkable.

**What counts as a real mistake.** A suspect sample is only a lead. It is called a *likely name mistake* only when all of these hold:
1. the shift holds in at least two samples of the series (or in the only sample),
2. rowfix on the full table (new download, needs the user's OK) names at least half of the rows and disagrees with at least 5% of the published names, with evidence AUC at least 0.9,
3. an outside check agrees: raw files, another copy of the same data, or sex genes against the reported sex.

If 3 cannot be done, it stays "possible". A strange sample is looked at by hand and reported as strange, not as a mistake. No series is called wrong in public before this and before its owners are told.

**Practice, before the lock** (five known tables): all 30 tables with planted findable mistakes were suspect, all 5 random orders were strange, and 15 clean samples were not suspect. REMBRANDT was suspect in 3 of 3 samples. The limit for "strange" was changed from 10% to 30% low windows here, because clean samples passed 10%. Only Affymetrix chips were practiced.

**Limits known now.** Three samples can miss a mistake in other samples. Mistakes in fewer than about 800 rows are not seen, and in tables with many low windows fewer than about 2,000 rows can be missed. GPL6244, GPL6480 and GPL8300 have no shared names with other chips, so their reference has fewer series. A series whose names are wrong can also spoil the reference a little, the median limits this. A count of zero does not show that no mistakes exist.

One run. Classes are not changed afterwards.

## Status of the one run (2026-12-26)
Run once: 550 samples in 212 series. Fits: 487 samples. Strange: 54 samples in 23 series. Suspect: 9 samples in 3 series, from 2 labs (two of the series are from the same lab and show the same shifts). In all 9, the given names have a correlation near 0 with the usual levels, and stretches of rows fit well (0.5 to 0.98) at another place.

These are leads, not proven mistakes: rules 2 and 3 are not done yet. The result file with the series numbers, `output/rowfix_scan_2026-12-26.json`, stays local until the outside check is done and the owners are told.

Weak point: all GPL6480 samples were "strange", so that chip type was not checked in a useful way. Most of its tables are ratios, which spoils the reference.

## Follow-up of the 3 leads (2026-12-26)
rowfix ran on the full tables (`src/rowfix_proof.py`), then an outside check was made. Study numbers and details stay local until the owners are told.

- **Lead 1.** Against the raw chip files of 3 samples, the published names have a match of about 0 (-0.01 to -0.02). rowfix named 12.6% of the rows. On the 4,085 of them that the chip layout covers, the match is 0.993 to 0.996.
- **Leads 2 and 3** (same lab, one shared mistake). The row order of a study from another institute fits the values (0.90 and 0.93; published names 0.00). rowfix had not seen that order. It named 83% and 84% of the rows, and its names agree with that order on 40,064 of 40,068 and 40,525 of 40,527 rows.

**Rule 2 was missed in all three:** lead 1 has under half of its rows named, leads 2 and 3 have evidence AUC 0.84 and 0.85 (0.9 was asked). The outside checks still show that the published names are on the wrong rows. The answer key for leads 2 and 3 was found after the scan and is not raw data of that lab. A check with the genes that the lab changed on purpose was not clear under any names.

**Learned.** The GEO series matrix sorts rows by name, which hides the lab's own order. rowfix then finds nothing. It must get the rows in the order of the single sample files.

**Lead 1, later the same day (development, not a test).** The values of lead 1 are sorted by gene symbol and the names by ID number. rowfix can now try orders by gene symbol (`by_symbol` in `src/rowfix.py`, needs the public annotation file of the chip). It names 88.7% of the rows instead of 12.6%. On the 24,766 newly named rows, the match with the raw files is 0.98 in 3 samples (published names about -0.02, names one row off about 0.4). The tool was changed for this table, so a new locked test on other tables is needed. Without gene symbols the tool works as before: one of the other leads was run again and gave the same names.
