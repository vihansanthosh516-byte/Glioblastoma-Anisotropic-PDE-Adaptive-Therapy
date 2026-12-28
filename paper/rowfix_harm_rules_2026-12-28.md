# Do wrong names change the top genes? Rules, written before the comparison

**Question.** In the 3 real series with names on the wrong rows: does a person who downloads the table get the wrong genes, and do the names from rowfix give the right genes back?

**Studies.** A, B and C (the numbers stay private until the labs answer). Code: a private file, SHA-256 `75d65d7024bbf65a6e2bce73ec0a542be078590d42140053463b6e8f8e062dc1`.
Only sizes, group labels and the share of named rows were looked at before this file.

| Comparison | Groups | What counts as the truth |
|---|---|---|
| A | normal brain (2) against patient tumors (6) | the same question in another lab's data, GSE7696 (4 non-tumor, 80 tumor samples) |
| B | control cells (3) against changed cells (3) | the lab's own non-normalized file, which has the right names |
| C1, C2 | control cells (3) against changed cells (3), two cell lines | the lab's own non-normalized files |

In B, the labels of two middle groups do not agree with each other on GEO. We use only the two groups with clear labels.

**Method, the same for published and repaired names.** Log scale; the lab's own files are also quantile normalized. One probe per gene (the one with the highest mean). Moderated t: difference / (standard error + median standard error). Genes are compared only when both sides have them. Rows without a name are left out.

**Main scores**
- B, C1, C2: how many of the 100 top genes are the same as in the truth.
- A: correlation of the tumor-normal differences with the other lab.

**"The mistake matters and rowfix repairs it" needs all:**
1. B, C1 and C2: published names share at most 10 of the top 100 genes with the truth, repaired names at least 50.
2. A: published names have a correlation between -0.1 and 0.1, repaired names at least 0.4.

If only the published half holds, we say: the mistake matters, the repair is not shown to be good enough.

**Also reported:** direction of the 500 top genes of the truth, number of genes with FDR under 5%, and the usual rank of 10 housekeeping genes (GAPDH, ACTB, TUBA1B, EEF1A1, RPL3, RPLP0, TPT1, FTL, RPS27, B2M).

**Weak points known now**
- The published half is nearly sure by logic: if names are mixed, the top genes must be wrong. The open part is how well the repair works.
- Rule 1 is not independent of what we know: the repaired names already match the lab's file at 1.000. Rule 2 is the more independent check.
- In A, rowfix was changed for this table, there are only 2 normal samples, and the chips differ.
- This shows harm for a person who uses the public table. It does not show that any paper is wrong. The labs may have used the right names.

One run.
