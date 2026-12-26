# SENT 2026-12-25 (evening, local time) with the author's OK: follow-up email to the REMBRANDT data owners

**To:** Krithika Bhuvaneshwar, kb472@georgetown.edu (send as a reply in the same thread as the first email)
**Subject:** Re: Possible row-label shift in the GSE108474 (REMBRANDT) expression table

---

Dear Krithika Bhuvaneshwar,

This is a short follow-up to my email about GSE108474. I said then that I had not checked the raw CEL files. I have now checked six of them, and they support the row shift. I also need to correct one point in my first email.

**What I did**
I took six of the 550 CEL files and the chip layout from Bioconductor (hgu133plus2cdf 2.18.0). For each probe set I took the mean log2 signal of its perfect-match probes. I compared this with the values in the GEO table for the same patient, using rank correlation over all probe sets.

**What I found**

| Sample | Names as published | Names reordered |
|---|---|---|
| 00715851 | 0.06 | 0.78 |
| HF0982 | 0.05 | 0.77 |
| E09602 | 0.06 | 0.73 |
| E50091 | 0.05 | 0.78 |
| HF0593 | 0.04 | 0.75 |
| E09888 | 0.05 | 0.78 |

The patient columns look correct for these six samples. Only the row names seem to be wrong.

**A correction to my first email**
My reordering works for the U133A and U133B probes. It does not work for the newer probes (155xxxx to 157xxxx, 9,921 of the 54,613 rows). They seem to be in the last part of the table, but I could not find their order. So please do not use my reordering to repair the full table. Making the table again from the CEL files would be safer.

**What I have not checked**
I have not checked the other 544 CEL files. I also have not proven that the first 62 rows are the AFFX control probes, although it seems likely.

I can send the scripts if they would help. There is no hurry, and I hope you have a good holiday.

Thank you for your time.

[your name]
Independent student researcher
[your email]

---

## Notes (not part of the email)
- Numbers: `paper/rembrandt_gene_name_error_2026-12-25.md`, section "Check against the RAW chip files"; scripts `src/integration_rembrandt_rawcheck.py` and `src/integration_rembrandt_rawtail.py`.
- Sent as a reply in Gmail thread 1a2b08a84747e852. Wait for their answer before telling others that the data is wrong.
