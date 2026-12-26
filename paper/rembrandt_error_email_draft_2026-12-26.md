# SENT 2026-12-26 from the author's Gmail, with the author's OK: email to the REMBRANDT data owners

**To:** Krithika Bhuvaneshwar, kb472@georgetown.edu (the contact named on the GEO page of GSE108474, read 2026-12-25)
**Subject:** Possible row-label shift in the GSE108474 (REMBRANDT) expression table

---

Dear Krithika Bhuvaneshwar,

Thank you for making the REMBRANDT data public. I am using GSE108474 and GSE108475 for a personal research project. I think the probe names in the expression table may be attached to the wrong rows. Could you please check this?

**Files:** GSE108474_REMBRANDT_GeneExpression.txt.gz and the GSE108474 series matrix, both downloaded on December 25, 2026.

**What I see**
- XIST (224588_at) and RPS4Y1 (201909_at) do not separate men from women.
- The rows labeled 215166_at, 215167_at and 215168_at do separate them, and they behave like XIST.
- EGFR expression (201983_s_at) does not follow EGFR copy number from GSE108475 (correlation 0.05, 248 patients).

**What I think happened**
The values seem to be in chip order: 62 rows first (probably the AFFX control probes), then the U133A probes, the U133B probes, and the 155xxxx to 157xxxx probes. The names seem to be sorted as text, without the 62 control probes. If so, the names of most U133A probes are off by 9,859 rows, and those of the U133B probes by 9,387 rows.

**After I put the names in that order**
- XIST and RPS4Y1 separate men from women well (AUC 0.04 and 0.96, where 0.5 means no separation).
- EGFR expression follows EGFR copy number (correlation 0.57). For CDK4 it goes from 0.01 to 0.51, and for MTAP (204956_at) from -0.25 to 0.68.

**What I have not checked**
I have not reprocessed the raw CEL files, so I may be missing something. I also do not know if the copy in G-DOC has the same problem.

**My questions**
1. Can you confirm whether the names are shifted?
2. Is this already known, or is there a corrected table?
3. If it is an error, would you consider correcting the GEO files or adding a note?

I am happy to send my short Python script that shows the problem and the reordering.

Thank you for your time.

(signed with the author's name)
Independent student researcher
(author's email)

---

## Before you send it
- Fill in the three lines in brackets.
- If you are under 18, ask a parent or teacher to read it first, and consider copying them.
- The numbers come from `src/integration_rembrandt_fixnames.py`, `src/integration_rembrandt_mapcheck.py` and `paper/rembrandt_gene_name_error_2026-12-25.md`.
- Wait for their answer before you tell others that the data is wrong.
