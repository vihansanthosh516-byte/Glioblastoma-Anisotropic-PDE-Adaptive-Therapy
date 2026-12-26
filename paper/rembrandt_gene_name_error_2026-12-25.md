# REMBRANDT on GEO: gene names are on the wrong rows of the RNA table (found 2026-12-25)

**Where.** GSE108474, both `GSE108474_REMBRANDT_GeneExpression.txt.gz` and the series matrix (downloaded 2026-12-25). Last update of the series on GEO: 2024-11-22.
**What.** The values are in chip order: 62 rows (most likely the control probes), old U133A probes, U133B probes, then the newer 155xxxx to 157xxxx probes. The names were sorted as text, and the 62 control probes are missing from the names.
So the names of probes starting with 2 are 9,859 rows off (U133A part) or 9,387 rows off (U133B part). Code: `src/integration_rembrandt_fixnames.py`.

**Evidence** (rule found from sex genes only; the DNA checks were not used to find it):

| Check | names as published | names fixed |
|---|---|---|
| EGFR RNA against own DNA copies (201983_s_at, 201984_s_at) | +0.05, -0.02 | +0.57, +0.68 |
| CDK4 RNA against own DNA copies | +0.01 | +0.51 |
| MTAP RNA against own DNA copies (204956_at) | -0.25 | +0.68 |
| XIST, man against woman (0.5 = no link) | 0.47 (231 test patients) | 0.04 |

**Not checked:** the raw CEL files. Studies that start from raw CEL files, or from another copy (GSE68848, GlioVis, the old portal), may not be affected.
The exact border between the U133A and U133B parts (probe 222385) is our assumption, so rows near it are not proven.

## Was it reported before? Search of 2026-12-25: no report found
- GEO pages of GSE108474 and GSE108476: no note about it. Crossref: no correction of the data paper (Gusev 2018, 10.1038/sdata.2018.158). PubMed: no erratum link.
- The data paper describes array quality checks. The parts read do not mention a check of sex genes or of RNA against DNA.
- Europe PMC full text: 205 papers name GSE108474 or GSE108476. None contains "mislabeled", "misannotated", "incorrect probe", "probe order", "row order", "annotation error" or "XIST". Three loose hits were seen by title only.
- Two web searches, one code search and two paper searches: nothing.
- **Limits:** only open full texts can be searched; supplements, GitHub code and forum posts are covered badly; PubPeer could not be checked reliably by script. So "not found", not "never reported".
- How many of the 205 papers used the wrong names is NOT known. They must not be called wrong without a check of each one.

## Check against the RAW chip files (2026-12-25): the error is CONFIRMED
6 CEL files from GEO (spread over the 550 files) and the chip layout from Bioconductor (hgu133plus2cdf 2.18.0). Raw signal = mean log2 of the perfect-match spots. Printed by `src/integration_rembrandt_rawcheck.py`.

| Patient sample | published names | repaired names |
|---|---|---|
| 00715851 | +0.057 | +0.781 |
| HF0982 | +0.052 | +0.772 |
| E09602 | +0.056 | +0.731 |
| E50091 | +0.054 | +0.780 |
| HF0593 | +0.040 | +0.753 |
| E09888 | +0.054 | +0.776 |
| mean | 0.052 | 0.765 |

(Rank correlation between raw signal and the GEO table over all probe sets. The raw side uses no order rule and no sex gene.)
- With the published names, no stretch of 300 rows goes above 0.6; the best is 0.23.
- The right column belongs to the right patient: with repaired names, other patients fit less well (0.69 to 0.73).
- The border at probe 222385 is confirmed: the misfit there is about half of that for any other border tried.
- 62 control probes exist on the chip and none is in the table's names. The first old probes start at row 63 (correlation 0.93).

**Still open: the last block.** For the newer probes (155xxxx to 157xxxx, 9,921 of 54,613 rows, 18%) our repaired order is NOT right (correlation about 0). They sit in the last part of the table,
but in an order we do not know (`src/integration_rembrandt_rawtail.py`). The order of the first 62 rows is also unknown; that they are the control probes is likely, not proven.
So our repair may be used only for the old U133A and U133B probes. CDKN2A (207039_at), EGFR, MTAP, CDK4, PTEN, PDGFRA, XIST (224588_at) and RPS4Y1 are all in the repaired part, so the patient-choice test is not affected.
The best repair for everyone is to compute the table again from the raw files.
