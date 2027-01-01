# Is rowfix new? Third search: patents and theses (2026-12-31)

**Short answer: no patent or thesis found that does what rowfix does. This is a keyword search, not a legal patent search.** Adds to `rowfix_novelty_2026-12-27.md` and `rowfix_novelty2_2026-12-28.md`.

## How we searched
- **US patent office (Patent Public Search, full text, granted and applied):** 4 searches. Wrong or mislabeled probes with correction; shifted rows with hidden Markov or cross-correlation and probe names; misplaced rows with labels and repair by a reference; swapped plates on microarrays. Result rows: 1, 16, 0 and 21. All titles read.
- **Google Patents through web search (many countries):** 3 searches, 15 results each, titles and excerpts read.
- **Theses:** 3 web searches (15 results each), CORE (2 searches, first 8 results each), Crossref dissertations (2 searches, first 15 each), Japanese dissertations (1 search, no result).

## Closest finds
| Work | What it does | Why it is not rowfix | How far we read |
|---|---|---|---|
| Patent application US 2011/0093206 | Measures how well probe data sets agree | Measures only, moves no names | Summary of the page |
| Patent US 7558411 | Manages expression data by quality | No repair of names | Excerpt |
| Patents "Probe correction" (WO 2003/062450 family) | Corrects probe signals for the expression level | About signal, not names | Excerpt |
| Patent application US 2019/0237171 | Collects omics data with a quality check | No repair of names | Summary of the page |
| Patent US 12670139 | Rebuilds family links from DNA data | Persons, not rows of a table | Summary of the page |
| Maziarz 2003, thesis, University of Toronto | Finds and corrects errors in spotted arrays | Errors of the scanned image, not names on wrong rows | Abstract |
| Windhorst 2015, thesis, University of Giessen | Finds mislabeled arrays | Samples, not genes | Excerpt |

Programs that give a probe a new gene by its DNA sequence (for example Re-Annotator, PMC4591122) came up often. They fix old annotation and cannot see that a name stands on the wrong row.

MuFu (Tu et al. 2004, BMC Genomics 5:64, doi 10.1186/1471-2164-5-64) came up again as the closest work.

## What we may say
"In papers, patents and theses we found no earlier tool that repairs gene names on wrong rows from a table of an unrelated lab, with several name orders and many shifts, and that refuses when it is not sure."

## Still not checked
- No patent lawyer and no search by patent class. Claims were not read, only titles, excerpts and summaries.
- Chinese, Japanese and European patents only as far as web search shows them. ProQuest (most US theses) was not searched.
