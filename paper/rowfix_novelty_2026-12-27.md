# Is rowfix new? Search of 2026-12-27

**Short answer: the idea is not new. The exact method may be new, but this is not proven.**

## Closest earlier work
| Work | What it does | Same as rowfix | Not the same, as far as we could read |
|---|---|---|---|
| MuFu, Tu et al. 2004, BMC Genomics 5:64 (full text read) | Finds and fixes swapped or rotated plates of spots. It compares blocks of spots between arrays by correlation. | Finds wrong gene identity from the expression values and repairs it | Fixed, known plates; swap or 180 degree turn only; needs the production records; no unknown shifts; no confidence for each row |
| Baggerly and Coombes 2009, arXiv 1010.1092 (parts read) | Finds gene lists that are off by one row; matches unlabeled rows by correlation | Shift of names, repaired by hand | Case studies, not a general tool; row matching used the same samples |
| Hu 2026, Zenodo 23609418 (description read, not peer reviewed) | One public table with all rows misplaced, repaired exactly | Same problem, same kind of chip data | One case; needs samples shared with a second study |
| CADE 6.0.0, function `verify_deposit`, Hu 2026-10-26, Zenodo 23662041 (code read and run 2026-12-28, see `rowfix_vs_cade_2026-12-28.md`) | Checks a table against a reference table and solves the row order by exact match of the numbers | Check against a reference, then repair | Needs an exact copy of the same data with the same rows; no repair from a table of another lab; no name orders or shifts; no confidence for each row |
| Tools for sample mix-ups (R/lineup, DRAMS, proMODMatcher, reGenotyper) | Repair wrong sample labels | Same idea for columns | Columns, not rows |
| Regression with shuffled data (for example Slawski and Ben-David 2017; REPAIR, arXiv 2603.19506) | Statistics for rows in unknown order | Same math problem | Not made for gene names; abstracts read only |
| Truke, Gene Updater | Repair gene names changed by Excel | Gene names | Changed spelling, not wrong rows |

## What we did not find in any of them
A tool that does all of this together: uses a table from an unrelated lab with no shared samples, handles several name orders and many different shifts in one table, gives a confidence for each row, and leaves a row without a name when it is not sure.

We may say: "We found no earlier tool that combines these." We may not say: "first tool to repair misplaced gene names."

## How we searched
Paper index (PubMed, bioRxiv, medRxiv, arXiv), about 13 questions; web search; developer search; Zenodo search; the 16 citations of MuFu in OpenAlex (15 were listed, none is a follow-up tool by title).

## Not checked
- The original MuFu program: we found none to download. We ran our own copy, rebuilt from the paper (see `rowfix_vs_mufu_2026-12-28.md`).
- Patents, theses and work not in English: no proper search.
- Several papers were read only as abstracts.
