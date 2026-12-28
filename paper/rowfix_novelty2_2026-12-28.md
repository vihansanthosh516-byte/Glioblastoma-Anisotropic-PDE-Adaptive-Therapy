# Is rowfix new? Second, fuller search (2026-12-28)

**Short answer: we still found no tool that does the same whole job. But every part of rowfix is known somewhere, so the claim must stay narrow.** This adds to `rowfix_novelty_2026-12-27.md`.

## New finds
| Work | What it does | Same as rowfix | Not the same | How far we read |
|---|---|---|---|---|
| PAIRUP-MS (PMC6347288) | Matches unknown signals between two metabolite studies with different people | Uses shared known signals as anchors and correlation, with no shared samples. **This is the idea of our partner genes** | Needs the measured mass; no row order, shifts or slips | Parts of the full text |
| GromovMatcher (arXiv 2306.03218) | Matches signals of two studies by how they correlate with each other | No shared samples; can leave signals unmatched | Also uses mass and time of the signal; no row order | Parts of the full text |
| M2S (PMC9008693), metabCombiner (PMC9906987) | Match signals by mass, time and mean level | Mean level as a clue | Need mass and time | As described in the GromovMatcher paper |
| Jumping alignments and jpHMM (Schultz 2006, PMC1525204) | Walk along a sequence and jump between references, with a price per jump | **Same kind of walk as ours** (order, shift, jump price) | DNA letters, not expression values or names | Parts of the full text |
| Forward-backward map matching (arXiv 2610.38047) | Finds a position on a known map from noisy readings and says how sure it is | Same kind of walk, with a confidence | Aircraft navigation | Abstract |
| Time-stamping by power-line hum (arXiv 2011.00176) | Finds a short noisy series inside a long reference | Same basic question as our stretch of rows | Sound recordings | Abstract |
| Swapping repair (Sun et al., ICDE 2020) | Moves values that are in the wrong column of a row | Repairs misplaced values in tables | Inside one row, not between rows; no confidence | Summary of the paper's PDF |
| Patent CN123270338A | Finds and repairs shifted rows and columns in business tables | **Repairs shifted rows** | Uses text patterns and a key column; nothing on genes or expression levels | Machine summary of the patent page |
| Row-order case, Hu 2026, version 1.1 (Zenodo 23609418) | One public table repaired exactly | Same problem | One case; needs shared samples. No new method in the new version's description | Description |

MuFu (2004) is still the closest tool for gene names, and CADE for whole tables. rowfix was compared with both in locked test 3 (`rowfix_test3_result_2026-12-28.md`).

## What we may say
"We found no earlier tool that repairs gene names on wrong rows from another lab's table with no shared samples, with several name orders and many shifts in one table, and with a confidence for each row and the right to refuse. Matching by correlation without shared samples is known from metabolite studies, and walks with jumps are known from DNA analysis. We put these together for this problem."

We may not say "first", "new algorithm" or "new math".

## Should these tools be in the comparison?
PAIRUP-MS, GromovMatcher, M2S and metabCombiner cannot run on our tables as they are, because we have no mass or time for a gene. We tested our own copy of GromovMatcher without mass and time: at most 2.5% right in any run (`rowfix_vs_gromov_2026-12-28.md`). The authors' program, and the other three, were not run.

## How we searched
Paper index (PubMed, bioRxiv, medRxiv, arXiv), web, patents through web search, developer search, Zenodo, the list of new packages in Bioconductor 3.24 (only the first part of the page could be read), one search in Chinese, one for theses. Topics: wrong or shifted gene names, matching features without shared samples, database matching, jumping models, misplaced table values, sample mix-ups.

## Still not checked
- No patent database was searched directly, and no thesis database. The searches for theses and in Chinese gave only how-to pages and unrelated work.
- Several works were read only as abstracts or summaries (see the table).
- Older laboratory software that was never published.
