# Track A: Petti GSE318562 core/edge test — RESULT (2026-12-06)

One locked run (commit 7d06f5e). Output `output/trackA_petti_core_edge/result.json`. 6 patients, 16 Visium sections, author core/edge labels.

## Frozen verdict: NOT REPLICATED

| Score | Patients with core > edge (section level) | Sign-test p | Mean spot AUROC |
|---|---:|---:|---:|
| Hypoxia/MES-like program | 5 / 6 (B186 wrong) | 0.109 | 0.538 |
| Bastola core | 5 / 6 (B186 wrong) | 0.109 | 0.516 |
| Saadawy core | 3 / 6 | 0.656 | 0.489 |

## Design flaw found after the run (stated plainly)

The spot-level AUROC standardizes each gene within each section before scoring. Because the labels here are whole-section labels, that step removes the section-level difference the test was meant to detect, so spot AUROCs near 0.5 are expected by construction and carry no information. The 0.70 spot-AUROC threshold in the pass rule was therefore unattainable. This was a mistake in the locked design; the rule is not changed after the fact and the verdict stays NOT REPLICATED.

The section-level comparison is valid: the hypoxia/MES program and Bastola point the right way in 5 of 6 patients (not significant with 6 patients); Saadawy is at chance.

## Weakest points

- 6 patients; whole-specimen labels from surgical site; OCT vs FFPE differs by patient.
- B186 (four graded sections) runs the wrong way for both leading scores.

## Status across cohorts for the hypoxia/MES program

GBM-Space (pathologist, spot level) 0.93; Gill (MRI, bulk) 0.89; Petti (surgical site, section level) 5/6 patients, not significant. Not a purity measure (TCGA rho -0.17).
