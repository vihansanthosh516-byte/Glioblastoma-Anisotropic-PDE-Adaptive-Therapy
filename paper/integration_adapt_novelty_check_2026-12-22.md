# Novelty check for `adapt` (2026-12-22)

**Verdict: the main idea is NOT new. One specific addition was not found in the search, and it is what makes the method work in simulation.**
Call it "an extension of joint calibration-survival models", not "a new method", until the open points below are closed.

## How it was checked
11 paper searches (PubMed, bioRxiv, medRxiv, arXiv index) and 1 web search on 2026-12-22, plus the searches earlier the same day.
Read in the body text (key passages, not every page): VIBP, CNVassoc, CNVtools, Hubbard 2017, de Jong 2021, Sondhi 2023, CNAPE.
Abstract only (full text not available here): Ross 2024 (PMC10841744), Wang and Song 2013 (PMC3590925), Lian 2019 (PMC6779051), Cheng and Wang 2020
(PMC7903924), Barnes supplement. Not searched: Google Scholar, citing-paper lists, theses, software without a paper.

## Closest work, part by part
| Part of `adapt` | VIBP 2026 (PMC13130471) | CNVassoc 2011 (PMC3121578) | Hubbard 2017 (PMC5608281) | de Jong 2021 (arXiv 2111.01650) |
|---|---|---|---|---|
| Hidden true marker inside the outcome model | yes | yes | yes | yes |
| True marker is yes/no | no, continuous | yes, copy number | yes | yes |
| Survival outcome | yes | yes (Weibull) | no | not seen |
| Lab shift and scale fitted together with survival | yes | lab-specific groups, fitted before the survival step | no | error rates vary by study |
| Works in a cohort with no true marker | yes | yes, mixture from the signal alone | needs given probabilities | yes |
| Share of the marker may differ in the new cohort | no, same distribution assumed | no, one shared share | no | not checked |
| Age, grade, IDH inside the RNA model | no, assumed no effect | not seen | no | yes, in the error model |
| RNA as the cheap measure | yes (RNA for a protein) | no | no | no |

VIBP is very close. It also uses the source survival data, which `adapt` does not.

## What the added parts are worth (post hoc, SIMULATED survival)
`src/integration_rna_novelty_ablation.py`, `output/integration_rna_novelty_ablation_2026-12-22.json`; 42 cells, 25 worlds each, new seeds.

| Version | Mean error | `adapt` is lower by (95% interval) |
|---|---|---|
| VIBP structure, our own yes/no version | 0.198 | 29% (24 to 34) |
| + label share may move | 0.174 | 19% (14 to 24) |
| + age, grade, IDH in the label and RNA models | 0.141 | 0.6% (-1.4 to 2.5): no difference |
| `adapt` (+ two-part RNA shape) | 0.140 | - |
| Regression calibration `soft_z` | 0.153 | 8% (3 to 13) |

- The useful addition is: covariates in both models, and a label share that may move. The two-part RNA shape adds nothing. Drop it for simplicity.
- The "VIBP structure" row is NOT the VIBP software. The real VIBP was not run. The 29% must not be quoted as "beats VIBP".

## What this means for a GLASS test
- At n 119 and log HR 1, `adapt` was not better than `soft_z` in this run (0.245 against 0.235); in the gate it was (0.241 against 0.272).
- So one GLASS run cannot show that `adapt` beats the best rival. At best it can show that it beats no correction (82.5% of gate worlds).

## Open before any claim of a new method
1. Run the real VIBP and CNVassoc on the same worlds, with source survival allowed for all methods.
2. Read Ross 2024, Wang and Song 2013, Lian 2019 and Cheng and Wang 2020 in full, and the papers that cite VIBP.
3. Test interval coverage.
