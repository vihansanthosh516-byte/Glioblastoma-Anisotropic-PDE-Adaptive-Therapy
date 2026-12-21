# Prior art for the targeted-check method `impact_100_call` (2026-12-21)

**Verdict: NOT NEW.** Our choice rule is the published rule of Tao, Zeng and Lin (2020), applied patient by patient.

How this was checked: full texts were downloaded and searched, and the design sections were read. They were not read word by
word. Abstract-only sources are marked.

## Part by part
| Our part | Already published in |
|---|---|
| Check patients whose label is hard to predict from the cheap signal: o(1-o), the variance of a yes/no label given the signal | Tao, Zeng and Lin 2020 (PMC7954143): oversample large var(X given Z) |
| Check patients where survival makes the label matter: squared martingale residual | Same paper, Theorem 2: take the extremes of D within strata of Z; for proportional hazards D is the martingale residual |
| Both together, for survival | Same paper. Our rule is a simple per-patient form of it. The paper cuts Z into strata and says the design should approach the optimum as the number of strata grows, so using no strata is not a new principle |
| Random pilot first, then chosen patients | Han 2020 (PMC8715910), survival with error-prone exposures; Shepherd 2023 (PMC10525037), multi-wave, Cox model |
| Checked labels plus cheap data in one likelihood for survival | Zeng and Lin 2014 (PMC3960088) |
| Choose where a prediction model is unsure | Zrnic and Candes 2024 (arXiv 2403.03208); OPAL 2026 (arXiv 2606.03211, abstract); Pro-Active Inference 2026 (arXiv 2610.34681, abstract) |
| Two-phase designs for cancer survival with a genomic assay | Chen 2025 (PMC12052069), leukemia; Graziano 2021 (PMC8091513, abstract) |
| Best design for a misclassified yes/no exposure | Lotspeich 2024 (PMC11610482), yes/no outcomes, not survival |

## What may still be open (each item UNVERIFIED as a gap)
1. **Strong effects.** Tao's simple rule uses residuals under no effect (beta = 0). CDKN2A loss in lower-grade glioma may be
   strong. A choice rule for survival that uses the current effect estimate, and P(loss) given signal AND survival, was not
   found. Lotspeich 2024 does this kind of thing for yes/no outcomes, and Shepherd 2023 updates between waves.
2. **Very few checks with a rare label** (about 5 losses in 50 random checks). No paper read here focuses on this.
3. **The CDKN2A application.** No paper found that measures array errors against WGS and then designs which glioma samples to
   re-test for a survival analysis. This would be a new application, not a new method.

## Consequence
- `impact_100_call` must be credited to Tao, Zeng and Lin 2020. It cannot be called our method.
- Before a real test, their design should be run as published (strata, optimised tails) as a rival.
- Weak point of this check: searches used one paper index plus web search. A very recent or unindexed paper can be missed.
