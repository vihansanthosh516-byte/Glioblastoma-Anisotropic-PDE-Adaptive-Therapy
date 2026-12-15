# Track A · v1 stopped before lock

**Decision.** Retire the proposed fusion. The [score sheet](../output/trackA_finish_gate_v1.json) records clinical relevance 6, novelty 3.5, data feasibility 2, statistical validity 6.5, bias control 7 and presentability 5 out of 10. These are separate fresh AI reviews requested with GPT-6 Luna. They are judgments about a draft, with no claim of human peer review. The [red team](../output/trackA_review_v1_red_team.json) independently found ten issues. No tag, candidate fit or confirmation.

## The mathematical correction

The [original draft](trackA_finish_plan_v1_2026-12-13.md) overstated a converse. Factorization implies equality of the averaged product and product of averages for every compatibility vector. Equality for one vector does not imply factorization. In a [finite counterexample](../output/trackA_finish_v1_audit.json), equally likely paired states (0,0), (1,1), (2,2) have joint probability 1/3 for the first pair versus a product of marginals of 1/9. Yet nonconstant gene weights (1/4, 1/2, 3/4) and (3/4, 1/4, 3/4) yield exactly 7/24 by both rules. The zero log contrast is genuine. These are mathematical examples, with no biological measurements.

Write I, J and G for the respective log odds after centering. Then uI + v(J−I) + wG = (u−v)I + vJ + wG. Nonzero scaling can be absorbed by the coefficient transformation. The [exact-arithmetic check](../output/trackA_finish_v1_audit.json) obtains the same logits on 363 constructed vectors. Under example standardizations the usual penalties differ, 7/4 against 41/32. Applying the inverse change of basis inside the penalty recovers 7/4. Identical logits with different fitted penalties cannot establish a new predictor class. This argument does not establish that the standalone joint score is useless.

## Data and readiness

The [aggregate split exercise](../output/trackA_finish_v1_audit.json) uses the [discovery counts](../output/trackA_finish_boundaries.json), without patient records. One balanced nesting of 5, 4, 4 and 4 folds has as few as 3 mixed cases and 32 people in a deepest training split. This rules out an automatic absent-class failure for that count allocation only. The effective evidence for rare configurations is thin. No effect, calibration or joint power was estimated.

The [additional index searches](../output/trackA_finish_template_search.json) provide totals for 18 queries. The [screen](../output/trackA_finish_template_screen.json) retrieved 74 distinct PubMed records and walked the two longer OpenAlex queries to 142 and 337 unique IDs within each. Search overlaps remain. Title and abstract flags are triage only. [Virtual CGH](https://pmc.ncbi.nlm.nih.gov/articles/PMC3086850/) already fits paired expression and copy measurements and predicts new copy profiles with a hidden Markov model. [Earlier mixtures](https://pubmed.ncbi.nlm.nih.gov/20170400/) and [CNAPE](https://pubmed.ncbi.nlm.nih.gov/31581092/) further constrain novelty.

## Required response to review

| Concern | Disposition | Remaining limitation |
|---|---|---|
| [Relevance](../output/trackA_review_v1_clinical_relevance.json) and [data](../output/trackA_review_v1_data_feasibility.json) | Stop the assumed half-batch as an assertion about practice. Seek an actual workflow, approved material, denominator, costs, assay coverage and independent roster. | [Public evidence and outreach](trackA_blockers.md) establish no powered site. |
| [Novelty](../output/trackA_review_v1_novelty.json) and red-team issues 3, 5, 6, 10 | Correct the implication and change of basis, quantify sparse folds, withdraw the fusion claim. | No incremental benefit tested or implied. |
| [Statistics](../output/trackA_review_v1_statistical_validity.json) and red-team issues 2, 4, 8 | Separate failed attempts from the assay label. Drop ordinary bootstrap tests of discrete rank gains. Design finite-queue checks and distinguish them from population inference. | No joint power estimate follows from isolated calibration simulations. |
| [Bias](../output/trackA_review_v1_bias_honesty.json) and red-team issues 1, 7, 9 | Require signed-off input eligibility, assay agreement, deterministic ties, a closed comparator registry, separation of custody and versioned access receipts. | These requirements are unresolved at this stage. |
| [Presentability](../output/trackA_review_v1_presentability.json) | Report every stopped route and its strongest counterexample. Preserve the whole-gene target. | A design critique cannot confirm an empirical win. |

Reproduce offline with project Python using **-W ignore** on [the count and algebra checks](../src/trackA_finish_v1_audit.py) and [the review validator](../src/trackA_finish_reviews.py) with argument 1. Repeating the [title screen](../src/trackA_finish_template_screen.py) queries live databases and can change metadata.
