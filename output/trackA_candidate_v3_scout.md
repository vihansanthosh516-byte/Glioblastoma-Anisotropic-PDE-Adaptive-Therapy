# Track A · candidate v3 scout

**Disposition: no credible route to lock yet.** Exon-resolved RNA is a plausible feature to examine for partial-loss ambiguity. No evidence here shows an actionable improvement over existing predictors. Independent validation remains unavailable.

## Candidate

Keep the exact endpoint: whole-gene CDKN2A zero copies in tumor DNA. For a bulk RNA archive with available aligned reads, compare a prespecified predictor using uniquely mapped exon 1α, exon 1β and shared-exon junction counts, adjusted for usable depth and technical coverage, against the gene-total and genome-wide predictors. Track missing or low-information junctions explicitly. Ask whether the extra pattern improves the number of whole-gene losses confirmed at the same real DNA attempt budget. Keep mixed DNA lesions in the nonzero class and show them separately. Any uncertainty flag could route a case to DNA confirmation only if that changes a documented queue decision and improves the declared outcome.

This redesign changes the available measurements, unlike another allocation objective on the same scores. It also adds a substantial access requirement. Gene-level matrices cannot recover junction counts. No eligible archive has been shown to provide suitable reads, a real constrained queue, or matched full-gene DNA states. Do not assume that partial lesions always produce differential junction expression.

## Closest prior art

- [cis-X](https://pmc.ncbi.nlm.nih.gov/articles/PMC7679232/) reports a melanoma CDKN2A exon 1β deletion with near-null ARF expression and retained p16 expression. This directly anticipates the proposed feature. It does not validate a bulk GBM whole-gene triage policy.
- [Spatial CNS tumor prediction](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864981/) predicts CDKN2A/B loss from spatial transcriptomic neighborhoods and reports limitations of inferred CNV for focal events. Its spatial input and target differ from the proposed bulk whole-gene decision.
- [Targeted or total RNA isoform outliers](https://pmc.ncbi.nlm.nih.gov/articles/PMC10488324/) uses exon junctions to identify genomic variants, including a partial NOTCH1 deletion. It supports the general approach and limits novelty.
- [CNAPE](https://pubmed.ncbi.nlm.nih.gov/31581092/) and the [existing frozen benchmarks](trackA_a23_benchmarks.md) already establish strong expression-based comparators. The split-locus controls also constrain claims of added value. The spent confirmation cannot select a new model.

Individual web searches on 2026-12-14 returned the following distinct search references in short responses. These are displayed references, including duplicate versions of papers, and are not database hit totals. A direct Europe PMC count request timed out.

| Query | Returned references |
|---|---:|
| CDKN2A exon isoform RNA sequencing homozygous deletion prediction glioma | 14 |
| CDKN2A exon 1 beta deletion RNA sequencing cis-X | 16 |
| RNA sequencing copy number prediction exon level CDKN2A partial deletion | 17 |

## Falsifier and limits

Construct two hypothetical specimens with identical observed bulk RNA counts at every chosen exon and junction, including identical background from normal cells. In one, tumor DNA has whole-gene zero copies. In the other, tumor DNA retains CDKN2A but is transcriptionally silent. Both can produce the same observed RNA. A deterministic exon predictor gives the same score and cannot distinguish these states. This falsifies a guarantee that junction coverage resolves whole-gene status. It does not rule out predictive utility in a particular population.

The useful empirical falsifier would be a discovery-only, patient-separated comparison against gene-total, genome-wide and established copy predictors at identical capacity. Predeclare a partner-supported minimum gain in confirmed whole-gene losses and an allowable failure rate. Fail if the candidate cannot exceed the strongest comparator by that margin, if its apparent gain depends on excluding mixed cases, or if read quality or site shifts erase it. This check has not been run. A synthetic construction cannot establish population performance.

## Conditions to continue

1. Establish availability of compatible RNA reads or audited junction counts, same-tissue purity-aware full-gene DNA references, and permitted use. Keep existing spent and reserved cohorts closed.
2. Confirm a real archive queue, capacity, cost, turnaround and the research decision affected by a changed selection. Check whether the added measurements cost more than the decision is worth.
3. Specify mapping, annotation, depth and failure rules before fitting. Use discovery-only nested validation with equal tuning and the strongest comparators. Require a material gain on the same endpoint and budget.
4. Obtain a distinct independent roster and outcome-blind power assessment before any confirmation. If these conditions fail, retain the feature idea as exploratory and report the gap.

The [yield-loss replay](../paper/trackA_profile_opportunity_result_2026-12-14.md) found 38 losses versus 42 for highest-risk-first with one allowed failure. Its post-hoc ceiling left little width gain at equal observed yield. That result gives no evidence that exon features recover the lost yield. No cohort data, sealed results, contacts or new analysis were used for this scout.
