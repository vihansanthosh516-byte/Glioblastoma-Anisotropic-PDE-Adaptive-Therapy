# A23-R · Publication annotation check

This is a **post-test descriptive analysis**. The primary result was public in the project at `bd9b847` before these tables were retrieved. Keep the original cases, probabilities, threshold and conclusions. No new p-values, models, tuning or secondary pass criteria.

The [GDC fields](../output/trackA_a23_case_fields.json) lacked an explicit IDH or collection-site annotation. Use the combined study's [clinical Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11337243/#SD2) and [somatic Table S5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11337243/#SD6). The [inventory](../output/trackA_a23_annotations.json) pins the source files, coverage and discrepancies. Join unique prospective primary records by exact case digest and study. Expand abbreviated parent aliases and verify that every locked test specimen is included. Join S5 by preferred sample name. No new exclusions.

- Report the clinical **IDH1 R132H** field separately as negative, positive, not performed or missing.
- Report the somatic **IDH1** field as missense or blank. Blank is not evidence of wild type. The [cohort publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC11337243/) describes both R132H and R132C. Neither table establishes full IDH1/IDH2 wild type for the whole series.
- Report **expert pathology review** pass and fail as an additional exploratory check of specimen quality. Keep both in the primary analysis.

For each field partition the saved test decisions, count all queue entries and mixed calls, then summarize recall, referral fraction and specificity on evaluable cases with exact intervals. Reconcile every partition against the [original totals](../output/trackA_a23_confirmation/aggregate.json). No patient-level exports. Discovery is coverage only. The [one unmatched discovery parent set](../output/trackA_a23_annotations.json) concerns the ancillary publication link. The same-specimen RNA and DNA links come from the separate [frozen GDC manifest](../output/trackA_a23_manifest.json).

Run `src/trackA_cdkn2a_annotations.py SUPPLEMENT_FOLDER` with the original interpreter and `-W ignore` to reproduce the inventory. Adding `--saved-run CACHE` checks the [existing readback](../output/trackA_a23_readback.json) and uses only the original saved probabilities and endpoint masks. No raw assay access.
