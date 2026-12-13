# Track A handoff · CDKN2A archive triage

**Triage passed. Incremental superiority failed.** Use the [aggregate handoff](../output/trackA_handoff_2026-12-13.json) for sensitivity analysis only. CPTAC discovery PDC000204 and confirmation PDC000446 share GDC processing. Confirmation was spent at `ae62d1c`, with [results](../output/trackA_a23_confirmation/aggregate.json) in `bd9b847`. No reopening or recalibration. The [genome-wide comparator](../output/trackA_a23_benchmarks.md) captured as many losses with fewer referrals.

## Frozen decision

The [locked policy](../output/trackA_a23_release/policy.json) prioritizes raw scores ≥ 0.7161378702752363. The [handoff counts and two-sided exact 95% intervals](../output/trackA_handoff_2026-12-13.json) condition on interpretable same-specimen DNA.

| Measure | Count | Estimate | 95% CI | Main weakness |
|---|---:|---:|---:|---|
| Sensitivity | 29/30 | 96.7% | 82.8–99.9% | One loss deferred |
| Specificity | 24/32 | 75.0% | 56.6–88.5% | Eight negatives prioritized |
| PPV | 29/37 | 78.4% | 61.8–90.2% | Depends on target prevalence |
| NPV | 24/25 | 96.0% | 79.6–99.9% | Too uncertain to omit DNA |

[Workload](../output/trackA_a23_workload.json) for all RNA specimens was **45/75 sent, 30/75 deferred (40.0%)** versus DNA for all. Among evaluable specimens **37/62 were sent, 25/62 deferred (40.3%)**. Mixed calls accounted for 8 prioritized and 5 deferred. Only first-pass tests would be saved. All specimens actually had DNA testing.

[Calibration diagnostic](../output/trackA_handoff_2026-12-13.json) on 62 saved pairs gave **intercept −1.268** (approximate 95% Wald interval −2.280 to −0.256) and **slope 0.413** (0.222–0.604) jointly on logit(raw score). Mean score 62.3% versus observed 48.4%. Scores were too extreme. These are post-test summaries only. Applying them to the scorer would train on the spent cohort.

## Assay and transfer

The [paired manifest](../output/trackA_a23_manifest.json) links one primary GBM specimen per patient. [GDC AscatNGS](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/) WGS, GRCh38 CDKN2A ENSG00000147889, required a unique row with nonnegative integer minimum ≤ length-weighted median ≤ maximum. All zero defines positive. Minimum ≥1 defines negative. Exclude mixed, missing, duplicate or inconsistent rows. [Dispositions](../output/trackA_a23_confirmation/aggregate.json). This endpoint cannot substitute for CDKN2A/B, MTAP loss, or trial eligibility.

[Scorer](../src/trackA_cdkn2a_score.py) at `3eb67a26945eaa4203e712cd82ce86018d9b556a` uses [release](../output/trackA_a23_release/lock.json) `0632b26`. Supply one uncompressed full GDC STAR Counts TSV starting with `# gene-model: GENCODE v36`, with gene_id, gene_name, gene_type, unstranded and tpm_unstranded. From the isolated checkout run

~~~powershell
& "$HOME/20206 science fair/.venv/Scripts/python.exe" -W ignore src/trackA_cdkn2a_score.py "PATH_TO_NEW_STAR.tsv"
~~~

Returns raw_score, threshold and prioritize_for_research_DNA. Reject incompatible inputs. [Synthetic checks](../output/trackA_scorer_fixture.json) establish implementation agreement only. No microarray or other-platform validation.

For simulation use the confusion counts in the [JSON](../output/trackA_handoff_2026-12-13.json). Specify any beta prior separately. Exact confidence intervals are not beta priors. Recompute predictive values under the assumed prevalence. Carry mixed calls as unresolved. No measured control-arm bias or progression effect follows from these data. Track A left TCGA untouched. An ASCAT3 comparison by Integration would change both cohort and reference workflow.
