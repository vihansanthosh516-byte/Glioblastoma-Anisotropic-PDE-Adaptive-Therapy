# Can bulk RNA prioritize glioblastoma specimens for DNA confirmation of CDKN2A loss?

**Yes, for retrospective archive triage in this cohort.** The locked RNA rule prioritized **37 of 62** evaluable specimens, including **29 of 30** with whole-gene zero-copy loss. A random queue of that size would contain **17.9** such specimens on average. Of the **25** deferred, **one** carried the loss. [One-time confirmation](../output/trackA_a23_confirmation/aggregate.json) · [Independent arithmetic check](../output/trackA_a23_readback.json)

**Weakest point.** Both cohorts came from CPTAC with shared GDC processing. The model overestimated loss probability. Its added features also failed to establish superiority. A genome-wide baseline found **29** losses with **35** referrals, missing a different specimen. [Paired comparisons](../output/trackA_a23_benchmarks.md) · [Overlap counts](../output/trackA_a23_readback.json)

[Printable figure](../output/trackA_a23_triage.pdf) · [All methods and cutoffs](../output/trackA_a23_benchmarks.md) · [Aggregate CSV](../output/trackA_a23_benchmarks.csv)

![DNA status of specimens prioritized or deferred by the frozen RNA rule, with selected benchmarks](../output/trackA_a23_triage.png)

## What the result means for an archive

Every specimen actually had DNA testing. The exercise asks which specimens would have reached the front of a queue if only RNA were available. Mixed zero/nonzero segments cannot be excluded from that queue using the reference label in advance. The [workload audit](../output/trackA_a23_workload.json) therefore reports all usable specimens separately from those with an unambiguous endpoint.

| Same-specimen DNA finding | Test first | Test later | Total |
|---|---:|---:|---:|
| Whole-gene zero | 29 | 1 | 30 |
| Minimum of at least one copy | 8 | 24 | 32 |
| Mixed across CDKN2A | 8 | 5 | 13 |
| **Entire RNA queue** | **45** | **30** | **75** |

Across the entire queue the first pass covered **60.0%** (exact 95% interval 48.0–71.1%). Among deferred specimens with interpretable DNA, **1/25** had whole-gene loss (4.0%, exact 95% interval 0.1–20.4%). The wide interval matters. Deferral does not rule out a deletion. No cost saving, clinical safety or treatment effect was measured. [Queue calculations](../output/trackA_a23_workload.json)

## Which decision passed?

Only the discovery-selected rule at the [frozen cutoff of 0.7161378702752363](../output/trackA_a23_release/policy.json) could pass. Higher scores and ties received priority. The [preregistered A23-R criteria](trackA_a23_prereg_R_2026-12-12.md) and [one-time results](../output/trackA_a23_confirmation/aggregate.json) give the following comparison.

| Confirmatory requirement | Required | Observed |
|---|---:|---:|
| Evaluable specimens and minimum per class | ≥50 and ≥15 | 62 with 30 positive and 32 negative |
| Recall | ≥85% | 96.7% |
| One-sided exact 95% lower recall bound | ≥70% | 85.1% |
| Fraction referred among evaluable specimens | ≤80% | 59.7% |
| Recall minus referral fraction | ≥15 percentage points | 37.0 percentage points |
| One-sided enrichment probability under random referral | ≤0.05 | 2.16 × 10⁻⁹ |

The exact test compares uniform subsets of the same size, conditional on the number of positives. Holding referral counts fixed within RNA and DNA workflow versions also gave enrichment (p = 5.08 × 10⁻⁹). Technical versions cannot establish transfer across collection sites. These tests compare to random order. They do not measure superiority over another RNA model. [Stratified results](../output/trackA_a23_confirmation/aggregate.json) · [Independent integer calculation](../output/trackA_a23_workload.json)

The two-sided 95% exact intervals were **82.8–99.9%** for recall, **46.4–71.9%** for referral fraction, **56.6–88.5%** for specificity (75.0%) and **61.8–90.2%** for precision (78.4%). The two-sided interval and the one-sided decision bound answer different questions. [Operating estimates](../output/trackA_a23_confirmation/aggregate.json)

## Where the extra features fell short

[CNAPE's glioma example](https://github.com/WangLabHKUST/CNAPE/blob/a291ce1981edf79933e70e14b923b813295f6aba/example/Example_copy_number_alteration_in_glioma.md) already predicts CDKN2A deep deletion from bulk RNA. [RCANE](https://www.nature.com/articles/s42003-025-08712-6) estimates regional copy-number intensities and evaluated transfer to CPTAC. This study examines a narrower use case, the number of same-specimen whole-gene AscatNGS losses captured at a prespecified first-pass workload rule. The contrasts below use the [same held-out patients and discovery-derived thresholds](../output/trackA_a23_benchmarks.md).

- **CDKN2A alone and CNAPE** each found 28 losses in 32 referrals. Compared with either one, the selected rule added one loss and four negative referrals. The methods had different workloads. [Paired count differences](../output/trackA_a23_workload.json)
- **The sign constraint changed no referrals.** The same-input unrestricted fit agreed with the selected model on every decision. The selected and genome-wide models shared 28 hits and each uniquely found one. [Decision overlap](../output/trackA_a23_readback.json)
- **The separate split-locus model failed the discovery gate.** Its out-of-fold Brier was 0.0294 against 0.0184 for the unrestricted comparator. Even a perfect predictor could exceed the required 0.02 individual margin in only 9 of 87 patients against that comparator. The split model did so in 3. [Development comparisons](../output/trackA_a23_selection.json) · [Margin analysis](../output/trackA_a23_design_stress.json)
- **The ablations also weaken the local explanation.** The split model found 29 losses in 36 referrals. Removing its flanks yielded 29 in 35. Removing tissue context yielded 26 in 30. Both ablations reduced Brier error, and expression-matched nonlocal controls scored 0.0726 versus 0.1271 for the split model. These comparisons test the split model. They cannot isolate a causal effect in the primary model. [Ablations and paired intervals](../output/trackA_a23_benchmarks.md)

### Ranking transferred better than probability calibration

The selected model's ROC area was **0.917** (95% bootstrap interval 0.834–0.978) and average precision was **0.886** (0.756–0.980). Its Brier error rose from **0.0184** in discovery to **0.1529** in confirmation, compared with **0.0793** for CNAPE and **0.0674** for the genome-wide baseline in confirmation. The mean score was **62.3%** against an observed **48.4%**. In the highest score bin the mean prediction was 99.0% and the observed fraction was 77.1%. A high score should not be read as a reliable individual probability. [Discovery and held-out table](../output/trackA_a23_benchmarks.md) · [Calibration bins and bootstrap intervals](../output/trackA_a23_confirmation/aggregate.json)

## What was tested

**Population and endpoint.** The [paired manifest](../output/trackA_a23_manifest.json) links primary tumor specimens from PDC000204 and PDC000446. Each patient appears once, with no overlap between cohorts. [GDC AscatNGS](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/) provides a length-weighted median, minimum and maximum copy number for segments overlapping CDKN2A. All three had to be zero. A valid minimum of at least one defined a negative. This tissue-level whole-genome sequencing call cannot establish loss in every tumor cell.

**Discovery.** Of 98 matched primary specimens, 11 had mixed DNA calls. The remaining 87 included 47 positives and 40 negatives. All nine original comparators ran before the additional models. The pipeline used stratified outer and inner folds with training-only preprocessing and tuning. It selected the constrained rule, which captured 45 of 47 positives among 45 out-of-fold referrals. Discovery data informed model choice and thresholds, so discovery performance can be optimistic. [Discovery QC](../output/trackA_a23_discovery_qc.json) · [Baseline results](../output/trackA_a23_baselines.json) · [Selection](../output/trackA_a23_selection.json) · [Independent replay](../output/trackA_a23_replay.json)

**Rule.** Standardize log-transformed [STAR TPM](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) using discovery parameters. Compare mean CDKN2A, CDKN2B and MTAP expression with the mean of the left and right flank medians. The logistic model adds myeloid and neuronal marker summaries and their interactions with the locus mean. It constrains the flank-minus-locus coefficient to be nonnegative. The [original window](../output/trackA_a23_geometry.json) had only one right-side coding gene. The [discovery RNA audit](../output/trackA_a23_coverage.json) justified widening each side to 0.75–6 Mb before either DNA cohort was opened. A broad deletion can affect that reference too.

**Design change on record.** The [original A23 design](trackA_a23_gate_2026-12-12.md) failed at feature feasibility. The [amendment](trackA_a23_prereg_R_2026-12-12.md) separated archive utility from superiority before discovery DNA access. Discovery selected a buffered threshold targeting 95% recall within a 75% referral budget. The [comparison supplement](../output/trackA_a23_benchmarks.md) also retains the original 90% target for every method. At that original threshold the selected model captured 27 losses in 34 referrals and missed 3. Neither cutoff came from the test results.

**Comparator limitations.** CNAPE was refitted to this endpoint. RCANE used its TCGA checkpoint. CNVkit and CopyKAT used training-only reference adaptations. The [discovery diagnostics](../output/trackA_a23_review.json) report CNVkit smoothing excursions and CopyKAT mixture iteration limits in 19 of 24 fits. The CopyKAT regional bin contained only CDKN2B-AS1. Its [test projection](../output/trackA_a23_confirmation/predicted.json) carried a low-confidence reference warning. The benchmark evaluates these specific implementations.

**Subgroups.** The rule referred 3 of 6 exact single-copy negatives and 5 of 18 exact two-copy negatives. No positive had documented MTAP retention and 3 had unresolved MTAP, leaving the discordant subgroup untested. [Subgroup counts and exact intervals](../output/trackA_a23_confirmation/aggregate.json) The [GDC case audit](../output/trackA_a23_case_fields.json) found no explicit IDH or tissue-source-center annotations. The [combined cohort publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC11337243/) distinguishes IDH-mutant tumors from IDH-wildtype glioblastomas. This analysis retains the source diagnosis. Transfer to FFPE material remains untested.

**Later publication check.** The authors' supplementary tables provided partial IDH1 and pathology annotations after the test had closed. Among the 13 specimens documented as IDH1 R132H-negative, the rule referred 7 and captured all 6 losses. The exact 95% interval for recall spans 54.1–100%. There is no complete IDH-wildtype analysis because this annotation covers a single variant and testing was missing or unperformed in 56 of 75 specimens. Among 56 evaluable specimens that passed the study's expert pathology review, the rule referred 35 and captured 28 of 29 losses. The miss remained. Both checks are descriptive. [All strata and intervals](../output/trackA_a23_annotation_groups.json) · [Linkage and missingness](../output/trackA_a23_annotations.json) · [Methods](trackA_a23_annotation_check_2026-12-13.md)

## Reproducibility and stopping decision

The [release](../output/trackA_a23_release/lock.json) at `0632b26` followed the amendment at `732303b`. The [opening marker](../output/trackA_a23_confirmation/opened.json) at `ae62d1c` preceded assay decoding. The [prediction digest](../output/trackA_a23_confirmation/predicted.json) preceded the DNA calculation. The [readback](../output/trackA_a23_readback.json) reproduced all 15 Brier scores and ROC areas, all 30 referral tables and the primary decision. The [recorded result](../output/trackA_a23_confirmation/aggregate.json) is final. The confirmatory cohort is spent.

Rebuild the public counts, supplement and figure from the repository root with the original checkout's interpreter. These commands read aggregate outputs only.

~~~powershell
$py = "$HOME/20206 science fair/.venv/Scripts/python.exe"
& $py -W ignore src/trackA_cdkn2a_workload.py
& $py -W ignore src/trackA_cdkn2a_benchmarks.py
& $py -W ignore src/trackA_cdkn2a_figure.py
~~~

**Decision.** Archive prioritization passed. Incremental superiority failed. Track A has no full-pass or patient-level Integration claim. Further model development would require fresh validation outcomes.

Data used in this publication were generated by the National Cancer Institute Clinical Proteomic Tumor Analysis Consortium (CPTAC). [Discovery publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC8044053/) · [Combined study](https://gdc.cancer.gov/about-data/publications/CPTAC-3_2024_1) · [PDC attribution](https://pdc.cancer.gov/pdc-docs/usage)
