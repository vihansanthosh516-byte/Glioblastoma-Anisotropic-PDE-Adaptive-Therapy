# Track A focus plan · Flag CDKN2A zero-copy calls from bulk GBM RNA

**Question.** Can a compact RNA score identify primary glioblastomas with a DNA-assay call of **zero copies across CDKN2A** more reliably than published RNA-based copy-number inference and simpler expression scores?

**Use.** Prioritize archived RNA-only tumor samples for confirmatory DNA testing and reduce uncertainty when interpreting retrospective molecular studies. The output would be a specimen-level probability of this DNA call. Clinical decisions require a validated clinical assay.

**Status.** Sole Track A priority. The [A23 preregistration](trackA_solve_gates_2026-12-11.md#a23--cdkn2a-zero-copy-rna-triage--locked-2026-12-11) governs execution. The [outcome-blind file check](../output/trackA_cdkn2a_metadata_2026-12-11.json) verified **98 discovery** and **75 confirmatory** patients with matched primary-specimen RNA and DNA files and no shared case ID. These are upper bounds before assay QC. Development and confirmatory molecular values for this question remain unopened. The existing [Track A candidate ledger](trackA_restart_candidates_2026-12-11.md) records why the earlier ideas closed.

## Define the label once

Use the same GDC **AscatNGS gene-level absolute copy-number** workflow for both cohorts. Identify CDKN2A by stable Ensembl gene ID and verify its gene symbol and annotation build. Define a positive when the weighted median, minimum and maximum overlapping-segment copy numbers all equal zero. Define a negative when the minimum is at least one and the fields are valid and internally consistent. Exclude no coverage, contradictory rows, and mixed zero/nonzero segments. Keep a count of exclusions. Report single-copy cases as a prespecified challenge subgroup. This is an operational tissue-level DNA call. The assay cannot establish that every malignant cell carries the deletion. [GDC copy-number pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/)

Use the primary specimen match recorded by the [live metadata inventory](../output/trackA_cdkn2a_metadata_2026-12-11.json). Collapse sample aliases only when the RNA and DNA file IDs agree. Exclude ambiguous linkage and documented reuse of any potential confirmatory outcomes. Pin source IDs, versions, manifests and content hashes in the lock. Retain the source glioblastoma diagnosis. If an independent IDH annotation is available, report an IDH-wildtype sensitivity analysis under fixed rules. Do not infer IDH status from the RNA score.

## Make the novelty claim falsifiable

General RNA-based copy-number inference already exists. The narrower hypothesis is that **agreement across nearby affected genes, measured against local expression and tissue context, improves recognition of whole-gene zero-copy CDKN2A**. MTAP and CDKN2A/B can be retained or lost differently when the deletion boundaries differ. This motivates the neighborhood score and the falsification checks. [RCANE](https://doi.org/10.1038/s42003-025-08712-6), [CDKN2A/B and MTAP deletion boundaries](https://pubmed.ncbi.nlm.nih.gov/41802222/)

Before lock, finish the exact-endpoint novelty search across PubMed, bioRxiv, arXiv, Google Scholar and GitHub. Read the closest full texts, including RCANE, CaSpER, the MTAP/CDKN2A/B studies and the spatial diagnostic classifier. Direct Google Scholar access returned HTTP 403. Try an independent search route and record the coverage gap if it persists. If prior work already benchmarks this exact event with an equivalent local-control model and external patients, treat it as replication and move to the next question. [CaSpER](https://doi.org/10.1038/s41467-019-13779-x), [Spatial CNS diagnostic classifier](https://doi.org/10.1038/s43018-024-00904-z)

### Comparator suite

The preregistration incorporates CNAPE, CNVkit and CopyKAT in the final nine-comparator suite. The outline below records the original plan.

- Class prevalence from training patients.
- CDKN2A RNA only.
- CDKN2A, CDKN2B and MTAP RNA with regularized logistic regression.
- Published-style regional expression segmentation or smoothing on the same expression-only input.
- Unconstrained regularized logistic regression on the exact local and context features available to the candidate.
- Genome-wide expression model with feature selection and calibration inside the training folds.
- Published RCANE GBM inference, with its locus score calibrated to the zero-copy label using discovery patients only.

Pin RCANE code, weights and preprocessing, and verify CPU inference before trusting the comparison. Start with the [public RCANE repository](https://github.com/HowardGech/RCANE) and [versioned model archive](https://zenodo.org/records/17498269). Compare published methods that can use the finalized input. List reasons for any exclusion. Methods requiring aligned RNA reads or allele fractions get a separate input inventory. If a credible expression-only competitor cannot run, solve that implementation blocker or pause the all-baseline claim. Include a high-quality diagnostic IHC study in the prior-art context when its assay is unavailable on the same cohort. [p16 and MTAP IHC evaluation](https://pubmed.ncbi.nlm.nih.gov/37032198/)

### Candidate

Predefine the CDKN2A neighborhood from the RNA annotation release. Use inside-locus markers including CDKN2A, CDKN2B and MTAP and flanking gene controls selected by a fixed genomic-window rule. Define separately the raw locus expression, the local-versus-flank deficit, and myeloid/neural expression context. Use a small penalized model with a directional constraint on the locus deficit and fixed context interactions. Freeze feature definitions, missingness and hyperparameter ranges before fitting. No DNA intensity, purity, clinical label, site identity or MRI enters the RNA predictor.

Check the proposed mechanism with the unconstrained same-input baseline, a locus-only ablation and an expression-matched nonlocal control. Measure errors among single-copy cases and, when orthogonal annotations permit, among CDKN2A-zero/MTAP-retained cases. Report subgroup sample sizes and uncertainty. Evidence for the mechanism requires these checks. Holdout performance alone establishes predictive behavior under this protocol.

## Pass all three gates

Thresholds and design assumptions below are generated in the [planning output](../output/trackA_cdkn2a_plan_design_2026-12-11.json).

| Gate | Rule |
| --- | --- |
| Data and headroom | Require at least **60** discovery and **50** confirmatory patients after QC, with at least **15** of each class in each set. Before touching the confirmatory outcomes, run patient-level out-of-fold development scores for all baselines. Stop if the best Brier score is at or below **0.02** or if the candidate fails to improve mean Brier by **0.02** against every baseline and to beat each baseline by more than that margin for a majority of development patients. |
| Positive and distinct | In the single confirmatory run, require at least **0.02 lower mean Brier score** than every comparator and a one-sided exact paired sign-test p-value **≤0.05** against each. Count gains at or below the margin as losses. Use an intersection–union claim for beating all comparators. Report discrimination, calibration, case counts and uncertainty with the scores. |
| Useful for archive triage | Choose the referral threshold using out-of-fold development predictions to reach **90%** recall while minimizing referrals. Freeze the threshold. On confirmatory, require **at least 85% recall**, a one-sided exact lower recall bound **at least 70%**, and **no more than 80% referred**. Report missed zero-copy cases and observed tests avoided. Compare those outcomes against existing scores under the same development threshold-selection rule. |

The power checks use exact binomial tails for the sign test and enumerate binomial counts for referral operating characteristics. Strong assumed gains are testable at the expected cohort size. Small gains may be inconclusive. The planning distribution is a hypothetical design calculation. Use discovery only to decide whether headroom warrants spending the confirmatory set. If development fails, record the result and close this question. If confirmatory fails, preserve the result and treat the set as spent.

## Execution order and lock

1. **Metadata and dependencies.** Verify file-to-specimen matching, remaining available labels, matrix schema and the ability to execute every material comparator. Use a synthetic fixture or a development-case schema check without exposing outcomes before preregistration. Finish the novelty inventory.
2. **First lock.** Write the frozen protocol in the Track A gates file and commit and push it before reading outcome values. The A23 preregistration is the authoritative lock.
3. **Development.** Use only the discovery cohort. Run strong baselines first. Use patient-level folds with site-aware diagnostics and calibration fitted inside training folds. Build the fixed candidate only when the baselines leave room.
4. **Second lock.** Commit and push the code, fitted artifacts, frozen thresholds, baseline configuration, input manifests and execution command. Keep a single-use test entry point that checks the lock and records that the outcome was opened.
5. **One confirmatory run.** Inspect eligibility and evaluate under the frozen rules. Treat site and molecular subgroups as diagnostics unless prespecified. Write the result with the weakest point beside each headline and generated outputs behind every number.
6. **Track handoff.** If all gates pass, publish `paper/trackA_SOLVED_<date>.md` and a versioned Track A output JSON with the endpoint, operating threshold, calibration and performance uncertainty. If a gate fails, log the decision and advance a distinct candidate.

## Integration gate

**Track A output.** A model version, an explicitly defined DNA endpoint, calibration on held-out primary specimens, sensitivity and specificity with intervals, missingness, failures and limits by cohort. Keep the integration handoff aggregate and de-identified.

**Track B and Track C connection.** Integration can first ask in simulation whether a molecular signal with these measured error ranges adds information to Track B’s MRI forecast. Compare MRI alone against MRI plus the Track A signal in Track C’s simulator. Stress-test weak dependence, missing samples and altered prevalence. Report any improvement as simulation.

**Patient-level integration.** Require a separate matched cohort with the molecular assay and dated MRI from the same patient, specimen-to-scan timing and independently measured outcomes relevant to the model. Establish incremental signal over MRI alone and control leakage before making patient-level claims. A treatment-policy claim requires separate evidence linking the biomarker to outcomes under the relevant actions.

**Weakest point.** Both proposed cohorts come from CPTAC and share GDC processing. They can test transfer across cohorts from that program. Generalization to FFPE archives, other sequencing workflows and pathologist-defined clinical cases needs separate validation.