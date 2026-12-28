# GLASS exome assay triage · draft before outcomes

Can same-specimen bulk RNA prioritize primary glioblastoma specimens for DNA confirmation of the GLASSx GATK-derived CDKN2A high-level deletion call? Separate secondary study. No inference of continuous whole-gene absence, functional inactivation or clinical benefit. Preserve [A23-R](trackA_a23_prereg_R_2026-12-12.md) and all previous failures. This draft does not authorize scoring.

## Reference gate

Use the [pinned GLASSx SQL](https://raw.githubusercontent.com/fsvarn/GLASSx/a6eb018aa0902862eb89cc42dc5b61acfae03a70/sql/cnv/cnv_by_gene_gatk.sql) as the proposed definition. Verify provenance against the exact GLASS release before adopting it. It takes a weighted mean of linear ratios over intersecting segments using upper minus lower minus one for each overlap. Preserve the original coordinate convention. The deep cutoff uses the qualifying loss-arm distribution first and falls back to qualifying loss segments. The SQL subtracts two SDs from the relevant mean and clips at zero. Do not infer thresholds from patient outcomes.

Positive means hlvl_call = -2. Other valid calls are negative only if the deep state could have been evaluated. Require one usable CDKN2A row per selected aliquot, finite nonnegative ratio, finite thresholds ordered 0 < deep < deletion <= amplification, positive total overlap weight, verified DNA QC and unambiguous interval mapping. Exclude missing, duplicate, inconsistent or unevaluable calls regardless of sign. Report attrition and site distribution. Reconcile stored labels against the specified caller before analysis through an independent custodian or separately validated implementation. No substitution of thresholded log ratios or alternate callers.

[Artificial checks](../output/trackA_glass_call_fixture_2026-12-28.json) exercise 12 cases. Equality with the deep cutoff does not suffice. Missing or zero deep thresholds can yield ordinary loss. A partial retained region can coexist with a deep call. Tests cover CASE behavior only. The public top-level Synapse table listing exposed [segments](https://www.synapse.org/Synapse:syn69930913), but I could not verify the derived gene calls, arm and segment statistics, or driver reference in that listing. No claim about files elsewhere in the release.

## Design gate

Use [first surgery, grade IV, IDH-wildtype, GBM histology](../output/trackA_glass_exome_2026-12-26.json), independently verified pretreatment and matched primary WXS/RNA portion. One pair per patient. Exclude ambiguous replicates, TCGA and all prior development or test patients, including institutional duplicates. The 71 metadata candidates are an upper bound. Report source exclusions and leave-largest-source-out sensitivity. No label-dependent choice of subset.

Require independent matched RNA workflow evidence before fixing a scorer. [Annotation differences](../output/trackA_annotation_bridge_2026-12-28.json) preclude assuming interchangeable TPM. Never pass renamed values to the frozen scorer. A new adapter or policy requires separate discovery patients and a new pre-outcome lock. Fix all candidate models, original baselines including CNAPE and RCANE, artifacts, QC, feature mapping, power, manifests, thresholds and a single-use guard before evaluation. Missing mandatory baseline blocks comparative claims.

Propose carrying forward the [A23-R utility and incremental gates](trackA_a23_prereg_R_2026-12-12.md) unchanged, including sample and class minimums, exact recall bound, workload and enrichment. Use identical evaluable patients. Report confusion matrix, exact intervals, referral burden and misses, source-stratified sensitivity, calibration and comparisons separately. Any failure stands. No replacement analysis on GLASS. Even a pass applies only to this assay-defined outcome.

## Next evidence needed

Request documentation only, without patient calls. Confirm release-specific gene-call path, thresholds and null handling, whether CDKN2A is in the driver list, and RNA reference version. Separately resolve outcome-free RNA compatibility. Keep GLASS molecular files closed until a final protocol is committed and pushed.
