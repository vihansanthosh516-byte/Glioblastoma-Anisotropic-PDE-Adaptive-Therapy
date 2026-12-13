# A23-R second lock · Release decision before confirmatory access

**Advance the constrained RNA policy for the triage question. Close the incremental superiority claim.** The [registered decision](trackA_a23_prereg_R_2026-12-12.md) is unchanged. The [discovery selection](../output/trackA_a23_selection.json) selected the constrained model at 0.7161378702752363. No second option can replace it on the test cohort. Its unrestricted comparator made the same decisions. The added split-locus proposal failed the original discovery headroom and margin gates.

The [discovery QC report](../output/trackA_a23_discovery_qc.json) retained 87 of 98 matched specimens after 11 mixed DNA exclusions. [Out-of-fold screening](../output/trackA_a23_review.json) referred 45 specimens, captured 45 of 47 positives and missed two. [Independent replay](../output/trackA_a23_replay.json) reproduced every referral. [Complete rehearsal](../output/trackA_a23_rehearsal.json) matched exported regional fits and estimated 50 first-pass referrals among 98 matched cases including the otherwise unobservable mixed group. Repeat that workload diagnostic in confirmation without redefining the endpoint. These are discovery results.

**Weaknesses.** The same development patients informed feature feasibility, model selection and threshold selection. Discovery metrics may be optimistic. The [diagnostics](../output/trackA_a23_review.json) show low-confidence CopyKAT baselines and iteration limits in 19 of 24 fits. Its bin relied on CDKN2B-AS1. CNVkit reported smoothing excursions. Retain both benchmarks with these warnings. The GDC case records checked in development supplied no usable acquisition center code or IDH calls. Use assay workflow strata for a technical sensitivity check. Do not represent these as site strata.

## Frozen inputs and command

The [release lock](../output/trackA_a23_release/lock.json) hashes code, external reference assets, versions, the [paired file manifest](../output/trackA_a23_manifest.json) and all [frozen cutoffs](../output/trackA_a23_release/policy.json). Fitted objects at commit 3d14047 include the trained distribution of order statistics for CNAPE, both regional references, the full feature lists and calibration weights. The remaining RCANE checkpoint and graph are pinned externally as described in the [artifact record](trackA_a23_gate_2026-12-12.md). Use the original checkout interpreter with -W ignore, the isolated worktree as working directory, and the versioned cache.

~~~powershell
$py="$HOME/20206 science fair/.venv/Scripts/python.exe"
$d="$env:TEMP/a23check"
$R="C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
& $py -W ignore src/trackA_a23_confirm.py $d $R verify
& $py -W ignore src/trackA_a23_confirm.py $d $R fetch
& $py -W ignore src/trackA_a23_confirm.py $d $R once
~~~

Only fetch retries prior to opening are allowed. The runner verifies the pushed release and commits a start marker before decoding any assay. It saves a digest of the predictions before reading DNA. A marker means the cohort is spent even after a failure. Interpret the output using the registered test. Never use the confirmatory files for further development.
