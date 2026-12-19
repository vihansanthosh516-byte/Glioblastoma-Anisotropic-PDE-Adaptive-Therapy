# G-SAM before the custodian reply · 2026-12-19

**Hold the outcomes.** The [blinded join](../output/trackA_gsam_schema_2026-12-18.json) yields at most 157 R1 patient aliases with RNA, including 127 with a single DNA file and RNA run. Neither group is verified eligible. Keep multiple runs pending provenance. Do not silently drop them or prefer whichever has higher scores.

## Independent RNA obstacle

[Hoogstrate et al., STAR Methods](https://orca.cardiff.ac.uk/id/eprint/157878/1/PIIS1535610823000478.pdf#page=20) describe STAR alignment on hg19 with GENCODE v31lift37, deduplication and stranded featureCounts. The [frozen scorer](../src/trackA_cdkn2a_score.py) takes the [GDC workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) unstranded counts and TPM with GENCODE v36. The [artificial preflight](../output/trackA_gsam_preflight_2026-12-19.json) accepted a synthetic complete table, rejected five malformed or incompatible examples and verified a 37-gene predictor behind a 60,572-row input check. An annotation tag alone cannot certify upstream processing.

The [EGA RNA dataset](https://ega-archive.org/datasets/EGAD00001007860) has controlled access. First determine whether the study team already has compatible quantification or could run matching GDC processing locally with approval. Confirm read layout, trimming, alignment and counting options, reference release, stable IDs and specimen-level file provenance. Request no reads by email. No application submitted. Do not relabel the count matrix or approximate the missing unstranded TPM. Matched processing would still leave FFPE transfer uncertain.

## Triage feasibility, not a new lock

[Planning output](../output/trackA_gsam_preflight_2026-12-19.json) enumerates 36 synthetic scenarios under independent binomial sampling using the [earlier utility criteria](trackA_a23_prereg_R_2026-12-12.md). At hypothetical 50% prevalence, 90% sensitivity and 75% specificity the chance of meeting that rule is 72.4% with 50 eligible patients and 90.3% with 127. This includes class-count failures. The denominator is evaluable patients after QC. The calculation does not model ascertainment, partial gene coverage, site clustering, calibration or superiority. It is neither a performance forecast nor justification for spending a cohort.

[Artificial interval cases](../output/trackA_gsam_preflight_2026-12-19.json) exercise whole-gene coverage, one-base retained fragments, gaps, overlaps, low confidence and noninteger values. Only an independently validated DNA source may supply integer states. The fixture cannot turn relative ratios into reference labels. Keep the [original failures](trackA_a23_result_2026-12-13.md) closed.

## Route the reply

- **Relative ratios only.** Ask whether an independent assay or blinded study-side adjudication can resolve the entire gene with documented uncertainty. Without one, close this cohort for the exact endpoint. Additional bins alone cannot solve it.
- **Absolute calls available.** Get workflow version, purity/ploidy handling, validation evidence, coordinate convention, coverage and low-confidence definitions. Confirm how partial losses and unobserved sequence are handled. Keep all outcome values sealed.
- **Matching available.** Require pretreatment primary status, a unique patient key, same block or isolation, batch and replicate map, exclusions for unverified -new samples, usable RNA and DNA QC. Ask for aggregate attrition through the intersection only. Resolve discrepancies with study staff. Preserve a paper trail of permitted use and any overlap.
- **All inputs feasible.** Before scoring, define the precise scientific contribution and comparators, check power for that claim, and freeze a new protocol with hashes, rules and a one-time guard. No new method claim follows from reusing this scorer. PDC000446 remains spent. TCGA remains reserved.

### Optional follow-up for Vihan to send only if RNA processing remains unclear

Dear Dr. Hoogstrate,

I noticed the published G-SAM workflow used hg19 and stranded featureCounts. Our frozen research model expects GDC-style GRCh38 STAR unstranded counts and TPM with GENCODE v36. Do compatible files already exist, or would an approved study-side reprocessing route be possible? I only need to know what is feasible at this stage. No patient files are needed.

Thank you,
Vihan
