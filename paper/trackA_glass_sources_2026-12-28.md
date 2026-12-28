# GLASS assay provenance · December 28, 2026

**The release lists gene calls. The documented gene table alone cannot identify all evaluable negatives.** This updates the [draft](trackA_glass_assay_protocol_2026-12-28.md). No patient values, including gene-call rows and expression matrices, were accessed.

## What changed

The [current release directory](https://www.synapse.org/Synapse:syn26465623) lists [variants.gene_copy_number.csv.gz](https://www.synapse.org/Synapse:syn69962258). The [data dictionary](https://www.synapse.org/Synapse:syn17038081/wiki/585717) names the aliquot, gene symbol, high-level call and weighted copy ratio. The [audit](../output/trackA_glass_sources_2026-12-28.json) verifies the filename, identifiers, source hashes and fields. The file contents remain sealed. Gene availability can vary by aliquot. A missing CDKN2A row cannot be treated as negative.

The [fourth-release preprocessing repository](https://github.com/verhaaklab/glass-idh/tree/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline) contains the same [gene SQL](https://github.com/verhaaklab/glass-idh/blob/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/sql/cnv/cnv_by_gene_gatk.sql) as the [older code](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/sql/cnv/cnv_by_gene_gatk.sql). Content matching supports the method. It does not certify the exact export, gene selection or threshold availability for an individual sample.

A high-level deletion is coded −2 and represents a relative, assay-defined call. The [curator explanation](https://www.synapse.org/Synapse:syn17038081/discussion/threadId=9880) describes segment weighting and individual thresholds. No per-aliquot deep cutoff is listed among the documented gene fields. Published [segment](https://github.com/verhaaklab/glass-idh/blob/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/sql/cnv/recapseg_postgres.sql) and [arm](https://github.com/verhaaklab/glass-idh/blob/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/sql/cnv/taylor_aneuploidy.sql) code are available. A custodian-supplied eligibility indicator or a validated reconstruction on compatible inputs remains necessary. Thresholds and raw ratios must stay on the blinded DNA side.

## Next metadata check

For the [candidate cohort](../output/trackA_glass_exome_2026-12-26.json), join the [DNA QC table](https://www.synapse.org/Synapse:syn69930911/tables/) to the DNA aliquot and [RNA QC table](https://www.synapse.org/Synapse:syn69930928/tables/) to the RNA aliquot. Require explicit allow for all documented exclusion flags on both sides. Report missing, review and blocked counts. No reclassification based on scores. The [curator](https://www.synapse.org/Synapse:syn17038081/discussion/threadId=15416) cautions that surgery order alone cannot certify pretreatment. QC alone cannot establish independence.

## RNA

The [current recipe](https://github.com/verhaaklab/glass-idh/blob/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/snakemake/kallisto.smk) uses fastp, kallisto and library-specific strand handling. The [gene aggregation](https://github.com/verhaaklab/glass-idh/blob/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/sql/expression/gene_tpm.sql) sums transcript TPM by mapped gene symbol. The index is configurable. Confirm the exact release annotation and transcript map. The [GDC STAR workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) is different. No approved conversion is implied.

Run the [audit](../src/trackA_glass_sources.py) with the project interpreter. Use --refresh to replace the local public documentation cache. The audit never calls assay download or query endpoints.
