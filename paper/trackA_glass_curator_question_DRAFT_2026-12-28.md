# Question for the GLASS Synapse forum (POSTED by Vihan 2026-12-28, about 09:50 PT)

Where: https://www.synapse.org/Synapse:syn17038081/discussion (new thread). Vihan posts it. No patient values asked for or shared.

---

**Title:** How high-level deletion calls and blank calls work in variants.gene_copy_number

Hello,

I am a student doing independent computational research with the GLASS data. Before I open any molecular files, I would like to check how the gene-level copy number calls in the current release (variants.gene_copy_number.csv.gz, syn69962258) are built. I am only asking about documentation, not about any sample.

1. Is the per-aliquot cutoff for a high-level deletion (hlvl_call = -2) stored anywhere in the release? If not, is there a field that says whether a -2 call could have been made for that aliquot?
2. If an aliquot had no qualifying loss arm or loss segment to set its cutoff, what does hlvl_call show for it (NA, 0, -1, or no row)?
3. Is every gene, including CDKN2A, present for every aliquot, or does the gene list change by aliquot?
4. Is the gene SQL in verhaaklab/glass-idh at commit 6bdd729 (preprocessing_pipeline/sql/cnv/cnv_by_gene_gatk.sql) the exact code used for this release?
5. Which GENCODE or Ensembl release and transcript-to-gene map was used for the kallisto index behind the release's gene TPM table?

Thank you for making this data available.

Vihan Santhosh
