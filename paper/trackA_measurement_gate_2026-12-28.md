# GLASS measurement decision

Hold the patient test. The same-read RNA comparison remains incomplete. The independent DNA requirement remains unmet even if the RNA comparison succeeds.

## RNA reference check

[Reference audit](../output/trackA_annotation_bridge_2026-12-28.json) compares the primary predictor stable IDs between [Ensembl release 75](https://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz) and [GENCODE v36](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz). Pass these compressed files in order to the annotation script. All 37 IDs are present. SAXO1 and HACD4 were named FAM154A and PTPLAD2. Exon union lengths differ for 32 genes and transcript counts differ for 20. These are reference differences across assemblies. They cannot predict expression disagreement or referral changes. Gene symbol replacement cannot establish comparability. The frozen input contract still rejects kallisto.

Neither STAR nor kallisto was on the Ubuntu PATH. No read processing was attempted after the DNA feasibility check. A future comparison needs identical independent reads processed both ways, a separately specified research adapter, patient-level paired uncertainty and prespecified tolerances. Keep the [candidate RNA datasets](trackA_technical_search_2026-12-26.md) separate.

## DNA sufficiency

[Exon-only counterexample](../output/trackA_exon_observability_2026-12-28.json) uses the same GENCODE file as its only argument. Within the 27,550 bp gene span, all annotated exons together cover 3,885 bp. The longest intervening gap spans 14,473 bp. Deleting everything versus retaining just that interval yields identical hypothetical exon observations with different whole-gene truth. This does not estimate GLASS errors or reproduce its capture kits. Off-target evidence and segmentation can add information. The locked reference is itself a workflow-defined call.

[Independent comparison](https://academic.oup.com/noa/article/8/1/vdag169/8722956) evaluated exome, array and FISH in meningioma. Sparse positives limit reliability. It cannot certify uninterrupted whole-gene deletion for GLASS glioblastoma. [Internal overlap](../output/trackA_glass_exome_2026-12-26.json) also cannot establish that claim. Reopen only with validated matched DNA evidence. No endpoint change, no outcome access and no model performance result.
