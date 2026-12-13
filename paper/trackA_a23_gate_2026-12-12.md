# A23 closed at feature feasibility · 2026-12-12

The [annotation audit](../output/trackA_a23_geometry.json) found only ELAVL2 in the right coding flank. The lock requires five observed genes per side. Even perfect detection leaves zero eligible specimens for both the candidate and its same-input comparator. Uniqueness and training-fold detection filters can only remove loci. The common discovery cohort cannot meet the [minimum](../output/trackA_cdkn2a_plan_design_2026-12-11.json).

The [GDC STAR workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) specifies GENCODE v36. Download the audit JSON's source unchanged and run python -W ignore src/trackA_a23_geometry.py PATH_TO_GTF_GZ. The script verifies the archive digest and enumerates all gene biotypes by gene midpoint on chr9.

**Limit.** This establishes a design failure. RNA triage accuracy remains unknown. Neither cohort was opened. No model comparison, threshold, confirmatory test or Integration handoff is justified. Changing windows, gene types or minimum coverage requires a new decision and lock.

## Independent checks

[Live metadata](../output/trackA_a23_recheck.json) reproduced both locked digests with no shared case IDs. The [fixture record](../output/trackA_a23_fixture.json) contains input hashes, runtimes, gene coverage and blockers. CNAPE's published neighbor and STRING feature union supported an artificial glmnet fit. RCANE returned finite CPU output for the overlapping segment using its GBM graph. These checks cover dependencies and artificial schemas only. Patient coverage, nested selection, calibration and comparative performance remain untested. CNVkit and CopyKAT were absent locally. Installing them cannot restore the common cohort. All discovery comparisons stopped before assay access.

Run python -W ignore src/trackA_a23_fixture.py CACHE RSCRIPT with glmnet available. Populate a clean cache from the revisions in the A23 lock. Copy CNAPE data/hg19.v19.mymap.txt.gz as hg19.gz and its CDKN2A STRING TSV by basename. Copy RCANE's segment and gene CSVs by basename and preserve model/model_architecture.py and model/utils_model.py. From Zenodo record 17498269 RCANE.zip save the final 65536 bytes as tail and inclusive byte ranges 2408–10002000 as edge and 183770648–357539000 as checkpoint.range. Use only trusted sources because the checkpoint loads a complete Python model.
