# A23 closed at feature feasibility · 2026-12-12

The [annotation audit](../output/trackA_a23_geometry.json) found only ELAVL2 in the right coding flank. The lock requires five observed genes per side. Even perfect detection leaves zero eligible specimens for both the candidate and its same-input comparator. Uniqueness and training-fold detection filters can only remove loci. The common discovery cohort cannot meet the [minimum](../output/trackA_cdkn2a_plan_design_2026-12-11.json).

The [GDC STAR workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) specifies GENCODE v36. Download the audit JSON's source unchanged and run python -W ignore src/trackA_a23_geometry.py PATH_TO_GTF_GZ. The script verifies the archive digest and enumerates all gene biotypes by gene midpoint on chr9.

**Limit.** This establishes a design failure. RNA triage accuracy remains unknown. Neither cohort was opened. No model comparison, threshold, confirmatory test or Integration handoff is justified. Changing windows, gene types or minimum coverage requires a new decision and lock.
