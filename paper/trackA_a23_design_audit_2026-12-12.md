# A23 redesign · Scope before discovery RNA access

The user requested a redesign after the [structural failure](trackA_a23_gate_2026-12-12.md). The original failure stands. The question, operational DNA endpoint and distinct patient split remain fixed. An amended design must be pushed before reading any discovery DNA. No access to confirmatory molecular files in this phase.

## Specimen and exposure checks

The new [public file manifest](../output/trackA_a23_manifest.json) reproduces the [locked tuple hashes](../output/trackA_cdkn2a_metadata_2026-12-11.json) and pins GDC UUIDs, file versions, MD5 checksums and analysis revisions. We checked all PDC primary rows, same-sample aliquot links and uniqueness across cases, specimen aliases, files and MD5s. The original last-row PDC lookup omitted a primary specimen outside the confirmatory roster. That case stays excluded. No original pair was displaced. Workflow revisions differ even within cohorts. Check subgroup drift without using workflow version as a predictor.

At commit 56c1832 a case-insensitive tracked-source search for CDKN2A, AscatNGS or gene-level copy number identified the metadata and planning scripts and a synthetic log-ratio feature in src/multiomic_fusion.py. No prior evaluation on this outcome was found. This audit cannot establish the contents of all external caches. Earlier use of CPTAC for other questions and RCANE's published CPTAC evaluation prevent a blanket claim of never-studied patients. Use the TCGA checkpoint only.

## Permitted feasibility work

Use discovery STAR files only to check integrity, schemas, marker presence, expression detectability and the coverage of published tools. Use GDC [GENCODE v36](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) and report bilateral coverage as distance grows. For a replacement bilateral feature, keep the inner exclusion zone, require the original minimum on each side, and stop before the centromere. Do not call distant 9p genes immediate neighbors. Evaluate whether an arm reference can survive missing genes and training-fold thinning. Keep actual reference selection within training folds. Do not infer any biological accuracy from these checks.

Check the old constrained model for identity with its unrestricted comparator, and assess whether any possible predictor can beat a well-calibrated baseline for a majority by the original Brier margin. A changed scientific claim must be distinguished from the original all-comparator hurdle. No threshold or test-set rule may be selected from confirmatory data.
