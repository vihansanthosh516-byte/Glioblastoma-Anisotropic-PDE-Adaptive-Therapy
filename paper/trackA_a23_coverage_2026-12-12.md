# A23 · Discovery RNA feasibility

**Use the 0.75–6 Mb interval on each side as a 9p arm reference.** The [coverage audit](../output/trackA_a23_coverage.json) shows why. Among the tested integer outer limits this is the shortest that guarantees at least five coding genes per side. The guarantee holds across any discovery training subset of at least 32 patients. The left side supplies at least 15 and the right at least 11. All 98 discovery RNA files passed the measurement checks. Confirmatory coverage remains unknown.

Each guaranteed gene had at most six zero TPM values in the whole discovery matrix. Even putting all six in the smallest training split gives at least 26 detections in 32. The smaller split arises from the [planned cohort minimum](../output/trackA_cdkn2a_plan_design_2026-12-11.json) under nested five-by-three folds. This proof concerns expression coverage. It provides no evidence that these genes have normal DNA dosage. A broad arm loss could reduce expression on both sides. Flank selection must still use each training fold alone.

The same [output](../output/trackA_a23_coverage.json) lists unambiguous symbol matches to the published RCANE and CNAPE maps. Gene renaming across annotation releases affects CNAPE. Check stable Ensembl links before relying solely on symbol matches. A missing input to a published predictor cannot be imputed from its DNA label.

Reproduce with the original interpreter and the cache containing the [pinned GTF](../output/trackA_a23_geometry.json) and [RCANE map](../output/trackA_a23_fixture.json). Run src/trackA_a23_rna.py CACHE and then src/trackA_a23_coverage.py CACHE with -W ignore. The fetcher checks the [manifest](../output/trackA_a23_manifest.json) and requests only its discovery RNA column.
