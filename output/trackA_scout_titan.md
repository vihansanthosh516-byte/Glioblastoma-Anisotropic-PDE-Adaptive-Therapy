# Track A follow-up: GLASS Titan, RNA, aliquot, and fingerprint metadata

Checked 2026-12-13 (UTC), using unauthenticated GET/POST requests only. No Synapse account, credentials, access request, file contents, table rows, or data values were used. No dataset bytes were requested or downloaded. This report follows the GLASS cohort screen in `trackA_scout_glass.md`; it does not repeat study-level searching.

## Finding

The public Synapse API exposes useful entity, version, schema, and restriction metadata for GLASS. The current release exposes `variants_titan_seg` as Synapse table `syn69930930` v1 and as a CSV mirror `syn69917823` v1; RNA expression matrices and aliquot/sample linking tables are also discoverable. The schemas establish that Titan segments have integer copy-number fields and an aliquot barcode, and aliquots map to sample barcodes. They do **not** establish row-level specimen overlap, primary IDH-wt GBM eligibility, or that CDKN2A is fully covered with absolute copy number 0 versus at least 1 in the same specimen as bulk RNA. Those checks require row values, which were out of scope.

The access gate blocks use as a direct-public-download cohort. For both Titan and RNA files, Synapse reports `canPublicRead=true` but `canDownload=false`, `isEntityOpenData=false`, `isCertificationRequired=true`, with inherited self-sign DOWNLOAD Access Requirement `9604985`. The AR does not require certified-user status or validated profile, and it is not an ACT-reviewed request in the public metadata; it still requires a per-user Access Approval. This is account-based click-through access, not anonymous download. Synapse's REST docs state that self-sign approvals are created by the user and that an entity may be visible while its file remains unavailable for download. No file sizes could be verified: unauthenticated filehandle listing returned HTTP 403.

## Useful IDs and metadata

| Resource | Synapse ID, version | Public metadata result | Relevance and limit |
|---|---|---|---|
| GLASS project | `syn17038081` | Public project entity; current hierarchy lists a `current_release` and `legacy` branch | Parent for inherited restrictions. |
| Current Titan segment table | `syn69930930`, v1 (label `in progress`) | 17 schema columns, including `pair_barcode`, `copy_number` INTEGER, `major_cn` INTEGER, `minor_cn` INTEGER, `corrected_copy_number` INTEGER, `corrected_call`, and `aliquot_barcode` | Segment-level integer fields could support absolute-copy-number screening after authorized row review. No values or gene-overlap evidence inspected. |
| Current Titan CSV mirror | `syn69917823`, v1, `variants_titan_seg.csv` | File entity is listed in the legacy/current 2025 table export folder; dataFileHandleId `163627592` | Same content relationship is plausible from naming and current export layout; byte identity was not verified. Download still restricted. |
| Current aliquot table | `syn69931138`, v1 | 8 columns, including `aliquot_barcode` and `sample_barcode` | Provides a possible join from Titan aliquot barcode to sample barcode; no values inspected. |
| Current sample table | `syn69931134`, v1 | 4 columns, including `sample_barcode`, `case_barcode`, `sample_type` | Schema supports sample/case joins, but does not by itself establish primary tumor or IDH-wt status. |
| Current gene TPM matrix | `syn69961520`, v1, `gene_tpm_matrix_all_samples.tsv` | File entity, dataFileHandleId `163798657` | Bulk gene-level RNA candidate; RNA-seq vs matched Titan overlap not verified at row level. |
| Current transcript TPM matrix | `syn69961521`, v1, `transcript_tpm_matrix_all_samples.tsv.gz` | File entity, dataFileHandleId `163798659` | Transcript-level RNA candidate; same restriction and overlap limit. |
| Current transcript TPM summary | `syn69961527`, v1, `transcript_tpms_all_samples.tsv.gz` | Listed under current release | Alternative transcript expression file; no sample values examined. |
| Current release Titan CSV export | `syn69917158` folder → `syn69917823` | Folder listing contained 34 children, including `variants_titan_seg.csv`, `biospecimen_aliquots.csv` (`syn69917796`), `analysis_rnaseq_pairs.csv` (`syn69917782`), `analysis_rna_blocklist.csv` (`syn69917780`), `analysis_rna_silver_set.csv` (`syn69917781`) | Candidate metadata tables for pairing and exclusions exist, but row contents were not accessed. |
| 2019 freeze Titan file | `syn26465188`, v1, `variants_titan_seg.csv` | In 2019 freeze `Tables` folder listing (34 results) | Older alternative, not independently checked for row-level completeness or same-sample RNA. |
| 2022 freeze RNA files | `syn57367276`, v1 gene TPM; `syn31121291`, v1 transcript TPM | Both in `syn69915248` `Files` folder (7 results) | Older expression route, also governed by the same download restriction. |
| 2019 freeze RNA file | `syn24827059`, v1, `glass_transcript_tpm.txt.gz` | Present in `syn26465604` `Files` folder (9 results) | Older expression route; no paired specimen audit. |

Schema types and names are metadata, not proof that observed segments span all of CDKN2A, are calibrated as absolute copy number, or include the required cohort. The current table's `pair_barcode` plus aliquot/sample tables offer a route to investigate overlap, but values and exact RNA sample keys were not accessed. GitHub workflow references `aliquot_barcode` for Titan processing and pairs RNA by sample barcode/analysis type; this supports the join concept only, not actual overlap.

## Restrictions, sizes, and terms

Unauthenticated Synapse REST calls for `/entity/{id}/permissions` on `syn69930930`, `syn69917823`, `syn69961520`, and `syn69961521` consistently returned: `canView=true`, `canPublicRead=true`, `canDownload=false`, `isEntityOpenData=false`, `isCertificationRequired=true`. Their inherited `/entity/{id}/accessRequirement` returned requirement `9604985`, type `SelfSignAccessRequirement`, `accessType=DOWNLOAD`, applying to parent project `syn17038081` (and other listed entities). The requirement record says `isCertifiedUserRequired=false`, `isValidatedProfileRequired=false`. It did not expose a `termsOfUse` field in the response. Per Synapse REST documentation, an access approval is still required per user; a self-sign approval can be generated by the user, while the approval service itself requires authentication. Thus metadata is anonymous; content retrieval is not.

`GET /entity/{id}/filehandles` returned HTTP 403 unauthenticated for Titan CSV `syn69917823`, current RNA files `syn69961520` and `syn69961521`, older RNA `syn31121291`, and gene copy-number file `syn69962258`. The entity records expose file-handle IDs but not `contentSize`; file sizes and anonymous-vs-account file-handle resolution therefore remain unavailable. No file-handle URL was requested.

## Fingerprint and mirror checks

The public GitHub repository `verhaaklab/glass-idh` tree (master) returned 751 paths, of which 32 matched `fingerprint|titan|aliquot|rna|copy_number`. It contains `preprocessing_pipeline/snakemake/fingerprinting.smk` and `rna_fingerprinting.smk`, plus Titan processing code and SQL for RNA pairing. These are workflow/code artifacts, not public specimen-level fingerprint results. No named fingerprint result table/file was found in the root/current Synapse child listing or in the searched matching GitHub path set. GitHub code-search API for `repo:verhaaklab/glass-idh fingerprint` returned HTTP 401, so this is not an exhaustive code-text search.

Public GitHub raw workflow files inspected as text only:
- `fingerprinting.smk` — describes CrosscheckFingerprints on sequencing read groups and names outputs under `results/fingerprinting/sample/`.
- `rna_fingerprinting.smk` — describes RNA fingerprint processing and uses aliquot barcodes in file patterns.
- `metadata/all_dna_rna_pairs.sql` and `expression/rnaseq_pairs.sql` — define pair construction from sample/aliquot joins. These establish pipeline intent, not published row-level fingerprints or observed overlap in released tables.
- `titan.smk` — defines Titan segment-generation outputs by pair/aliquot. This does not prove released segment completeness for CDKN2A.

No independent public data mirror was verified. Synapse's CSV exports, current-release matrix files, and historical freeze files are alternate representations within the same restricted project, not independent public mirrors. The public GitHub repository exposes pipeline metadata/code only.

## Exact metadata calls and search logs

All Synapse API requests below were made anonymously to `https://repo-prod.prod.sagebase.org/repo/v1`; counts are API `totalNumberOfResults` or returned list sizes, not estimated cohort sizes.

| Exact request/query | Result count / outcome |
|---|---|
| `GET /entity/syn17038081` | 1 project entity (`glass`). |
| `POST /entity/children` JSON `{"parentId":"syn17038081","includeTypes":["file","folder","table"],"sortBy":"NAME","sortDirection":"ASC","limit":100,"offset":0}` | 37 top-level entities returned. |
| `POST /entity/children` for `parentId=syn26464635` with same include/sort/limit fields | 3 legacy children returned: 20190328, 20210517, 20220531 branches. |
| `POST /entity/children` for `parentId=syn26465623` with same include/sort/limit fields | 10 current-release children returned in the first page. |
| `POST /entity/children` for `parentId=syn69917158`, `syn69915248`, `syn26465137`, `syn26465604`, each with `limit=1000,offset=0` and same include/sort fields | 34, 7, 34, and 9 children returned, respectively; matching Titan/RNA/aliquot paths are enumerated above. |
| `GET /entity/syn69930930/column` | 17 schema columns. |
| `GET /entity/syn69931138/column` | 8 schema columns. |
| `GET /entity/syn69931134/column` | 4 schema columns. |
| `GET /entity/{id}/permissions` for Titan table/file, RNA files, aliquot table, sample table | Each returned one permission record; matching permission flags summarized above. |
| `GET /entity/{id}/accessRequirement` for same entities | One inherited requirement per entity; requirement ID `9604985`. |
| `GET /accessRequirement/9604985` | One requirement record, v3; self-sign, DOWNLOAD, 0 certified-user and 0 validated-profile requirements. |
| `GET /entity/{id}/filehandles` for the five files listed above | 403 for each, unauthenticated. |
| GitHub tree query `GET https://api.github.com/repos/verhaaklab/glass-idh/git/trees/master?recursive=1` | 751 paths; 32 returned paths matched regex `(?i)fingerprint|titan|aliquot|rna|copy_number`; `truncated=false`. |
| GitHub code search `GET https://api.github.com/search/code?q=repo%3Averhaaklab%2Fglass-idh+fingerprint` | HTTP 401; not authenticated, so no hit count. |
| Raw GitHub paths listed in fingerprint section | 5 source files returned HTTP 200; source text only. |
| Web query `site:rest-docs.synapse.org SelfSignAccessRequirement AccessApproval download Synapse API` | 4 surfaced reference cards, including primary REST docs for access approval and self-sign requirements (returned refs, not search-index total). |
| Web query `site:synapse.org GLASS syn17038081 variants_titan_seg` | 4 surfaced reference cards including the GLASS project and public discussion; returned refs, not search-index total. |

## Sources

- [GLASS Synapse project](https://www.synapse.org/Synapse:syn17038081/datasets/)
- [Synapse REST: list entity children](https://rest-docs.synapse.org/rest/POST/entity/children.html)
- [Synapse REST: entity metadata](https://rest-docs.synapse.org/rest/GET/entity/id.html)
- [Synapse REST: entity permissions](https://rest-docs.synapse.org/rest/GET/entity/id/permissions.html)
- [Synapse REST: list entity access requirements](https://rest-docs.synapse.org/rest/GET/entity/id/accessRequirement.html)
- [Synapse REST: access requirement record](https://rest-docs.synapse.org/rest/GET/accessRequirement/requirementId.html)
- [Synapse REST: access approvals](https://rest-docs.synapse.org/rest/POST/accessApproval.html)
- [Synapse REST: file handle listing](https://rest-docs.synapse.org/rest/GET/entity/id/filehandles.html)
- [GLASS pipeline GitHub tree](https://github.com/verhaaklab/glass-idh/tree/master)
- [TITAN transfer script](https://github.com/verhaaklab/glass-idh/blob/master/legacy_codes/R/misc/titan2DB.R)
- [Fingerprinting workflow](https://github.com/verhaaklab/glass-idh/blob/master/preprocessing_pipeline/snakemake/fingerprinting.smk)
- [RNA fingerprinting workflow](https://github.com/verhaaklab/glass-idh/blob/master/preprocessing_pipeline/snakemake/rna_fingerprinting.smk)
- [DNA/RNA pairing SQL](https://github.com/verhaaklab/glass-idh/blob/master/preprocessing_pipeline/sql/metadata/all_dna_rna_pairs.sql)
- [RNA-seq pairing SQL](https://github.com/verhaaklab/glass-idh/blob/master/preprocessing_pipeline/sql/expression/rnaseq_pairs.sql)

## Decision

Do not count GLASS as an anonymously downloadable eligible cohort. It is a promising schema-level candidate for a later authorized feasibility audit because Titan segment fields and aliquot/sample linkage fields exist and same-project bulk RNA files are catalogued. Exact same-specimen RNA/Titan overlap, tumor eligibility, exclusions, CDKN2A segment coverage, and absolute-zero-versus-at-least-one calls remain unverified behind the Synapse download Access Requirement. No request for access was made.
