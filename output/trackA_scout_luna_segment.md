# GLASS public SEG-to-integer-CN contingency

Checked 2026-12-13 UTC. Scope: public literature, schemas, and version-pinned code only. No Synapse account, sample-level SEG values, assay files, RNA values, target/outcome values, TCGA material, or private service was accessed.

## Assessment

The public cBioPortal GLASS SEG cannot be converted defensibly to purity/ploidy-adjusted integer copy states from its public companion metadata. It is a six-column GATK relative-ratio product; it has no B-allele frequencies, DNA purity/ploidy, or integer total/allele-specific calls. An expression-derived ESTIMATE purity field is not an independent DNA estimate. Re-centering the ratios by their mode would not resolve baseline ploidy or whole-genome-doubling ambiguity.

There is a technically promising GLASS Titan route, but it is not presently a public-data result: archived GLASS code imports TITAN numeric total and major/minor copy fields, corrected copy-number fields, and per-pair purity/ploidy parameters. The code reads from a lab database/results directory, not a public file. The newer Synapse `variants_titan_seg` schema likewise exposes integer fields, but the prior metadata audit found its download restricted by a self-sign Access Requirement. Neither route establishes publicly inspectable row-level GLSS primary eligibility, same-specimen RNA linkage, or CDKN2A coverage. Therefore keep the existing cohort gate blocked.

## Evidence and limits

| Evidence | What it supports | What it does not support |
|---|---|---|
| Pinned cBioPortal SEG metadata and header; GLASSx importer [source](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/R/add_genomes/gatk_write_seg_to_db.R#L5-L13), [pinned metadata](https://github.com/cBioPortal/datahub/blob/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/difg_glass/meta_cna_hg19_seg.txt), [format guide](https://docs.cbioportal.org/file-formats/#segmented-data) | The SEG records `CONTIG`, `START`, `END`, `NUM_POINTS_COPY_RATIO`, `MEAN_LOG2_COPY_RATIO`, and `CALL`; it maps to `log2_copy_ratio` and `cnv_call`. It is relative GATK copy-ratio output. | No BAF, tumor purity, ploidy, offset, major/minor CN, or corrected integer total-CN column. The categorical `CALL` is not integer absolute CN. No SEG rows were read. |
| Varn et al. GLASS methods [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189056/) and their supplementary-methods mirror [PDF](https://www.barthel-lab.com/publications/data/2022_Cell_GLASSx.pdf) | Methods say GATK ModelSegments produced tumor denoised read counts and allelic counts at loci heterozygous in matched controls; TITAN used these to infer allele-specific CN, purity, and ploidy. They ran two initial ploidies by three cluster counts (six solutions per pair) and selected with TITAN's internal procedure. | The input BAF/allelic counts and the chosen per-sample fit are not in the cBioPortal SEG header. A methods description is not a public, specimen-linked value table. |
| Version-pinned GLASS Titan import code: [segments](https://github.com/fpbarthel/GLASS/blob/333d5d01477e49bb2cf87be459d4161d4cde4483/R/misc/titan2DB.R#L7-L29), [parameters](https://github.com/fpbarthel/GLASS/blob/333d5d01477e49bb2cf87be459d4161d4cde4483/R/misc/titanparams2db.R#L7-L41), and [GLASSx purity/ploidy reader](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/R/snakemake/lohhla_titan_solutions.R#L14-L28) | The archived import maps segment `Copy_Number`, `MajorCN`, `MinorCN`, `Corrected_Copy_Number`, and `Corrected_Call`; the parameter import derives purity as `1 - normal contamination` and records ploidy. This is a real DNA-based route in code. | It reads `results/cnv/titanfinal/...` and writes to `VerhaakDB`; code documents fields and workflow, not released values. The import has no corrected-major/minor columns, so corrected total zero is not independently cross-checked against corrected allele-specific states there. The code predates the current data release. |
| Current GLASS Titan metadata, per prior scout [report](trackA_scout_titan.md) | Current Synapse `variants_titan_seg` schema includes integer `copy_number`, `major_cn`, `minor_cn`, and `corrected_copy_number`; aliquot/sample join schemas exist. | Entity/schema metadata alone do not reveal sample rows, purity/ploidy fits, coverage, or a same-specimen DNA/RNA match. Download was reported as blocked by inherited self-sign requirement; no access or values were sought here. |
| GLASS cBioPortal clinical attribute schema [API](https://www.cbioportal.org/api/studies/difg_glass/clinical-attributes); ESTIMATE [method](https://doi.org/10.1038/ncomms3612) | The existing scout found `PURITY` is sourced from ESTIMATE, combining expression-derived stromal and immune scores. | It is not an independent DNA purity measure for validating RNA against DNA. No ploidy field was found in the public attribute definitions. |
| GLASS 2019 gene-level methods [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6897368/) | Published gene copy calls intersected gene boundaries with segments, computed a length-weighted non-log2 ratio, and classified it against empirical thresholds. | This is thresholded relative copy-ratio classification, not an integer total-CN measurement proving zero copies. |

## What would establish whole-gene zero

Use the same DNA specimen/aliquot and genome build as the RNA join. Use a DNA-derived purity/ploidy fit and allele-aware model output, or a verified released integer total-CN track. Intersect all segment intervals with the chosen CDKN2A gene interval in hg19/b37, after consistent coordinate conversion. Confirm their union covers every base of that interval without gaps or uncallable regions. Require corrected integer total CN = 0 for every covering interval; where corrected major/minor calls are available, require both to be zero and total to equal their sum. Reject unresolved segments, missing coverage, mixed solutions, or ambiguous/low-quality calls as unknown, not deletion. A nearby focal-loss call, gene-level threshold class, or partial exon coverage does not establish zero across the full gene.

Even an available TITAN result needs its selected solution, coverage/QC, and specimen linkage checked. The paper's multiple candidate solutions and the lack of corrected allele-specific fields in the archived database importer make a second evidence layer important. This validation is still hypothetical; no GLSS specimen was assessed here.

## Exact public-search log

Search hit counts below are the number of result cards returned by the search tool, not an indexed total.

| Exact query | Returned cards |
|---|---:|
| `"GLASS" "TITAN" "purity" "ploidy" "variants_gatk_seg"` | 0 |
| `site:github.com/fpbarthel/GLASS titanparams2db.R ploidy purity` | 12 |
| `"titanparams2db.R" GLASS` | 0 |
| `Varn 2022 GLASS supplementary table S1 sequencing center tumor purity ploidy TITAN data table schema` | 18 |
| `"Gene level copy number were called" "GLASS" weighted non-log2 copy ratio` | 14 |
| `GLASS data resource Synapse "titan_params" "purity"` | 0 |

Additional verification used direct, version-pinned public source URLs in the evidence table above. The earlier scout's API/schema checks are cited rather than repeated. No raw segment, allele-count, copy-number, RNA, or outcome values were requested.

## Decision

Do not derive integer deletion labels from the cBioPortal SEG for the GLSS-only primary set. Reopen this contingency only if specimen-linked, DNA-derived TITAN corrected total-CN rows plus purity/ploidy and coverage metadata become legally accessible, or if a truly public equivalent appears. Then validate complete interval coverage and zero calls before any comparison with RNA.
