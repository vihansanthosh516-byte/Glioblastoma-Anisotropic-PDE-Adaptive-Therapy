# GLASS / EGA scout: primary IDH-wt GBM RNA + absolute CDKN2A copy

**Date:** 2026-12-13. **Scope:** metadata, official records, papers, file listings/docs only. No downloads; no expression/outcomes opened; no contact or access request. TCGA excluded.

## Decision

**No download yet.** GLASS International is the only plausible open-data lead found, but exact eligible primary-sample overlap and the segment value scale remain unverified from file headers. The target condition is strict: same primary tumor specimen has bulk RNA plus DNA-derived segments spanning the entire CDKN2A gene, with absolute total copy-number state exactly 0 versus at least 1. Public cohort counts do not prove this sample-level join or threshold. Keep the path as a metadata-only feasibility lead, not a passed cohort.

GLASS-NL is out by population: its EGA RNA set has 169 IDH-mutant astrocytoma samples. GLASS International’s 2025 fourth release is also IDH-mutant-only. Earlier GLASS International releases include IDH-wt GBM RNA and DNA/CNV, but their counts overlap only at patient/time-point level; per-primary specimen overlap and total-copy fields need file-level confirmation.

## Candidate screen

| Source | What primary records establish | Access / terms | Fit to exact target |
|---|---|---|---|
| **GLASS International, earlier release (Synapse syn17038081)** | 2022 Cell paper: final 304 patients; 168 had longitudinal RNA, 256 longitudinal DNA, 115 had both across ≥2 time points; RNA set included 128 IDH-wt pairs. Synapse contains expression matrices and copy-number calls/segments. The archived 2019 `variants_gatk_seg` set was used on 143 primary IDH-wt GBM. | Synapse project/catalogue is public to inspect. Synapse use requires account/standard terms for file access; exact GLASS entity-level terms/access flag were not independently verified. Raw reads are not generally open per GLASS FAQ. | **Conditional lead.** Counts imply a possible overlap, not an eligible n. GLASS’s sample/aliquot model distinguishes one bulk sample from DNA and RNA aliquots; join requires identical `sample_barcode`, with one RNA aliquot and one DNA segment aliquot, primary (`TP`) and confirmed IDH-wt/non-codel GBM. A Synapse discussion confirms `variants_titan_seg` has segment-level `copy_number`, `major_cn`, `minor_cn` fields, but that old table’s exact availability/version and whether it fully spans CDKN2A need header/coverage inspection. Do not treat log-ratio `variants_gatk_seg` as absolute copies. |
| **GLASS International, current 2025 release** | Consortium says resource released 2025-09-30; includes standardized DNA copy-number segments and, on a subset, expression/methylation. The 2025/2026 GLASS release paper is exclusively 239 IDH-mutant patients. | Synapse. Resource FAQ says raw access is complicated by contributor jurisdictions; raw-read route remains unresolved. | **Exclude for this target.** Wrong subtype even though it has segment data. |
| **GLASS-NL (EGA EGAD50000000408; EGAS00001007551)** | EGA says 169 bulk RNA-seq samples, all IDH-mutant astrocytoma. Companion GLASS-NL DNA accessions EGAS00001007527 contain shallow WGS/WES, also from this IDH-mutant cohort. | **C — restricted.** EGA/DAC request and consortium agreement; institution/PI signatures and research purpose apply. | **Exclude.** No IDH-wt GBM. Also RNA and DNA sets are separate accessions; no same-sample target join established. |
| **DFKZ paired IDH-wt GBM (EGA EGAS00001003184; EGAD00001004563 WGS + EGAD00001004564 RNA)** | Official EGA study: 21 primary/recurrent pairs with WGS; RNA from 16 primary/recurrent pairs; 14 pairs shared with gene-panel data and 14 WGS discovery patients. In principle RNA and WGS may overlap, but public study record does not give a file-level crosswalk proving the same primary specimen. | **C — restricted.** EGA page requires DAC request, PI-signed form and data transfer agreement. | Biologically promising, access blocked. WGS reads could support a fresh copy-number pipeline but no public processed absolute segment file found. Not a public-download candidate. |
| **G-SAM / EORTC 1542 (EGA EGAD00001007860 RNA; EGAD00001004593 targeted exome; Zenodo 7147027)** | 2023 paper reports 322 bulk RNA samples/172 people, including IDH-wt primary/recurrent material; matching targeted-exome data used for purity filtering. Public Zenodo supplement is labelled **CNV/tumor-purity profiles**. Paper’s GLASS analysis explicitly uses `variants_gatk_seg`, and treats `TP` as primary. | EGA raw reads controlled/requested. CNV/purity supplement is public. | **Supplement route, insufficient proof.** Public copy-profile/purity tables may support metadata screening, but the documented profile is not shown as absolute whole-gene copy segments. No evidence that it resolves 0 vs ≥1 total copies across all CDKN2A bases. EGA same-sample linkage remains unverified. |
| **Nam pharmacogenomic primary IDH-wt GBM (EGAS00001006989)** | Study reports 69 primary IDH-wt GBM patients with matched patient-derived cell TMZ screen; newly sequenced tumor RNA, WES and GliomaSCAN are in EGA. | **C — restricted** EGA. | Relevant non-TCGA backup, but not a public route; record/paper did not establish public absolute segment files plus same-specimen barcode overlap. Do not request access. |

## GLASS overlap and copy-number gate

The 2022 GLASS paper reports 128 IDH-wt longitudinal RNA pairs and 115 patients with RNA and DNA available across at least two time points across the mixed-subtype cohort. These are not the same denominator. They do not reveal how many IDH-wt primary tumors have both modalities at the *same sample*.

The GLASS data model separates patient (`case`), bulk tissue specimen (`sample`), and analyte/assay (`aliquot`). Therefore patient ID or matching time-point alone is insufficient. Next metadata-only check, if authorized: inspect current table/file inventory, data dictionary, and headers for `biospecimen.samples`, aliquot barcodes, RNA matrices and segment table; join exact sample barcodes; filter `TP`, non-TCGA source, GBM/IDH-wt/non-codel; verify full gene-body coverage and integer/absolute copy field. `variants_titan_seg` is a stronger candidate than log-ratio `variants_gatk_seg`; no CDKN2A rows or outcomes were opened here.

The GLASS-specific 2025 release cannot substitute: its current primary paper describes an IDH-mutant cohort only. Treat Synapse’s older GLASS International release as a separate, possibly superseded snapshot, and pin its exact release and terms before any use.

## Public supplement alternatives

- **GLASS 2022 Supplementary Tables S1–S2:** surgery-level clinical/molecular inventory and sample-pair IDs; useful to audit sample/time-point labels, not sufficient for absolute CDKN2A copy.
- **G-SAM / Hoogstrate et al. 2023 Zenodo 7147027:** public CNV/tumor-purity profiles. The paper describes purity inference from relative/log2 segment ratios; this is not demonstrated to encode integer absolute copy 0 versus ≥1 across the full gene. Treat as a feasibility source only.
- Other EGA primary/recurrent datasets found (DFKZ WGS/RNA, G-SAM, GLASS-NL, and Nam) show request/DAC restrictions. Their public metadata, papers, and supplements do not remove those restrictions or prove the exact specimen/copy-number gate.

## Blockers and exclusions

1. No sample-level barcode crosswalk was inspected for non-TCGA primary RNA × DNA segments; eligible n is unknown.
2. No segment headers or gene-body coverage rows were inspected. Absolute total copy-number scale and full-CDKN2A coverage are unproven.
3. IDHwt labels may include IDH-unknown or historical classifications in older releases; require explicit molecular classification and exclude uncertain cases.
4. Primary samples may be multisector/replicate specimens. Keep patient count separate and exclude duplicates unless the protocol defines the analysis unit.
5. GLASS is longitudinal and enriched for patients with recurrence; selection limits may matter for target-population inference.
6. EGA datasets are controlled. No application or contact was made.

## Primary records and papers

- [GLASS Consortium data-resource FAQ](https://glass-consortium.org/datasets/) — current release scope, heterogeneous profiles, raw-data access caveat.
- [GLASS Synapse project and dataset catalogue](https://www.synapse.org/Synapse:syn17038081/datasets/); [Synapse copy-number discussion (`variants_titan_seg`)](https://www.synapse.org/Synapse:syn17038081/discussion/threadId=10298); [GLASS legacy data-model README](https://github.com/fpbarthel/GLASS/blob/master/README.md).
- [Varn et al., Cell 2022, GLASS cohort and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189056/); [2022 paper supplement inventory](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189056/bin/mmc1.pdf).
- [GLASS IDH-mutant 2025/2026 release paper](https://www.nature.com/articles/s41586-026-11150-x).
- [GLASS-NL EGA RNA dataset](https://www.ega-archive.org/datasets/EGAD50000000408); [GLASS-NL EGA study](https://www.ega-archive.org/studies/EGAS00001007551).
- [DFKZ EGA study EGAS00001003184](https://www.ega-archive.org/studies/EGAS00001003184), including [WGS dataset](https://www.ega-archive.org/datasets/EGAD00001004563) and [bulk RNA dataset](https://www.ega-archive.org/datasets/EGAD00001004564).
- [Hoogstrate et al., Cancer Cell 2023](https://www.sciencedirect.com/science/article/pii/S1535610823000478); [public CNV/purity Zenodo record 7147027](https://doi.org/10.5281/zenodo.7147027); [related 484-gene differential-expression table](https://doi.org/10.5281/zenodo.7555173); [G-SAM EGA RNA dataset](https://www.ega-archive.org/datasets/EGAD00001007860).
- [Nam et al., EGA study EGAS00001006989](https://www.ega-archive.org/studies/EGAS00001006989); [study paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10010007/).

## Search log

Search interface did not return total hit counts. Counts below mean **distinct result references surfaced by the web search tool**, not total indexed hits. In multi-query calls, the count is for the whole query batch because the tool did not report per-query counts. Exact queries recorded; queries from repeat, individually scoped calls carry individual counts.

| Batch | Exact query strings | Returned result references |
|---|---|---:|
| A | `GLASS-NL glioblastoma whole genome sequencing RNA sequencing copy number segments Synapse dataset`; `GLASS International glioma project copy number segments RNA sequencing sample data Synapse`; `GLASS glioblastoma 2021 dataset absolute copy number segments bulk RNA DNA same sample`; `site:ega-archive.org glioblastoma IDH wildtype copy number RNA GLASS` | 20 total |
| B | `GLASS-NL glioma cohort primary IDH wildtype glioblastoma RNA sequencing copy number segments Synapse`; `GLASS International cohort 2022 Cell 206 patients 392 RNA 109 DNA samples overlap copy number segments`; `GLASS consortium Synapse copy number segment file schema total copy number CDKN2A syn17038081`; `EGAS00001005300 glioma bulk RNA WGS samples European cohort GLASS` | 20 total |
| C | `"GLASS-NL" Synapse glioma IDH-mutant`; `"GLASS-NL" glioblastoma IDHwt`; `GLASS International latest data resource Synapse files copy number segments absolute copy number terms of use`; `EGAS00001005300 glioma bulk RNA WGS same-sample overlap` | 18 total |
| D | `site:github.com/verhaaklab/glass-idh "copy number" segment` | 12 |
| E | `"variants_gatk_seg" "GLASS" absolute copy number` | 6 |
| F | `site:synapse.org/Synapse:syn17038081 "variants_gatk_seg" "CDKN2A"`; `site:ega-archive.org/datasets glioblastoma RNA sequencing WGS copy number IDH-wildtype primary`; `EGAS00001003184 RNA sequencing glioblastoma primary recurrent same patients EGA`; `EGAS00001003184 EGAD glioblastoma RNA expression IDHwt`; `European Genome Phenome Archive primary IDH wildtype glioblastoma paired RNA-seq copy number whole genome dataset EGA EGAD`; `IDH-wildtype glioblastoma DNA copy number segments bulk RNA public supplement cohort primary EGA` | 18 total |
| G | `GLASS-NL glioma cohort primary IDH wildtype glioblastoma RNA sequencing copy number segments Synapse`; `GLASS International cohort 2022 206 patients RNA DNA same sample copy number segments`; `GLASS Synapse variants_titan_seg absolute copy number major_cn minor_cn`; `EGAS00001003184 IDHwt glioblastoma RNA WGS same patients primary EGA`; `GLASS-NL Transcriptomic data EGAD50000000408 RNA IDH-mutant astrocytoma`; `EGAD00001004563 primary recurrent IDH-wt glioblastoma WGS EGAD00001004564 RNA 16 pairs`; `site:synapse.org/Synapse:syn17038081 variants_titan_seg absolute copy number`; `EGAD00001006989 glioblastoma primary RNA-seq WES paired same sample` | 9, 16, 18, 18, 18, 16, 18, 15 respectively |
| H | `"Transcriptome analysis reveals tumor microenvironment changes in glioblastoma" "Data availability" Zenodo supplementary data copy number`; `G-SAM GLASS cell 2023 supplement data RNA copy number samples IDHwt`; `site:cell.com/cms/10.1016/j.ccell.2023.02.016 "Supplemental"` | 18 total |
| I | `"copy number variation (CNV) profiles" "Zenodo" GLASS G-SAM "syn31121137"`; `"Transcriptome analysis reveals tumor microenvironment changes" Zenodo accession Hoogstrate 2023`; `Zenodo 7147027 GLASS CNV tumor purity profiles file list` | 18 total |

Additional official records were opened directly by accession or URL to inspect metadata and terms; no dataset files were downloaded or opened.
