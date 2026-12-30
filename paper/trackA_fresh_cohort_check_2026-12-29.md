# Track A | Fresh cohort screen | 2026-12-29

**None cleared.** CGGA is the first metadata lead to resolve. A catalogue entry for exomes does not establish a usable deletion reference. The [eligibility floor](trackA_a23_prereg_R_2026-12-12.md) is 50 evaluable independent patients and at least 15 per class. **Both class counts are unknown for every candidate.** No prevalence extrapolation or molecular file inspection was used. Only catalogue descriptions, papers, workflow documentation and prior aggregate feasibility records were used. No terms accepted, accounts created or contacts made.

Require primary IDH-wildtype GBM, bulk RNA and independent DNA from the same tumour with specimen provenance, an interpretable whole-gene absolute CDKN2A call and patient independence. A shared donor or surgery alone cannot establish tissue identity. The [transfer report](trackA_tcga_transfer_result_2026-12-29.md) and [handoff](trackA_codex_handoff_2026-12-30.md) exclude TCGA-GBM and both prior CPTAC releases as fresh tests.

**Overlap convention for every row below.** Against TCGA, CPTAC, GLASS, G-SAM and HCMI, every relationship is unresolved unless explicitly stated. Named projects overlap themselves. Geography, different aliases and different files cannot clear donor overlap. No cross-project patient key was available for this screen.

## CGGA first

[Atlas roster](https://cgga.org.cn/) · [download catalogue](https://www.cgga.org.cn/download/20190909/download.jsp) · [processing paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8498921/) · [GSA project lead](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA001636). The indexed catalogues were readable. Direct download-page requests failed locally, so no clinical roster join was completed. The following counts are dataset sizes from the linked roster.

| Pairing or source | Eligible patients and matching | Assays, access and weakest point |
|---|---|---|
| WEseq_286 with mRNAseq_325 | Unknown. No verified specimen crosswalk between the 286 exomes and 325 RNA samples. | Bulk STAR/RSEM expression. Catalogue lists clinical data and SAVI2 mutation calls from tumour/blood exomes. No verified absolute CN caller or CDKN2A homozygous-deletion release. Public listings do not establish reuse terms. |
| WEseq_286 with mRNAseq_693 | Unknown. The 693 RNA samples span diagnoses and disease stages. No verified same-tumour join or deduplication across RNA batches. | Bulk STAR/RSEM expression. Same exome limitation. Exact normalization and compatibility with frozen GDC inputs need checking. Clinical downloads and reuse conditions remain unverified. |
| PRJCA001636 | Unknown. Raw WES lead for the above, no additional patients assumed. | Could not verify run-to-tumour/blood mapping, download authorization, licence or a processed absolute call. No linked RNA format established by this accession alone. Raw sequencing would require a separately validated DNA workflow. |

Do not add assay totals or treat a mutation file as a deletion-negative roster. The [CGGA catalogue](https://cgga.org.cn/download.jsp) is the place to request or locate separate clinical manifests. If a file contains molecular values alongside identifiers, leave it closed and request a metadata-only export.

## Other public leads and previously screened projects

| Source | Eligible patients and matching | RNA, DNA, access and weakest point |
|---|---|---|
| [HCMI-CMDC](https://portal.gdc.cancer.gov/projects/HCMI-CMDC) · [audit](../output/trackA_gdc_refresh_2026-12-22.json) | At most 21 primary brain matches by GDC sample. Exact GBM/IDH subset unknown. | Open-flagged STAR gene counts and AscatNGS gene CN offer a potential absolute label via whole-gene minimum and maximum. Callability unverified. Too few even before exclusions. |
| [CPTAC-3](https://portal.gdc.cancer.gov/projects/CPTAC-3) · [audit](../output/trackA_gdc_refresh_2026-12-22.json) | At most 4 primary matches beyond earlier file matches. Eligible fresh count unknown. | Same open-flagged STAR and AscatNGS route. File reissues can conceal spent CPTAC patients. Excluded. |
| [Samsung glioma study](https://ega-archive.org/studies/EGAS00001001800) · [EGA dataset](https://ega-archive.org/datasets/EGAD00001002143) | At most 16 from RNA availability. Exome and RNA totals do not prove matched primary specimens. | RNA sequencing and exomes under controlled access. Processed RNA units, CN caller and homozygous-deletion export unverified. Below floor regardless of access. |
| [REMBRANDT](https://pmc.ncbi.nlm.nih.gov/articles/PMC6091243/) | Unknown. Donor linkage would need primary diagnosis, IDH and tissue confirmation. | Public GEO expression microarrays (Affymetrix U133 Plus 2.0) and SNP arrays with DNAcopy segmentation. Relative segments do not verify whole-gene absolute deletion. Array input also differs from RNA-seq. |
| [Mathur spatial series](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832360/) · [design audit](../output/trackA_mathur_design_2026-12-19.json) | 10 donors in the previously audited spatial RNA subset. Exact eligible paired count unknown. Repeated biopsies cannot supply independent patients. | EGA sequencing access controlled. Biopsy flags alone do not establish a processed RNA format, matched callable DNA or an available CDKN2A absolute call. CN workflow for this endpoint unverified. |
| [G-SAM](trackA_gsam_decision_2026-12-22.md) · [schema audit](trackA_gsam_schema_2026-12-18.md) | 157 distinct R1 aliases linked to RNA in the historical screen. Eligible primary count unknown. Run and resection linkage unresolved. | Bulk RNA-seq, controlled raw access. Supplied targeted CNVkit segments contain relative log ratios. No verified absolute homozygous call. Target gaps and uncertain purity correction disqualify this release. |
| [GLASS, parked](trackA_glass_exome_2026-12-26.md) · [existing audit](../output/trackA_glass_exome_2026-12-26.json) | 71 non-TCGA-labelled first-surgery grade IV IDH-wildtype candidates in the prior exome screen. Exact evaluable count unknown. TCGA component excluded by recorded identifiers only. | Synapse permissions apply. Kallisto TPM and a [GATK-derived high-level deletion procedure](https://github.com/fsvarn/GLASSx/blob/a6eb018aa0902862eb89cc42dc5b61acfae03a70/sql/cnv/cnv_by_gene_gatk.sql). Release correspondence and absolute whole-gene loss unverified. No GLASS molecular files opened. |

## Actions reserved for Vihan

- Verify CGGA/GSA reuse and controlled-access conditions before agreeing to anything. If required, obtain account or institutional approval personally.
- If the catalogue remains insufficient, request a separate specimen crosswalk, clinical eligibility fields, project overlap exclusions, RNA processing documentation and the DNA caller's whole-gene definition from the custodian. Ask for blinded feasibility certification against the class minimums without patient labels. No email sent.
- Keep mixed exports closed. A custodian may need to certify overlap and eligibility without releasing identifiers. No new lock or test without Vihan's explicit approval.

**Recommendation — stop before modelling.** Missing evidence of a usable cohort is the blocker. This screen cannot establish that no such cohort exists.
