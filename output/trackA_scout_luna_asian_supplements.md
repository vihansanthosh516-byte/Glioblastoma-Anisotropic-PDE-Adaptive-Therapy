# Track A scout · Asian supplements and processed CN segments

## Result

No verified new open cohort met the full gate: same-specimen bulk RNA plus open processed, allele-specific absolute DNA copy-number segments from WES/WGS, for untreated primary IDH-wildtype GBM.

### New check: EAS-GBM / NGDC

The 2025 Cell Reports Medicine EAS-GBM study is a valuable secondary-analysis target. The paper reports WES for 183 tumors and bulk RNA-seq for 258; 258 are IDH-wildtype, but it does not state the eligible same-specimen WES/RNA intersection after primary and pretreatment filters. Sequenza 3.0.0 estimated allele-specific copy number, purity, and ploidy; paper text says SCNAs are integer calls. The paper deposits data at PRJCA001636, PRJCA039039, PRJCA001747, and PRJCA001746. NGDC's HRA011526 record for PRJCA039039 labels that deposition controlled access (DAC HDAC005904). Therefore the method is a strong lead, but it does not establish a public segment table or permit checking file headers. The article's supplementary materials report cohort metadata and results; no downloadable, public sample-linked segment file was verified. Do not count 183 or 258 as eligible paired patients.

Primary sources: [EAS-GBM paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432365/), [NGDC HRA011526](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011526), [NGDC PRJCA039039](https://ngdc.cncb.ac.cn/bioproject/PRJCA039039). The NGDC record itself reports controlled access, DAC, and Sun Yat-sen Cancer Center submitter. Paper supplementary method describes Sequenza and sample totals. No patient rows or molecular values opened.

### Near-misses from secondary-study and archive search

- **CGGA:** Current public download pages expose gene-level expression and clinical resources; historic resource paper distinguishes downloadable processed matrices from raw sequence access by application. Search found no public Sequenza/FACETS/ASCAT segment product or supplementary absolute segment table tied to the WES/RNA overlap. Existing blocker audit remains controlling: 231 shared WES/RNA identifiers, but only 43 shared primary GBMs and 33 adult IDH-WT in both tables; treatment flags do not define pretreatment-at-sampling, and identifiers do not prove same tissue. Sources: [CGGA download page](https://www.cgga.org.cn/download.jsp), [CGGA resource paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8498921/).
- **Korean Severance tumorsphere study:** The paper reports 58 IDH-WT tissue tumors with RNA-seq and mutation profiles, but DNA was a 170-gene targeted panel, not WES/WGS absolute segments. Its data availability says the tissue/tumorsphere data “will be published”; no public segment file or accessible sample-linked processed table verified. This is not an eligible route. Source: [Journal of Translational Medicine paper](https://link.springer.com/article/10.1186/s12967-020-02647-8).
- **Samsung / Genome Medicine pharmacogenomics:** Supplementary Table S3 is explicitly “Copy number alteration by WES and/or RNA-seq,” and EGA EGAS00001006989 holds newly sequenced WES/RNA-seq/GliomaSCAN. Existing Asia scout reports the article's 38 WES/RNA matched samples for CNA cutoff calibration, but no untreated-primary eligibility count. The article describes relative median-centered log2 ratio and gene-level cutoffs; no absolute segment data found. EGA is controlled. Supplement Excel offers gene-level calls, not chromosome/start/end plus allele-specific integer CN. Source: [Genome Medicine paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10010007/), [EGA study](https://ega-archive.org/studies/EGAS00001006989).
- **China NGDC OMIX:** Search results surfaced OMIX releases for single-nucleus RNA, single-cell RNA, or expression-only studies. OMIX010032 is controlled, six IDH-WT GBMs, single-nucleus RNA only; file is unavailable pending human genetic-resource registration. No candidate with bulk RNA plus matched DNA-derived segments surfaced. Source: [OMIX010032](https://ngdc.cncb.ac.cn/omix/release/OMIX010032).
- **Japanese Kagoshima and Chinese FAHZZU:** Prior Asia scout already found clinically strong cohorts but no public absolute segment file; both are restricted. No new open supplement route found. See [prior Asia scout](trackA_scout_asia.md).

### Public supplement format feasibility

Primary-source descriptions exposed spreadsheet-level gene CNA tables for the Samsung/Genome Medicine near-miss, but no evidence of segment columns such as chromosome, start, end, major/minor copy number, purity, or ploidy. No downloadable public file with those headers was found for an eligible Asian cohort. For EAS-GBM, file-header feasibility is blocked at the controlled archive; I did not request or access restricted data.

## Exact searches and returned entries

Counts below are the individual result entries shown by web search for each one-query call. They are not total indexed hits.

| Exact query | Returned entries |
|---|---:|
| `site:ngdc.cncb.ac.cn/omix glioblastoma copy number segment RNA sequencing IDH wildtype supplementary` | 18 |
| `CGGA Sequenza segments supplementary data download glioblastoma bulk RNA WES copy number` | 16 |
| `Hu 2023 Nature Communications three-dimensional whole-tumor evolution heterogeneity glioblastoma 10 newly diagnosed untreated IDH wildtype WES RNA-seq supplementary data copy number` | 19 |
| `"EAS-GBM" Sequenza supplementary data segments bulk RNA sequencing PRJCA039039` | 18 |
| `"HRA011526" OMIX copy number RNA sequencing downloadable xlsx` | 1 |

## Scope and limits

Queries used Chinese/English and Korean/Japanese/English terms. Relevant returned hits were checked against primary papers, archive records, and the CGGA public download page. Search did not establish every possible national or institutional repository route. No accounts, restricted files, patient rows, molecular values, TCGA, CPTAC, outreach, downloads, or Git writes were used.
