# Integration: search for a bigger open data set for patient choice (2026-12-25)

Needed for the same patients: CDKN2A RNA, a true DNA call, survival, age. Open access, and not used before in Integration.

**Best candidate: REMBRANDT (GEO GSE108474 RNA, GSE108475 SNP array).** Open. Counted from GEO sample pages and file lists; no values and no survival were opened.
- 671 patients in the study. 414 tumor patients have both an RNA array and an SNP array: 179 glioblastoma, 116 astrocytoma, 54 oligodendroglioma, 65 other or unknown.
- But only 248 of the 414 have a processed copy number file (CN4.cnchp). The others have genotype calls only, and raw files exist for only 16 samples. So about 250 is the useful limit, before missing survival or age.
- Files needed: clinical table 13 KB, id mapping 3 KB, data dictionary 9.5 KB, RNA table 223 MB, SNP archive 964 MB.
- Weak points: old 100K array with few probes near CDKN2A, so the DNA truth is weaker. No measured IDH status (Guan 2014, PMC3948818, had to predict it from RNA). Grade is missing for 160 of the 414.
- Guan 2014 reports copy number for 334 samples from the old NCI portal, which was retired. A supplementary table with per-patient calls was not found in the text; the files were not checked.

**Looked at and not usable now.**
- ORIEN glioblastoma, 206 patients (PMC11044707): the text read here names no open download. Access not checked further.
- GENIE and the Dana-Farber cohort (Ghosh 2025, PMC11726335, 4,400 gliomas): sequencing panels; RNA is not mentioned in the parts read.
- German Glioma Network (Weller 2015, 137 patients, grade II and III): RNA and DNA arrays; access not checked.
- cBioPortal: no further adult glioma study with both RNA and DNA calls beyond TCGA, GLASS, CPTAC and mouse-grown tumors (list of 2026-12-23).

This was a targeted search (5 paper searches, 1 web search, the cBioPortal study list), not an exhaustive one.

## Is it big enough? (SIMULATED survival, printed only: `src/integration_rna_choice_size.py`, seeds 8991000 and 8992000)
Real RNA odds, labels, age and IDH from 370 already used patients; 18 made-up data sets per size; 60 groups each.

| Patients | clearly better than random | clearly better than the residual rule |
|---|---|---|
| 240 | 61% | 17% |
| 360 | 67% | 28% |

- 18 data sets is rough. 60 groups makes the intervals too wide, so a full run (3,000 groups) should do somewhat better. This was not checked.
- The simulation assumes RNA, DNA truth and IDH as good as in the used patients. REMBRANDT is worse on DNA truth and has no measured IDH, so its real chance is probably lower.
- Conclusion: REMBRANDT may settle "better than random" but is unlikely to settle "better than the simple residual rule".
