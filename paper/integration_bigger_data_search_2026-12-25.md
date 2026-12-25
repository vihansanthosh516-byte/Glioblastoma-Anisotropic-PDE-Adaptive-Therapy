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
