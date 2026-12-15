# HCMI-CMDC public clinical qualification

**Decision:** No HCMI pair is independently confirmed eligible by the cohort-level evidence reviewed. The public 2026 supplement is a useful clinical metadata pointer, but its inspected headers do not establish IDH-wildtype status for any pair. Do not count all generic GBM diagnoses as IDH-wildtype.

## Evidence and limits

- The existing [strict audit](trackA_finish_hcmi.json) reports 20 unique paired primary GBM patients, including 18 adult untreated solid-tissue candidates. It reports zero confirmed IDH-wildtype from explicit diagnosis. These are prior aggregate inventory counts, not a newly qualified cohort. Gene-name documentation in follow-up is not a test result.
- The [NCI publication page](https://gdc.cancer.gov/about-data/publications/HCMI-CMDC-2026) links [Supplementary Table 1](https://api.gdc.cancer.gov/data/30fabbdd-9a3f-4222-b4c8-9e1a4b556c31), comprehensive model metadata and patient characteristics. Header-only inspection found eight worksheets. Model metadata includes Primary_Diagnosis, Diagnosis_* and Treatment_Status. A treatment worksheet includes start and end days from diagnosis. No IDH-named label appeared among the inspected first-row headers. This does not prove that every possible diagnosis value lacks an explicit molecular classification. No data rows, patient identifiers or assay values were examined.
- The [NCI HCMI enrollment forms](https://www.cancer.gov/about-nci/organization/dcb/research-programs/hcmi-enrollment-crf#page=154) distinguish whether IDH1/2 analysis was performed, whether a mutation was identified, and IDH1 R132H immunohistochemistry. The form includes separate tissue contexts. A template is not proof of populated public values or of a join to the sequenced primary specimen. The [HCMI access guide](https://ccgdata.cancer.gov/data/access-hcmi-data) describes a model-oriented catalog and links to GDC; model findings cannot substitute for parental tumor results.
- [EANO clinical guidelines](https://pmc.ncbi.nlm.nih.gov/articles/PMC7904519/) permit negative IDH1 R132H staining alone only in a restricted setting of age over 55, typical histological GBM, no earlier lower-grade glioma, non-midline location and retained nuclear ATRX. In younger GBM, sequencing of IDH1 codon 132 and IDH2 codon 172 is generally recommended after negative staining. Negative stain alone does not establish absence of noncanonical variants. Modern integrated diagnosis can support classification when explicitly documented; generic histology or age alone cannot.
- The 2026 page lists segmented copy-number products and purity/ploidy data as controlled. Its public metadata and model concordance summaries do not establish a usable absolute, purity-aware whole-gene DNA endpoint on the same untreated primary tissue as bulk RNA. A pair would still need a documented parental tumor IDH classification, timing and specimen linkage, and an eligible DNA reference. The source is a lead for authorized future metadata review, not permission to open assays or a confirmed independent test.

## Search log

Web search results are returned records, not exhaustive database hit counts. Records may repeat a URL or include news and videos. Short responses and ranking can change. The first batch returned 18 records pooled across the three queries; the individual counts below come from separate reruns. No patient records were searched or inspected.

- Initial batch, 18 pooled records: `HCMI CMDC glioblastoma IDH wild type parental tumor clinical metadata model catalog` / `HCMI glioblastoma model catalog IDH mutation parental tumor clinical data codebook` / `HCMI CMDC 2026 glioblastoma patient derived models clinical annotation paper IDH`.
- Initial single query, 3 records: `WHO CNS5 glioblastoma IDH wildtype diagnosis age 55 immunohistochemistry sequencing EANO`.
- Individual queries and returned record counts:
  - 18 - `HCMI CMDC glioblastoma IDH wild type parental tumor clinical metadata model catalog`
  - 14 - `HCMI glioblastoma model catalog IDH mutation parental tumor clinical data codebook`
  - 15 - `HCMI CMDC 2026 glioblastoma patient derived models clinical annotation paper IDH`
  - 11 - `WHO CNS5 glioblastoma IDH wildtype diagnosis age 55 immunohistochemistry sequencing EANO`
  - 14 - `HCMI compendium 2026 supplementary clinical data IDH glioblastoma molecular classification`
  - 18 - `GDC HCMI clinical data IDH1 IDH2 mutation identified clinical follow up molecular tests dictionary`
  - 14 - `HCMI 2026 compendium clinical supplementary table IDH status tumor glioblastoma`
  - 18 - `GDC data dictionary clinical molecular tests gene_symbol test_result mutation IDH`
  - 16 - `WHO 2021 glioblastoma IDH wildtype integrated diagnosis adult diffuse astrocytic glioma`
  - 12 - `"Comprehensive model metadata and patient characteristics" HCMI IDH`
  - 8 - `"s41586-026-10806-y" "IDH" glioblastoma`
  - 14 - `HCMI glioblastoma IDH wild type diagnosis clinical annotation parental tumor supplementary`
  - 7 - `"HCMI" "IDH" "wildtype" glioblastoma clinical diagnosis model`

Source pages and form text were opened separately. A direct workbook HEAD request failed; a range-based, header-only inspection succeeded. The public workbook's data rows were not inspected. The Nature article page was inaccessible through the web tool, so the NCI publication listing was used for supplement descriptions. No login, outreach, controlled data, TCGA or CPTAC access occurred.
