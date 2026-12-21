# Second option: other data with two CDKN2A methods on the same patients (2026-12-21)

Labels: CHECKED = read on the source page or in the GDC API on 2026-12-21. NOT CHECKED = still a guess or unread.
No controlled-access set below is confirmed to have CDKN2A FISH.

## First: open data that Phase 6 missed (no request needed)
GDC metadata query, open files only, patient-level counts (https://api.gdc.cancer.gov/files):

| Project | Patients with open tumor WGS copy-number segments (GATK4 CNV) | Of these, also open SNP-array gene calls |
|---|---|---|
| TCGA-GBM | 323 (first count said 164) | not recounted (was 161) |
| TCGA-LGG | 432 (first count said 235) | not recounted (was 235) |

- CHECKED: access level and patient counts. Also open: ready-made WGS gene-level calls (AscatNGS), 12 GBM and 23 LGG.
- NOT CHECKED: whether both tests used the same tumor sample; WGS depth; whether CDKN2A can be called well.
- Limits: GATK4 segments are relative values. A deletion call needs a cutoff rule and tumor purity. WGS is a second
  method, not FISH. Some of these patients were used in earlier Integration tests.

## Controlled access

| Set | Array | Second method | Size | Status |
|---|---|---|---|---|
| TCGA GBM and LGG, dbGaP phs000178 | SNP 6.0 | WGS aligned reads | WGS reads: 347 GBM, 461 LGG cases | Counts CHECKED (GDC API). Case overlap for the reads NOT CHECKED |
| EGA EGAS00001005300 | EPIC methylation, 11 files (EGAD00010002157) | WGS, tumor and blood, 22 files (EGAD00001007771) | 11 gliomas | Files CHECKED. Per-patient match and CDKN2A calls NOT CHECKED |
| EGA EGAS00001003953 | 450k and EPIC, 60 adult GBM (EGAD00010001797) | WGS, 20 samples (EGAD00001006545) | 20 at most | Files CHECKED. Patient overlap NOT CHECKED |

Methylation arrays give copy number too, but they are a different test from a SNP array.

Sources: https://www.cancer.gov/ccg/access-data (phs000178, search extract only) ;
https://ega-archive.org/studies/EGAS00001005300 ; https://ega-archive.org/studies/EGAS00001003953

## Access steps
**dbGaP / GDC** (CHECKED, https://gdc.cancer.gov/access-data/obtaining-access-controlled-data)
1. The lead researcher (PI) gets an NIH eRA Commons account.
2. The PI makes a project in dbGaP and requests the study.
3. An NIH committee decides. After approval, the PI can add lab members as downloaders.
4. Log in to the GDC portal with that account.

A senior researcher must apply. The TCIA page on dbGaP requests says students and postdocs cannot submit one, but can
join an eligible person's project (https://www.cancerimagingarchive.net/nih-controlled-data-access-policy/).

**EGA** (partly checked): open the dataset page to see who controls access, then ask them. The full steps
(https://ega-archive.org/access/request-data/how-to-request-data/) and the committee names were NOT CHECKED.

## Other papers to ask, or with open files (CDKN2A tested two or more ways)
- Wolf 2025, PMC12337364: 25 BRAF-altered gliomas with FISH, ddPCR, NGS and methylation array. Has an open xlsx, not opened.
- Li 2025, PMC12143045: 100 gliomas with FISH, NGS, p16 and MTAP. Per-patient data on request. No array.
- Vij 2023, PMC10155323: 100 gliomas with NGS and p16. Open xlsx described as per-patient, not opened. No array.

## Update 2026-12-21: downloaded and checked
The first count was too low: it missed files that list the blood sample first. All 755 primary-tumor files were downloaded
and pass the GDC checksum (`src/integration_wgs_cnv_download.py`). In TCGA-GBM, 297 to 310 of 323 samples have an array
call from the same sample vial (`output/integration_wgs_cdkn2a_2026-12-21.json`). Results: `paper/integration_test_ledger.md`.
