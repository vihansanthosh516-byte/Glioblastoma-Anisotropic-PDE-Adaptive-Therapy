# Track A · access and evidence gaps

## 2026-12-13 · confirmation remains sealed

The question is whether bulk RNA can prioritize primary GBM specimens for DNA confirmation of whole-gene CDKN2A zero-copy loss. No training on the [spent test](../output/trackA_handoff_2026-12-13.json). TCGA stays reserved. No access applications or outside contacts made.

**The public assay match is small.** The [GDC inventory](../output/trackA_finish_inventory.json) found 21 HCMI links in a broad diagnosis and morphology screen. The [strict audit](../output/trackA_finish_hcmi.json) retained 20 unique paired patients with primary GBM, including 18 adults with untreated solid tissue. It required both files to link to the same tumor sample and WGS to have a distinct matched blood normal. It excluded models, recurrences and non-primary diagnoses. The two file links excluded by primary diagnosis account for the one-pair difference. The GDC diagnosis is generic. Follow-up metadata names IDH1 for 20 and IDH2 for none. Gene names alone give no evidence of test results. Distinct identifiers and hashes from CPTAC cannot exclude undisclosed re-enrollment. No assay data opened.

**What would unblock a larger independent test.** Obtain confirmation of a primary, untreated, adult IDH-wildtype specimen roster linked to bulk RNA and absolute, purity-aware tumor DNA copy states covering the complete gene. Require non-overlap with training, spent and reserved cohorts. Include all ambiguous and failed assays in flow reporting. A cohort total without a specimen-level join cannot establish power. A discrete deep-deletion code, an arm-level call, expression-inferred CNA or an uncorrected segment ratio cannot replace the reference.

- [GLASS and EGA](../output/trackA_scout_glass.md) show potential data sources. Check the archived TITAN segment product, its access terms and the exact primary intersection. The [public cBioPortal profile](https://github.com/cBioPortal/datahub/blob/master/public/difg_glass/meta_cna.txt) is discrete.
- [CGGA and Asian cohorts](../output/trackA_scout_asia.md) show WES and RNA overlap. Raw WES access is controlled and the needed absolute segment release remains unverified.
- [GEO](../output/trackA_scout_geo.md) has paired array studies. The absolute endpoint and clinical strata remain uncertain.

**Action.** Leave HCMI unopened. Continue metadata checks, formal power calculations, comparator and prior-art work. Institutional access would require a separate user decision before outreach. The [HCMI source](https://gdc.cancer.gov/about-data/publications/HCMI-CMDC-2026) describes the tumor/model distinction. The [GDC assay documentation](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/) describes integer ASCAT copy states.

Reproduce from the checkout with the project Python environment using `-W ignore src/trackA_finish_inventory.py`, then `-W ignore src/trackA_finish_hcmi.py`. These retrieve public metadata only. The saved GDC release and checksums identify the snapshot. Live inventories can drift.
