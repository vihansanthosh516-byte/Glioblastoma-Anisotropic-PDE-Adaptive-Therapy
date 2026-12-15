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

## 2026-12-13 · molecular assay overlap narrowed

**GLASS.** The [public metadata join](../output/trackA_finish_glass.json) restricts the assay indexes to GLSS-prefixed IDs before clinical lookup. Of 110 shared primary IDs, 95 have grade IV glioblastoma and 84 also have adult age, IDH-wildtype status and agreeing aliquot sample prefixes. The 68 exomes and 16 genomes have different genomic coverage. Ten cases have a NOS classification alongside an IDHwt field. Specimen provenance and treatment timing remain to be verified. A longitudinal cohort selects for repeat surgery.

The [TITAN inventory](../output/trackA_scout_titan.md) finds a schema with integer segments, but anonymous download is unavailable. [Synapse account eligibility](https://docs.synapse.org/synapse-docs/managing-your-account) excludes the student. No access request or agreement. Only independently open evidence is in scope. The [trial audit](../output/trackA_scout_trials.md) found plotted purity fits in the G-SAM release. Plots cannot supply the necessary numerical gene boundaries and CN states.

**CGGA.** The [clinical-table join](../output/trackA_finish_cgga.json) confirms 231 shared WES/RNA identifiers. Of 43 shared primary GBMs, 33 match adult and IDH-wildtype criteria in both records. Only two also have both treatment flags zero. These fields lack treatment dates relative to sampling, so that subset does not define the pretreatment cohort. A shared identifier does not prove same-tissue linkage or availability of absolute copy states. Credit the [CGGA resource](https://doi.org/10.1016/j.gpb.2020.10.005).

**Decision setting.** The [archive evidence](../output/trackA_scout_archive.md) documents actual glioma retesting, limits on tissue release and material attrition. No partner has enacted this triage rule or confirmed a DNA allocation budget. Distinguish a retrospective decision replay from real adoption.

Run `src/trackA_finish_cgga.py` and `src/trackA_finish_glass.py` with the same interpreter for aggregate metadata only. The latter uses public GLASS Consortium identifiers from cBioPortal Datahub, attributed to Varn et al. and Malta et al. under [ODbL](https://github.com/cBioPortal/datahub/blob/master/public/difg_glass/LICENSE).

## 2026-12-13 · additional open releases

The [American study audit](../output/trackA_scout_americas.md) and [BioStudies file manifest](../output/trackA_scout_luna_repositories.md) identify public Mathur supplements for DNA segments and normalized expression. Their strongest advantage is simultaneous DNA and RNA extraction. The ceiling is 10 independent patients, even with many more biopsies. File listings do not prove coverage, compatible RNA processing or eligibility. Preserve the release for a possible independent site. [Precision simulations](../output/trackA_finish_precision.md) show why a small isolated site provides scant calibration information.

The [public GLASS product](../output/trackA_scout_glass_reference.md) has relative ratios. RNA-derived purity would contaminate a DNA reference. The [East Asian audit](../output/trackA_scout_luna_asian_supplements.md) identifies a study using Sequenza with public code and controlled sequencing. [Clinical](../output/trackA_scout_luna_clinical.md), [multiregion](../output/trackA_scout_luna_multiregion.md) and [pan-cancer](../output/trackA_scout_luna_pancancer.md) searches have yet to establish a testable public pool. Missing public evidence does not mean the assays were never performed.

**Current scope.** The student authorized direct inquiries to verified authors if the public search cannot produce a usable pool. This supersedes the earlier permission gap. Ask for a public release pointer or feasibility of independent, study-side scoring and aggregate reporting only. Do not solicit patient records, target frequencies or performance before lock. No credentials, applications, agreements or controlled data transfers.

## 2026-12-13 · study-side contingency

Additional [international projects](../output/trackA_scout_luna_absolute.md), [Hu spatial biopsies](../output/trackA_scout_luna_hu.md) and [GLASS integer-state recovery](../output/trackA_scout_luna_segment.md) remain unverified or restricted. Relative ratios alone cannot identify purity, ploidy and total copies. No new test opened.

After the public searches failed to establish a viable pool, [four individual inquiries](../output/trackA_feasibility_inquiries.tsv) went to the GLASS, EAS-GBM, FAHZZU and GBMPurity investigators. Verification of sent mail establishes dispatch only. No delivery, agreement, data eligibility, usable sample size or promised participation follows from that. Continue open-release checks independently. Only anonymous aggregate planning information is needed at this stage.

## 2026-12-14 · EORTC source study

The original study for the GBMPurity EORTC cohort is [Hoogstrate et al., Cancer Cell](https://doi.org/10.1016/j.ccell.2023.02.019). Treat the secondary analysis and G-SAM as potentially overlapping, never as two independent validations. The secondary group's data permission does not cover this project. The [EGA RNA record](https://ega-archive.org/datasets/EGAD00001007860) and [targeted DNA record](https://ega-archive.org/datasets/EGAD00001004593) describe the source datasets. The [open plot release](https://doi.org/10.5281/zenodo.7147027) contains figures. The [trial inventory](../output/trackA_scout_trials.md) cannot establish full-gene numerical coverage. Neither digitized plots nor purity scores suffice.

The [public-source follow-up](../output/trackA_eortc_public_routes_2026-12-14.tsv) identified the lead contact. A [feasibility inquiry](../output/trackA_feasibility_inquiries.tsv) asks whether targeted DNA resolves the entire interval and whether an open processed resource or on-site aggregate analysis is possible. This is separate from an application or data agreement. No study data opened. Without confirmed interval resolution, specimen linkage and permission for the intended analysis, the contribution to the qualified panel remains unverified.

The [G-SAM code audit](../output/trackA_scout_luna_gsam_code.md) finds that processing scripts refer to relative segment inputs. It does not identify an open numerical absolute-state table. The [workflow review](../output/trackA_scout_luna_workflow.md) documents a real retrospective DNA study with 267 successful array assessments from 309 eligible cases and a separate hospital's financial constraints. These precedents cannot supply a batch capacity for the proposed study.

## 2026-12-14 · HCMI ascertainment

Among [18 potentially eligible HCMI adults](../output/trackA_finish_hcmi_methods.json), 17 have an IDH1 immunohistochemistry method entry and 8 have a targeted sequencing method entry. These groups overlap. No IDH2 method is named. The [enrollment-form and supplement audit](../output/trackA_scout_luna_idh_catalog.md) explains why a method name or generic diagnosis cannot establish IDH-wildtype eligibility. These are unverified cases. The [query](../src/trackA_finish_hcmi_methods.py) requested method names only, with no molecular test results, RNA or DNA assay files.

## 2026-12-14 · additional prospective cohorts

The [public follow-up](../output/trackA_census_v2_followup.md) identified newly diagnosed multi-assay studies with unresolved specimen linkage, absolute DNA segment coverage or public access. Published counts set context without verifying any eligible denominator. Nørøxe and colleagues' prospective study, early N²M² profiling and the Zhao series warrant a release check. New [searches](../output/trackA_census_public_queries_2026-12-14.tsv) did not establish an open release with linked bulk RNA and full-gene integer states. Preserve the seal on every candidate.

After these checks, [two feasibility inquiries](../output/trackA_feasibility_inquiries.tsv) went to the Copenhagen prospective study and N²M² investigators. The [contact verification searches](../output/trackA_feasibility_contact_sources_2026-12-14.tsv) record returned sources. Both inquiries asked about public release or feasibility of study-side aggregate reporting. Archive keys, patient files, approvals and study results were not requested. Neither cohort is qualified by sending an inquiry.

## 2026-12-14 · MOSAIC

The [late query log](../output/trackA_late_public_search_2026-12-14.tsv) and [MOSAIC follow-up](../output/trackA_mosaic_queries_2026-12-14.tsv) led to another original-study candidate. The [study and release audit](../output/trackA_scout_mosaic_public.md) records 89 adult GBM patients reported by the preprint and 10 GBM patients in the controlled EGA window. Neither total establishes the number of patients who pass the joint assay gates. Same-block provenance, treatment exposure at sampling and numerical whole-gene assay resolution remain open. A public reproducibility repository references copy-number inputs without publishing sufficient values or their provenance. The preprint's computational corresponding author received a [feasibility inquiry](../output/trackA_feasibility_inquiries.tsv). The inquiry creates no agreement or commitment to participate.
