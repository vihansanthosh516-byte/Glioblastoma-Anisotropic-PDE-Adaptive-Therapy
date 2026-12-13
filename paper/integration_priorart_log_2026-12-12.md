# Prior-art search log for integration plan v3 (2026-12-12)

Plan searched against: `paper/integration_plan_v3_2026-12-12.md` (B, C-S, C-R, A-C link).
Date of all queries: 2026-12-12.

## Method and limits (read first)

- PubMed counts: NCBI E-utilities `esearch` (db=pubmed), fetched through the WebFetch tool. Counts are exact as returned. Titles via `esummary`.
- Europe PMC counts: REST `search` API, `resultType=lite`. Europe PMC treats un-fielded terms loosely (it searches full text), so its counts are inflated and many hits are off-topic. Only PubMed counts are used for verdicts.
- "Google Scholar via web search" was done with the WebSearch tool (a general web search, not Scholar itself). Scholar has no API here. Hit counts are NOT available for web searches; marked "n/a".
- arXiv / medRxiv: no direct API query was run. Covered only through WebSearch and one direct arXiv abstract fetch (2610.08848). A medRxiv/arXiv sweep with their own search boxes is UNVERIFIED and should be repeated by hand.
- Full texts were read for none of the papers except a partial read of Wen 2023 (PMC10860967, first 100,000 of 104,366 characters, via a summarizing model). Everything else is abstract/snippet level. "What they did" lines are from abstracts and search snippets only.
- Bash with curl was blocked in this session, so the E-utilities calls went through WebFetch. Queries with `[dp]` date ranges and quoting were passed exactly as written below.
- No Embase / Scopus / Web of Science / ClinicalTrials.gov search was run. That is a gap.
- A hit list from PubMed was shown to me only for the first 20-60 IDs; I screened titles of the IDs I fetched. Unscreened IDs remain.

---

## Part 1. Required query families

### Q1. pseudoprogression AND decision-analysis family

**Q1-PM (PubMed E-utilities)**
String: `(pseudoprogression OR pseudo-progression) AND ("decision analysis" OR Markov OR "value of information" OR cost-effectiveness OR "confirmation scan" OR "confirmatory MRI")`
Hits: **4** (PMIDs 42787627, 40675718, 40528226, 38926092).
Relevant:
- Ruijters VJ et al. "[18F]FET PET-guided management of pseudoprogression in glioblastoma (FET POPPING): study protocol for a diagnostic randomized clinical trial." Trials 2025;26. DOI 10.1186/s13063-025-08921-8. PMID 40528226. What: RCT protocol, FET PET to guide treatment decisions at suspected PsP. Closeness: addresses the same clinical decision, trial not model, no value-of-information. Moderate.
- Ellingson BM et al. "A Neuroradiologist's Guide to Operationalizing RANO 2.0." AJNR 2024. DOI 10.3174/ajnr.A8396. PMID 38926092. What: how to apply the confirmation rule. Closeness: rule description, no model.
- Pineda Ibarra C. "RANO 2.0: Update..." Radiologia 2025. DOI 10.1016/j.rxeng.2025.101621. PMID 40675718. Review only.
- 42787627 (breast cancer FDG PET): irrelevant.

**Q1-EPMC (Europe PMC)**
String: `(pseudoprogression OR pseudo-progression) AND ("decision analysis" OR Markov OR "value of information" OR cost-effectiveness OR "confirmation scan" OR "confirmatory MRI")`
Hits: 10,404 (un-fielded, mostly cost-effectiveness papers in other cancers). First 25 screened: only one item about pseudoprogression (CAR-T, PMID 42148457, irrelevant). No glioma decision model.

**Q1-extra (PubMed)**
String: `(glioblastoma OR glioma) AND ("value of information" OR EVPPI OR EVSI OR "decision analytic" OR "Markov model") AND (MRI OR imaging OR surveillance OR progression)`
Hits: **21** (IDs 42410281, 42159181, 41584616, 40818317, 38883194, 38375030, 33449801, 33130929, 31897155, 31127507, 29468446, 28666368, 27177573, 26014296, 25714513, 24187330, 23935155, 19397578, 19018153, 22375091, 15780914). I fetched summaries of the first 8 only; the other 13 titles were not screened.
Relevant: none about PsP or confirmation timing. Cost-effectiveness models exist for bevacizumab+lomustine (Chen 2024, 10.3389/fpubh.2024.1410355), TMZ in India (Gupta 2021, 10.1200/GO.20.00288), Markov vs partitioned survival (Connock 2021, 10.1007/s10198-020-01239-z), vorasidenib (Kessel 2026, 10.1002/cncr.70463). None treats PsP as a latent state. No VOI/EVPPI/EVSI paper in glioma found among screened hits.

**Q1-web-A (WebSearch, Scholar proxy)**
String: `pseudoprogression glioblastoma Markov decision model rescan versus act immediately value of information`
Hits: n/a. Result: no decision model. Returned clinical PsP papers (Hoosemans 2025, Blakstad 2024, 130-patient cohort with 15/19/23% PsP by RANO/MacDonald/RECIST).

**Q1-web-B (WebSearch)**
String: `cost-effectiveness decision tree perfusion MRI OR PET pseudoprogression glioblastoma surgery versus observation expected value`
Hits: n/a.
Relevant:
- Baguet T et al. "Cost-effectiveness of [18F]FET for temozolomide therapy assessment in GBM." Front Oncol 2019;9:814. DOI 10.3389/fonc.2019.00814. PMC6722181. What: decision tree, FET PET vs MRI to identify non-responders; ICER about 1,360 EUR per extra non-responder found. Closeness: a decision-tree economic model of imaging after GBM therapy, but about non-response, not a PsP confirmation/rescan policy, no EVPPI. Moderate-low.
- Rosen J et al. J Nucl Med 2022;63:1677. Serial FET PET after adjuvant TMZ, decision tree, German payer. (DOI not retrieved.) Low-moderate.

**Q1-web-C (WebSearch)**
String: `arXiv medRxiv glioblastoma progression pseudoprogression confirmation scan policy decision-analytic model`
Hits: n/a. No preprint decision-analytic model found. Returned image classifiers (arXiv 2511.18595) and radiomics.

### Q2. RANO 2.0 / mRANO confirmation derivation or validation

**Q2-PM**
String: `glioblastoma AND ("RANO 2.0" OR mRANO) AND (confirmation OR confirmatory) AND (validation OR derivation)`
Hits: **2** (42547659, 42352407). Both off-target (an MR-fingerprinting feasibility study, Ju 2026, 10.1007/s11060-026-05735-9; an endpoint-standardization review, Watanabe 2026, 10.3390/cancers18121872). Not close.

**Q2-EPMC**
Same string. Hits: 140. Relevant first-page items:
- Heugenhauser J et al. "Volumetric MRI-based response assessment and prognostic value in newly diagnosed GBM: RANO 2.0 vs mRANO vs RANO." Neurooncol Adv 2026. DOI 10.1093/noajnl/vdag032. PMID 41835953. What: compares criteria for prognostic value. Closeness: evaluates criteria sets, not a contradiction-rate estimate. Moderate.
- Siakallis L, Bisdas S. "Automated RANO 2.0-aligned response assessment... external evaluation." Cancers 2026. DOI 10.3390/cancers18203383. PMID 42938915. Automation; low.
- Conference abstracts (Neuro Oncol 2025 IMG-143 "AI-guided RANO 2.0 assessment and pseudoprogression incidence"): PsP incidence by measurement method. Low-moderate. Not read.

**Q2-web (WebSearch)**
String: `Ellingson mRANO confirmation of progression 12 weeks radiographic progression after chemoradiation confirmatory scan modified RANO`
Hits: n/a. Found the original mRANO paper and RANO 2.0 text (see Part 2).

### Q3. PsP incidence / cumulative incidence / competing risk

**Q3-PM**
String: `(pseudoprogression OR pseudo-progression) AND (incidence OR "cumulative incidence" OR "competing risk") AND glioblastoma`
Hits: **67** (60 IDs returned; 7 not returned). Screened titles of the 17 most recent and relevant (list below). None uses a competing-risk cumulative incidence of contradiction. The remaining ~43 older IDs were NOT screened.
Relevant:
- Hoosemans LJN et al. "Clinical predictors of pseudoprogression in glioblastoma: a retrospective cohort analysis." J Neurooncol 2025;176:42. DOI 10.1007/s11060-025-05299-0. PMID 41134378. What: 175 eligible of 424; PsP/TP/mixed response assigned by first event, with TP within 3 months = mixed; PsP 29.1% (as cited in plan; the number itself was not retrieved by me). Closeness: HIGH for the concept of "an early call later contradicted within 3 months", but a descriptive classification, no cumulative-incidence/competing-risk estimate, no by-time-since-RT bins.
- Blakstad H et al. "Incidence and outcome of pseudoprogression after radiation therapy in glioblastoma patients: a cohort study." Neurooncol Pract 2024. DOI 10.1093/nop/npad063. PMID 38222046. What: PsP incidence by three criteria (15/19/23%), survival. Closeness: moderate; incidence by definition, no time-to-contradiction model.
- Hagiwara A et al. "Incidence and features of clinically defined pseudoprogression in newly diagnosed GBM." J Neurooncol 2022. DOI 10.1007/s11060-022-04088-3. PMID 35842871. Clinically defined PsP incidence; moderate-low.
- Youssef G et al. (see Part 2).
- Seyve A 2023 (IDH-mutant HGG PsP incidence, 10.1093/neuonc/noac194, PMID 35953421) and Wetzel EA 2023 (IDH-mutant, 10.1093/noajnl/vdad028, PMID 37128507): different population; low.
- Moon HH 2021 (RANO refinement, IDH-wt GBM, 10.1186/s12885-021-08414-2, PMID 34074252): low.
- Kinoshita M 2025 (image re-evaluation of JCOG0911, 10.2463/mrms.mp.2024-0103, PMID 39567017): re-reading trial scans, PsP rates; low-moderate.
- 2018 J Neurooncol (s11060-018-2896-3, authors not retrieved) compared three progression definitions (earliest radiological progression vs last progression before death); closeness moderate (it re-labels early calls using later scans). Not read.

**Q3-multistate (PubMed)**
String: `(pseudoprogression OR "early progression") AND (glioblastoma) AND ("multistate" OR "Markov" OR "Fine-Gray" OR "Aalen-Johansen" OR "landmark" OR "time-to-confirmation")`
Hits: **3** (41483635, 28678383, 20167815). Screened: Harley 2026 NZ cohort (10.1016/j.jocn.2025.111833), Field 2017 CABARET early MRI (10.1002/cncr.30838), Polley 2010 6-month PFS (10.1093/neuro-oncol/nop034). None models call reversal. Not close.

**Q3-EPMC**
Same Q3-PM string. Hits: 3,007 (un-fielded). First 5 titles off-target. Not used.

**Q3-web**
String: `site:pubmed.ncbi.nlm.nih.gov glioblastoma first progression call later reversed "pseudoprogression" cumulative incidence competing risk death serial MRI labels`
Hits: n/a. Search tool's own conclusion: no paper applies cumulative incidence with death as a competing risk to PsP labels. Matches my reading.

**Q3-PM-web attempt**: a direct PubMed website query (`contradicted OR reversal OR reclassified OR discordant`) was blocked by a cookie wall; NOT run. UNVERIFIED.

### Q4. Surveillance MRI schedule/interval models

**Q4-PM**
String: `glioblastoma AND (surveillance OR follow-up) AND MRI AND (schedule OR interval) AND (model OR optimization)`
Hits: **80** (40 IDs returned). Screened titles of 20: none is an interval model; mostly radiomics/imaging. Not-screened: 20 returned + 40 not returned.

**Q4-PM-narrow**
String: `(glioblastoma OR glioma) AND "MRI surveillance" AND ("cost-effectiveness" OR "optimal" OR "risk-based" OR "schedule")`
Hits: **2** (33674870, 26722760).
Relevant:
- Lim-Fat MJ. "Optimal MRI surveillance schedule for high-grade glioma" (editorial). Neuro Oncol 2021;23(5). DOI 10.1093/neuonc/noab053. PMID 33674870. Comments on Ji et al.
- (26722760: pediatric pilocytic astrocytoma recurrence; irrelevant.)

**Q4-EPMC**: hits 5,659 un-fielded; first 5 off-target.

**Q4-web**
String: `Ji 2021 Neuro-Oncology MRI surveillance schedule glioblastoma risk group parametric progression-free survival optimal follow-up`
Hits: n/a.
Relevant:
- Ji (first author per plan) et al. "Radiological assessment schedule for high-grade glioma patients during the surveillance period using parametric modeling." Neuro Oncol 2021;23:837 (online 2020). DOI 10.1093/neuonc/noaa250. What: parametric PFS model, schedule by IDH/risk group, AA and GBM. Closeness: HIGH for "model-based MRI schedule", no PsP, no confirmation decision, no value of information. (Full text not read; PsP absence is from plan and editorial snippet only.)
- INTERVAL-GB, Imaging timing after surgery for GBM, J Neurooncol 2024 (s11060-024-04705-3; PMC11341661): practice audit of timing; adherence to NICE 52.8%, EANO 24.9%. Low.

**Q4-web-HK**
String: `HK-GBM ESMO Asia 2023 603P MRI surveillance schedule glioblastoma 15% event rate`
Result: Abstract 603P "An individualised postoperative radiological surveillance schedule for IDH-wildtype glioblastoma patients (HK-GBM registry)", ESMO Asia 2023. n=228, piecewise exponential, 15% event-yield-per-scan criterion; GTR scan about every 9 weeks to 86 weeks, residual every 7 weeks to 75 weeks. Closeness: HIGH for the schedule idea, no PsP in the abstract snippet. Full abstract still not read (plan's [open] item stays open for the last clause).

### Q5. CDKN2A AND glioblastoma AND survival AND (TCGA OR copy number), 2020-2026

**Q5-PM**
String: `CDKN2A AND glioblastoma AND (progression-free OR PFS OR survival) AND (TCGA OR "copy number") AND 2020:2026[dp]`
Hits: **31** (31 IDs). Screened all 28 titles from the esummary batch. None is a TCGA IDH-wt TMZ-era zero-copy PFI landmark analysis. Relevant:
- Kim Y et al. "Precision prognostication in glioblastoma, IDH-wildtype through multi-cohort validation of genomic alterations." Acta Neuropathol Commun 2026. DOI 10.1186/s40478-026-02420-w. PMID 43114504. What: multi-cohort prognostic genomic alterations in IDH-wt GBM (CDKN2A likely among them; content not read). Closeness: HIGH for C-R; MUST be read before lock. UNVERIFIED whether it uses TCGA, ASCAT, or PFS.
- Yan Y et al. "Landscape of genomic alterations in IDH wild-type GBM identifies PI3K as a favorable prognostic factor." JCO Precis Oncol 2020. DOI 10.1200/PO.19.00385. PMID 35050747. Closeness: moderate.
- Yokoda RT et al. "CDKN2A mutations have equivalent prognostic significance to homozygous deletion in IDH-mutant..." J Neuropathol Exp Neurol 2023. DOI 10.1093/jnen/nlad063. PMID 37550258. IDH-mutant; low.
- Lee GWS et al. 2026 (molecular subtypes under WHO 2021, 10.1093/noajnl/vdag247, PMID 42891017); Lachance DH 2026 (10.1093/noajnl/vdaf260, PMID 41908146): comparisons of genomic alterations; low-moderate.
- Nam Y et al. Genome Med 2023 (10.1186/s13073-023-01165-8, PMID 36915208): IDH-wt GBM chemoresistance features, includes CDKN2A deletion in pharmacogenomic profiling; moderate-low.
- Gonçalves PG, Anticancer Res 2022 (10.21873/anticanres.16036, PMID 36288884): pan-cancer chr9p21 deletion in silico; low-moderate.

**Q5-PM-narrow**
String: `CDKN2A AND (glioblastoma) AND (TCGA) AND ("progression-free" OR "progression free interval" OR recurrence) AND (IDH-wildtype OR "IDH wild-type")`
Hits: **3** (36915208, 35050747, 31177992). Same papers as above plus Mirchia K, Acta Neuropathol Commun 2019, total CNV in astrocytomas (10.1186/s40478-019-0746-y, PMID 31177992), low.

**Q5-EPMC**
String: `CDKN2A AND glioblastoma AND (progression-free OR PFS OR survival) AND (TCGA OR "copy number") AND PUB_YEAR:[2020 TO 2026]`
Hits: 3,683 (un-fielded). Surfaced Kim 2026 (above) and "Chromosome 14q loss ... IDH-wildtype GBM" (2026, PMID 43007519; low).

**Q5-web (Scholar proxy)**
String: `Google Scholar CDKN2A homozygous deletion IDH-wildtype glioblastoma progression-free survival TCGA ASCAT copy number temozolomide`
Hits: n/a.
Relevant (benchmarks already in the plan; confirmed to exist):
- PMC7668466, "Prognostic impact of CDKN2A/B deletion, TERT mutation, and EGFR amplification on histological and molecular IDH-wildtype glioblastoma" (150 pts; NGS; HR 2.02 for PFS in a multivariable table; the plan cites OS HR 1.57 as "Ma 2020"). Authors/journal not retrieved here.
- Springer s12672-022-00590-2 ("Hsu 2022" in plan): adjusted OS HR 2.19, 95% CI 1.34-3.58 (from snippet). Not read in full.
- PMC8124111, "Clinical significance of CDKN2A homozygous deletion in combination with methylated MGMT status for IDH-wildtype GBM" (Cancer Med 2021, Japan, n=100): effect confined to MGMT-unmethylated; authors state not reproducible in TCGA. Closeness HIGH for C-R, especially the TCGA null and MGMT interaction.
- PMC11505494, "CDKN2A homozygous deletion is a stronger predictor of outcome than IDH1/2-mutation in CNS WHO grade 4 gliomas" (2024). Moderate.
- Noack D, Wach J et al. "Homozygous CDKN2A/B deletions in low- and high-grade glioma: a meta-analysis of individual patient data and predictive values of p16 immunohistochemistry testing." Acta Neuropathol Commun 2024. DOI 10.1186/s40478-024-01889-7. What: IDH-wt: median OS 13.0 vs 18.0 months, HR 1.5 (1.1-2.1), 4 articles/714 participants. Closeness: HIGH (benchmark for C-R).

### Q6. CDKN2A AND pseudoprogression; CDKN2A AND radiotherapy response

**Q6a-PM**
String: `CDKN2A AND pseudoprogression`
Hits: **4** (41007699, 40440464, 39590169, 30773189). Screened:
- Fernandez C et al. "Radiotherapy in glioblastoma multiforme: evolution, limitations, and molecularly guided future." Biomedicines 2025. DOI 10.3390/biomedicines13092136. PMID 41007699. Review; mentions both terms, no CDKN2A-PsP data (not read in full). Low.
- Lasica AB et al. Neuro Oncol 2025 (10.1093/neuonc/noaf133, PMID 40440464): IDH-mutant astrocytoma grade 4, CDKN2A/B and radiological predictors; mentions PsP? Not read. Low-moderate.
- Diaz MA 2024 (FGFR3-FAS fusion case, 10.3390/curroncol31110539), Yang K 2019 Radiother Oncol (radiogenomics of RT response in primary GBM, 10.1016/j.radonc.2018.11.025, PMID 30773189; moderate-low: genes vs RT response, not PsP).
Result: **no paper linking CDKN2A status to PsP incidence found.**

**Q6a-EPMC**: `CDKN2A AND pseudoprogression`. Hits 452 (un-fielded). Same papers; no direct CDKN2A-PsP study seen in the first 10.

**Q6b-PM**
String: `CDKN2A AND ("radiotherapy response" OR "radiation response" OR radioresistance) AND glioma`
Hits: **5** (32990677, 24632607, 16786135, 15978739, 9045893).
- Deland K et al. "Tumor genotype dictates radiosensitization after Atm deletion in primary brainstem glioma models." J Clin Invest 2021. DOI 10.1172/JCI142158. Preclinical; Ink4a/Arf status matters. Low-moderate.
- Camacho CV 2015 Oncogene (10.1038/onc.2014.29): DSBs plus loss of Ink4/Arf; preclinical. Low.
- Simon M et al. "Role of p16 and p14ARF in radio- and chemosensitivity of malignant gliomas." Oncol Rep 2006 (PMID 16786135). Low-moderate.
- Shih HA et al. "Genetic analyses for predictors of radiation response in glioblastoma." IJROBP 2005. DOI 10.1016/j.ijrobp.2005.03.059. Moderate-low (older, small).
- Miyakoshi J 1997 Jpn J Cancer Res (10.1111/j.1349-7006.1997.tb00298.x): p16-deleted glioma cell radiosensitivity; low.
Result: radiosensitivity link is biologically plausible and old; no clinical TCGA PFS-from-landmark analysis.

### Q7. RNA/expression predicting CDKN2A homozygous deletion

**Q7-PM**
String: `(RNA OR expression) AND CDKN2A AND "homozygous deletion" AND (predict OR classifier) AND (glioma OR cancer)`
Hits: **76** (40 IDs returned; 20 titles screened). Nearly all are IHC (MTAP/p16) surrogates, radiomics, or deletions reported in cohorts. No RNA-seq classifier for CDKN2A zero-copy found among screened hits. Relevant neighbours:
- Dono A et al. "MTAP immunohistochemistry as a surrogate marker of CDKN2A loss in brain tumors: a meta-analysis." J Neuropathol Exp Neurol 2025. DOI 10.1093/jnen/nlaf033. PMID 40249413. Protein surrogate; moderate (same goal: cheaper proxy for DNA label; different modality).
- Salzano S et al. Ann Diagn Pathol 2025 (10.1016/j.anndiagpath.2025.152524, PMID 40638988): MTAP/p16 IHC multicentre; moderate-low.
- Masuda K et al. Cureus 2025 (10.7759/cureus.87747, PMID 40786409): 11C-MET PET predicts EGFR and CDKN2A/B HD; low-moderate (imaging proxy).
- Wolf T et al. "Challenging CDKN2A assessment in BRAF-altered gliomas..." Acta Neuropathol Commun 2025 (10.1186/s40478-025-02089-7, PMID 40790602): assay discordance; moderate-low (supports label noise).
- Tuncal A et al. "A reproducible transcriptomic risk score refines prognosis beyond WHO molecular classification in LGG." Int J Mol Sci 2026 (10.3390/ijms272210487, PMID 43092107): RNA risk score vs molecular class; moderate-low.

**Q7-PM-narrow**
String: `CDKN2A AND (glioblastoma OR glioma) AND ("homozygous deletion" OR "copy number") AND (RNA-seq OR "gene expression" OR transcriptom*) AND (predict* OR classif* OR surrogate)`
Hits: **21** (IDs listed in raw output; 9 screened, same as above plus Varachev 2024 10.3390/ijms252313004). None is an RNA classifier for CDKN2A zero-copy.

**Q7-EPMC**
Same Q7-PM string. Hits: 1,693 (un-fielded). First 10 off-target.

**Q7-web (Scholar proxy)**
String: `predict CDKN2A homozygous deletion from RNA expression glioma classifier transcriptome copy number inference`
Hits: n/a. Search tool's own conclusion: none found; neighbours are DNA methylation-array/DNAseq inference (GLASS; PMC10479907 is GLASS CDKN2A status inference), p16 IHC, and radiomics (292-patient model; arXiv 2309.09816, a PACS-based imaging predictor of CDKN2A allelic status).

**Q7-web-B**
String: `CDKN2A MTAP mRNA expression low predicts homozygous deletion TCGA glioblastoma gene expression surrogate AUC`
Hits: n/a.
Relevant: PMC3460955 "Amplified and homozygously deleted genes in glioblastoma: impact on gene expression levels" (authors/journal not retrieved). Reports that homozygous 9p21 deletion lowers MTAP mRNA in TCGA-GBM (p < 0.01) and that the DNA-RNA association was restricted mainly to MTAP/CDKN2A region genes. Closeness: moderate-high as proof that RNA carries deletion signal; no classifier/AUC, no probability calibration, no use for prognostic information.

---

## Part 2. Papers requested to read

- **Wen PY et al. RANO 2.0.** J Clin Oncol 2023;41:5187-5199. DOI 10.1200/JCO.23.01059. PMID 37774317. PMC10860967 (read 100,000 of 104,366 chars).
  Finding on confirmation rule derivation: it is a working-group recommendation. Support: PsP "up to 30-40%" in first 12 weeks from literature; the Youssef analysis (poor PFS-OS correlation early); limited pathology reliability. No quantitative derivation or validation of the 12-week window, the 4- or 8-week repeat interval, or an expected-harm calculation appears in the text read. Data Supplement not read. Implication: C-S's "decision model to compare confirmation policies" has no direct quantitative precedent here.
- **Youssef G et al.** "Evaluation of Standard RANO, Modified RANO, and Immunotherapy RANO in newly diagnosed and recurrent glioblastoma." J Clin Oncol 2023;41:3160-3171. PMID 37027809. 526 newly diagnosed and 580 recurrent GBM. PFS-OS Spearman 0.69 (RANO) vs 0.67 (mRANO) in nGBM. Confirmation scan within 12 weeks of RT end associated with better PFS-OS correlation; post-RT baseline trended better. Closeness to B: MODERATE-HIGH (the evidence base for the rule; endpoint-surrogacy, not the probability of contradiction; trial data, not call-level reversal). Abstract-level only.
- **Ellingson BM, Wen PY, Cloughesy TF.** "Modified criteria for radiographic response assessment in glioblastoma clinical trials." Neurotherapeutics 2017;14:307-320. DOI 10.1007/s13311-016-0507-6. PMC5398984. Proposes post-RT baseline, volumetric measurement, subtraction maps, and treatment-agnostic rubrics for PsP/pseudoresponse; mRANO requires repeat MRI to confirm progression. A consensus proposal, no probability-of-contradiction estimate (abstract-level).
- **STRIDE** arXiv:2610.08848 (Guo W, Yin C, Giglio P, Cao W, Zhang P, Mirzaei G; 2 Oct 2026). Abstract-level read only: paired scans + interval, 3-class (SD/PsP/TP), Burdenko, macro ROC-AUC 0.816, macro F1 0.796. Reversals, contradiction, confirmation delay and competing risks: not mentioned in abstract. Full text not read: the plan's [open] item stays open.
- **Guo W, Mirzaei G.** "Timepoint-specific benchmarking of deep learning models for glioblastoma follow-up MRI." arXiv:2511.18595; Cancers 2026;18:36. Burdenko n=180. Note: consolidates visit labels into one patient label (any TP overrides; PsP only if latest visit PsP and no earlier TP; stable if 3 or more consecutive stable). F1 0.44 to 0.53 from first to second follow-up timepoint. Closeness to B: HIGH on data (same cohort, label handling is one-label-per-patient and so discards reversals), LOW on method.
- **Baguet 2019, Rosen 2022:** see Q1-web-B.
- **Ji 2021, HK-GBM 603P:** see Q4.
- **Burdenko-related:** Gomaa Sci Rep 2025 (59 pts, AUC 0.75, per plan; not re-retrieved here); arXiv 2502.03999 self-supervised multimodal PsP vs progression on Burdenko (n=59) and UKER (n=20); PMC12085623 (same work, journal version). Image classifiers.
- **PubMed "Burdenko" query:** `glioblastoma AND (Burdenko OR "Burdenko-GBM-Progression")`, hits **193** (30 IDs returned). Title screening NOT done; mostly Burdenko Institute authorship not dataset use. Count recorded only.

---

## Part 3. Verdicts

Search is title/abstract-level with the limits above. "OPEN" means not found, not proven absent.

### B. Competing-risk cumulative incidence of contradiction of a first progression call within 12 weeks, from serial labels
**Verdict: OPEN** (concept partly seen descriptively).
Closest 3:
1. Hoosemans 2025, J Neurooncol, 10.1007/s11060-025-05299-0 (mixed response = early PsP-like change then TP within 3 months; descriptive, first-event assignment, no CIF, no competing death, no time-since-RT bins).
2. Youssef 2023, J Clin Oncol, PMID 37027809 (confirmation within 12 weeks improves PFS-OS correlation; surrogacy, not contradiction probability).
3. Guo and Mirzaei 2026, Cancers 18:36 / arXiv 2511.18595 (same Burdenko labels, collapses to one label per patient, so ignores reversal timing).
Honest novelty sentence: "To our knowledge, no published analysis estimates the cumulative incidence of contradiction of a first progression call within a fixed 12-week window, with death as a competing event and stratified by time since radiotherapy, from serial clinical response labels; prior Burdenko work treats the labels as per-visit or per-patient classification targets for imaging models, and prior PsP incidence studies report a single incidence by definition. This rests on PubMed, Europe PMC and web searches that were not exhaustive (Embase, Scopus and full-text screening of about 40 older PubMed hits were not done)."

### C-S. PsP-aware confirmation/rescan decision model with EVPPI/EVSI and biomarker threshold
**Verdict: OPEN** (decision-tree and schedule-model neighbours exist; none combines PsP latent state, confirm/rescan policies and VOI).
Closest 3:
1. Ji et al. 2021, Neuro Oncol 23:837, 10.1093/neuonc/noaa250 (parametric-PFS surveillance schedule by risk group; no PsP, no confirmation decision, no VOI).
2. Baguet 2019, Front Oncol 9:814, 10.3389/fonc.2019.00814 (decision-tree cost-effectiveness of FET PET after TMZ; imaging strategy economics, no PsP-aware rescan timing, no EVPPI).
3. Wen 2023 RANO 2.0, 10.1200/JCO.23.01059 (the rule being modelled; no quantitative derivation of the 12-week/4-8-week choices in the text read). HK-GBM 603P (15% event-yield schedule) is the fourth neighbour.
Honest novelty sentence: "We found no published decision-analytic or value-of-information model that treats pseudoprogression as a latent state and compares act-now, fixed-interval rescan and RANO 2.0 confirmation policies, or that reports an EVPPI/EVSI ranking and a minimum biomarker effect that changes the policy; related work covers imaging-modality cost-effectiveness (FET PET) and risk-based surveillance schedules without PsP. Absence was checked in PubMed, Europe PMC and web searches only; ClinicalTrials.gov, Embase and health-economics databases were not searched."
Avoid wording: "first optimized schedule" (Ji 2021 and HK-GBM are scheduling models).

### C-R. CDKN2A zero-copy (ASCAT3) and progression in TMZ-era IDH-wt TCGA-GBM
**Verdict: PARTLY DONE.** CDKN2A deletion as an adverse prognostic marker in IDH-wt GBM is established across several cohorts; the specific design is not found.
Closest 3:
1. Noack et al. 2024, Acta Neuropathol Commun, 10.1186/s40478-024-01889-7 (IPD meta-analysis, IDH-wt HR 1.5, 1.1-2.1; benchmark).
2. Kim Y et al. 2026, Acta Neuropathol Commun, 10.1186/s40478-026-02420-w (multi-cohort IDH-wt GBM genomic alteration prognostication; NOT read; may overlap TCGA use; must be read before lock).
3. Japan cohort, Cancer Med 2021, PMC8124111 (CDKN2A HD effect confined to MGMT-unmethylated; no replication in TCGA). Next: Hsu 2022 (HR 2.19) and PMC7668466 (HR 2.02 PFS, 1.57 OS).
Honest novelty sentence: "CDKN2A homozygous deletion is a known adverse factor in IDH-wildtype glioblastoma; what we add is an estimate that uses an array-based ASCAT3 zero-copy definition, mutation-defined IDH status, a TMZ-era TCGA subset with a 6-month landmark and PFI outcome, and a pre-computed minimum detectable hazard ratio, with null results reported as inconclusive below that bound. We did not find another TCGA analysis with this combination, but Kim 2026 was not read and TCGA CDKN2A survival analyses are commonly embedded in pan-cancer or multi-cohort papers that our searches would not surface."
Also not found: any CDKN2A-PsP association (Q6a).

### A-C link. RNA-estimated CDKN2A probability vs DNA label for prognostic information
**Verdict: OPEN** for the specific comparison; **PARTLY DONE** for the component facts (RNA tracks 9p21 deletion; protein/imaging surrogates exist).
Closest 3:
1. PMC3460955 "Amplified and homozygously deleted genes in glioblastoma: impact on gene expression levels" (TCGA-GBM: 9p21 deletion lowers MTAP mRNA; no classifier, no prognosis).
2. Dono A et al. 2025, J Neuropathol Exp Neurol, 10.1093/jnen/nlaf033 (MTAP IHC meta-analysis as surrogate for CDKN2A loss; protein modality).
3. GLASS CDKN2A status inference from DNAseq/methylation (PMC10479907) or the 292-patient radiomics predictor (arXiv 2309.09816 related; both non-RNA).
Honest novelty sentence: "We found no published RNA-based classifier of CDKN2A zero-copy loss in glioblastoma, and no study that asks whether an RNA-derived probability carries prognostic information comparable to the DNA call; known surrogates are immunohistochemistry (MTAP, p16), imaging and DNA-methylation inference. Evidence is from limited queries; generic expression-to-copy-number inference tools (e.g., RNA-based CNV callers) were not searched by name and could apply."

## Open follow-ups before lock

1. Read Kim 2026 (PMID 43114504) in full for TCGA/ASCAT/PFS overlap with C-R.
2. Read STRIDE full text; read Hoosemans 2025 full text and the 2018 J Neurooncol progression-definition paper (s11060-018-2896-3) for how they handle early-call reversals.
3. Screen the ~43 unscreened older PubMed hits of Q3-PM and the 13 unscreened Q1-extra hits.
4. Hand-run medRxiv and arXiv search boxes, ClinicalTrials.gov, Embase/Scopus; search "RNA-seq copy number inference CDKN2A" by tool name.
5. HK-GBM full abstract last clause and Ji 2021 full text (confirm no PsP).


## Round 2 additions (2026-12-12)

Tools this round: WebFetch (PMC HTML summarised by a small model; NCBI E-utilities esearch/esummary/efetch via WebFetch; Bash curl was blocked again) and WebSearch. Quoted numbers from Kim 2026 come from a model summary of the PMC HTML, not my own read of the raw text; figures and supplement were NOT available. Re-check the key HR in the PDF before citing.

### Correction notes to Round 1
- Old line 131 (Kim 2026 "UNVERIFIED whether it uses TCGA, ASCAT, or PFS"): now partly resolved, see R2-1. Kim is PMC13818142, Acta Neuropathol Commun 2026;14:247.
- Old lines 12 and 14: E-utilities still went through WebFetch this round; nothing in Round 1 is changed.

### R2-1. Kim Y et al. 2026 (PMC13818142), full-text read
- Cohorts: Asan (institutional) 470 adult-type diffuse gliomas of which 339 GBM, enrolled 2017-05 to 2021-11; external GBM via cBioPortal: CPTAC 90, GLASS 106, MSKCC 410, TCGA 234 (external total 840). Internal inconsistency: Methods also say "Of the 217 initially enrolled patients, 43 excluded" (unexplained).
- CN method: Asan = in-house OncoPanel NGS, CNVkit. External = "GISTIC 2.0 values (-2 to 2)" stated generally; segment-mean thresholds (AMP >=0.5, DEL <=-0.5) given only for GLASS. TCGA-specific method not stated cohort by cohort; ASCAT not mentioned.
- IDH-wt: "wildtype for IDH1/2" by mutation (IDH1 R132, IDH2 R172) in Asan; method for external cohorts not described. WHO 2021 diagnosis, no methylation profiling.
- Outcome: OS primary (diagnosis to death). PFS secondary: Asan = radiological/clinical progression or death; TCGA and MSKCC = cBioPortal PFS variable; GLASS/CPTAC = time to 2nd operation (labelled exploratory).
- TCGA-specific CDKN2A/B HR: NOT reported in the text. Text says only that CDKN2A/B "exhibited inconsistent results, with only a modest trend toward reduced survival across cohorts". Fig 2e (TCGA KM) and Suppl Fig 7 not visible to me: UNVERIFIED.
- Landmark / TMZ restriction / diagnosis-year restriction in external cohorts: none described. Asan: 74.6% received standard treatment; Stupp is a descriptive variable only. Asan multivariable covariates: MGMT, age, KPS<80, bilaterality.
- CDKN2A/B HD (Asan): Results and Abstract OS HR 1.38 (95% CI 1.05-1.80), P=0.020, median OS 13.4 vs 19.9 mo. Discussion states "HR = 1.41" with no CI (discrepancy; Results/Abstract value is the citable one). PFS HR 1.40 (1.05-1.85), P=0.020, Asan multivariable.
- Verdict for planned TCGA analysis (ASCAT3 zero-copy, mutation-defined IDH-wt, dx>=2005, strict RT+TMZ, landmark, PFI): NOT covered by Kim. Kim uses GISTIC-style calls, no treatment/landmark/year restriction, no TCGA CDKN2A HR; its signal is from the Asan panel cohort. Kim is the closest published pairing (multi-cohort incl. TCGA, CDKN2A/B, OS+PFS) and must be cited and distinguished; Asan HR 1.38 is a usable external benchmark. Caveat: figure/supplement content unseen.

### R2-2. Additional PubMed searches (esearch, db=pubmed, retmode=json, 2026-12-12)

| ID | Exact string | Hits |
|---|---|---|
| R2a | (glioblastoma OR glioma) AND ("confirmed progression" OR "confirmation of progression") AND (reversal OR "subsequent scan" OR "false progression") | 333 |
| R2b | pseudoprogression AND (cost-effectiveness OR "cost effectiveness" OR "decision analytic" OR "decision tree") | 4 |
| R2c | (glioma OR glioblastoma) AND (PET OR perfusion) AND ("decision analysis" OR "cost-effectiveness") | 10 |
| R2d | pseudoprogression AND MGMT AND (incidence OR timing) | 15 |
| R2e | glioblastoma AND pseudoprogression AND ("time-dependent" OR "time since radiotherapy" OR "weeks after") | 66 |
| R2f | iRANO OR "immunotherapy response assessment" AND confirmation AND glioma | 5 |

Notes: R2a count of 333 is inflated by loose term matching ("reversal" hits basic-science papers). I screened titles of the first 40 IDs: none concerns progression confirmation or reversal (all basic science, case reports, reviews). 293 IDs UNSCREENED. R2e: screened titles of 35 of the first 40 IDs (5 not shown; 26 IDs unreturned). R2f: PubMed OR/AND precedence is not parenthesised as the user wrote it; run as given.

Relevant hits and closeness (B = fixed-window competing-risk CIF of first-call contradiction by time since RT; C-S = PsP latent-state decision/VOI model, act-now vs rescan vs RANO 2.0 confirmation; Mech = P(TP | enhancement, t) from competing TP vs PsP incidence):
- Baguet 2019 Front Oncol (PMID 31555584), FET PET decision tree vs MRI after TMZ: C-S low-moderate (decision tree, non-responders not PsP). B none. Mech none.
- Rosen 2022 J Nucl Med (35422443), FET PET cost-effectiveness early TMZ response: C-S low-moderate. Others none.
- Heinzel 2012 (22419752, 22419257), 2013 (23785172): FET PET cost-effectiveness in surgery/target selection/bevacizumab: C-S low (economic imaging models, no PsP latent state).
- FET POPPING protocol (40528226, Ruijters 2025): clinical RCT of FET-guided PsP management; appears in R2b, R2c, R2e. C-S moderate for the decision, not a model.
- Richter 2021 J Clin Med (33562558, DSC perfusion progression vs PsP); Werner 2021 CCR (33947699, PsP after lomustine-TMZ, PsP in 11/23 = 48%, 5-25 wk, median 9 wk); Li 2021 Front Oncol (33959496, PsP vs early TP in IDH-wt GBM); Park 2023 Eur Radiol (37848773); Jang 2026 Neurooncol Adv (42046770, dynamic FET for PsP); Donnini 2026 (43009619, serial LDH for TP vs PsP); Schmitz-Abecassis 2023 (37908765, early MRI phenotypes and survival); Pasqualetti 2022 Radiol Med (35608757, MRI after postop RT in decision-making): diagnostic/classifier or descriptive. B low, C-S low, Mech low. None gives P(TP|enhancement,t).
- Brandes 2008 JCO (18445844): see R2-3. Mech moderate (PsP incidence by MGMT), no time axis.
- Youssef 2023 JCO (37027809, RANO vs mRANO vs iRANO), Wen 2023 JCO (37774317, RANO 2.0), Ellingson 2021 CCR (33863808, mRANO/iRANO/RANO in CED), Chen 2021 Front Oncol (34249718, iRANO vs RANO), Cuccarini 2024 (38651109), Kertmen 2025 (39953938), Sahebjam 2017 (28441372): criteria comparisons or descriptions. iRANO requires confirmation at >=3 months. B low-moderate (rules define a confirmation scan but no CIF of contradiction), C-S low, Mech none.
- Chinot 2013 (23529375): response criteria in antiangiogenic trials; none.
- Not relevant: 42787627, 41308410, 39338377, 36657945, 27553467 and the basic-science IDs in R2a.

### R2-3. PsP incidence versus time since RT; Brandes 2008
- Brandes AA et al. J Clin Oncol 2008 (PMID 18445844), abstract read via efetch summary: n=103 GBM, first MRI 1 month after chemoradiation; enlargement in 50/103, classified PsP in 32 and early true progression in 18; MGMT methylated 36 (35%), unmethylated 67 (65%); PsP in 21/23 methylated (91%) vs 11/27 unmethylated (41%) among enlargers with MGMT assessed, P=.0002. Weakest point: PsP defined retrospectively, one scan time, denominators are the enlargers with MGMT (23+27=50), not all 103.
- Radbruch A et al. Neuro Oncol 2015;17:151 (PMID 25038253): 79 of 548 screened, PsP 9/79 (11.4%); by scan time after chemoradiation: 1 mo 6/45, 4 mo 2/17, 7 mo 1/9, 10 mo 0/8. Closest found to an incidence-by-interval table. Denominators are patients scanned at that time, not an at-risk/competing-risk CIF; selection for patients with enhancement increase.
- Blakstad 2024 Neurooncol Pract (PMID 38222046): per a web-search summary (abstract not read by me), PsP incidence 19.4% at 3 months and 7.0% at 6 months, overall 21.5%, by RANO. NOTE this conflicts with the Round 1 line 79 text (15/19/23% by three criteria); the 19.4/7.0 attribution is UNVERIFIED and not checked against the paper. A second 2023 cohort reported 20% and 8% (source unidentified).
- Werner 2021 CCR: lomustine-TMZ regimen, median PsP onset 9 weeks, range 5-25 weeks, so later than standard TMZ; regimen-specific.
- No study found giving a PsP cumulative-incidence curve with death/true progression as competing events.

### R2-4. Updated verdicts (from logged queries only; not exhaustive)
- (B) Fixed-window competing-risk CIF of contradiction of first progression calls by time since RT: not found in 13 logged PubMed/EPMC/web queries relevant to B (Round 1 Q1-Q3 plus R2a, R2e, R2f), and in 40+35 screened R2 titles. Closest: Hoosemans 2025 (3-month mixed label), Radbruch 2015 (interval counts), Blakstad 2024 (landmark incidence). Caveat: 293 R2a IDs and many Round 1 IDs unscreened.
- (C-S) PsP latent-state decision/VOI model comparing act-now vs rescan vs RANO 2.0 confirmation: not found in 8 logged queries (Round 1 Q1-PM, Q1-EPMC, Q1-extra, Q1-web A/B/C; R2b, R2c). Closest are FET PET cost-effectiveness trees (Baguet 2019, Rosen 2022, Heinzel 2012/13), which model imaging modality, not rescan timing.
- (Mech) P(TP | enhancement, t) from competing true-progression incidence versus PsP incidence: not found in 5 logged queries (Q3-PM, Q3-multistate, Q3-web, R2d, R2e). Radbruch 2015 and Blakstad 2024 give PsP incidence by interval but not P(TP|enhancement).
- (C-R / TCGA CDKN2A): Kim 2026 does not cover the planned TCGA design (R2-1); not found as a TCGA ASCAT3 zero-copy, strict RT+TMZ, landmark, PFI analysis in 4 logged CDKN2A queries (Q5-PM, Q5-PM-narrow, Q5-EPMC, Q5-web) plus the Kim full-text read. Kim figures/supplement unseen.
- Still not run: Embase, Scopus, WoS, ClinicalTrials.gov, medRxiv/arXiv native search.

## Round 3: biomarker-selected trial design (2026-12-13)

Scope: proposed integration goal = CDKN2A/B- or MTAP-deleted GBM biomarker-selected trial design: (A) RNA triage before DNA confirmation, (B) progression-call misclassification biasing PFS, (C) calibrated trial simulation over screening strategy x progression-confirmation rule.

Method and limits (read first): Tool for every query below = WebSearch (standard mode), run 2026-12-13. Each query returned 10 result blocks (titles/URLs plus a model-written summary); I read summaries, NOT full texts. A PubMed E-utilities script (counts and title screening, as in Rounds 1-2) was attempted and blocked by the permission classifier, so no PubMed counts exist for this round. Every number below is from a search summary and is UNVERIFIED against the primary paper unless marked "read". Not searched: Embase, Scopus, WoS, ClinicalTrials.gov native search, medRxiv/arXiv native search.

### R3 query log (tool, exact string, date, hits, relevant hits)
| ID | Tool | Exact query string | Date | Hits | Relevant |
|---|---|---|---|---|---|
| R3-1 | WebSearch | CDKN2A homozygous deletion prevalence IDH-wildtype glioblastoma percent | 2026-12-13 | 10 | 5 (PMC11505494, PMC8124111, PMC10479907, PMC7668466, Biomedicines 2024) |
| R3-2 | WebSearch | pseudoprogression misclassification bias progression-free survival hazard ratio glioblastoma trials simulation | 2026-12-13 | 10 | 3 (AVAglio PMC5035525, PMC3755387, PMC6655498); 0 simulation studies |
| R3-3 | WebSearch | Youssef 2023 JCO RANO mRANO iRANO PFS overall survival correlation glioblastoma trials surrogate | 2026-12-13 | 10 | 4 (PMID 37027809, PMC10860967, ESMO and ASCO Post summaries) |
| R3-4 | WebSearch | NCT05275478 TNG908 glioblastoma MTAP-deleted trial enrollment | 2026-12-13 | 10 | 4 (ClinicalTrials.gov, Mayo, MSK, braintumor.org) |
| R3-5 | WebSearch | INSIGhT trial abemaciclib glioblastoma PFS overall survival discussion Bayesian adaptive | 2026-12-13 | 10 | 5 (PMID 37722087, PMC7650442, Dana-Farber, ASCO abstracts) |
| R3-6 | WebSearch | NCT04074785 glioblastoma CDK4/6 OR CDKN2A phase 2 trial | 2026-12-13 | 10 | 4 (ClinicalTrials.gov, NCI-2020-01828, Veeva, CenterWatch) |
| R3-7 | WebSearch | NCT02981940 glioma CDKN2A palbociclib OR ribociclib OR abemaciclib | 2026-12-13 | 10 | 3 (protocol PDF, PMC11250907, mycancergenome) |
| R3-8 | WebSearch | AMG 193 OR TNG456 MTAP-deleted glioblastoma brain-penetrant PRMT5 trial | 2026-12-13 | 10 | 5 (NCI-2025-02619, NCT06810544 pages at Mayo/UCLA/UCSF/MSK) |
| R3-9 | WebSearch | GBM AGILE screening biomarker subtype adaptive platform trial design simulation sample size | 2026-12-13 | 10 | 4 (PMC9443333, PMC11485821, NCT03970447, NCI-2019-04788) |
| R3-10 | WebSearch | blinded independent central review local investigator discordance glioblastoma progression-free survival bevacizumab | 2026-12-13 | 10 | 5 (PMC5035525 AVAglio, PMC4201043, PMC3018914, PMC9909012, PMC3688018) |
| R3-11 | WebSearch | Dodd Korn Freidlin Meier progression-free survival assessment error interval censoring bias hazard ratio informative censoring | 2026-12-13 | 10 | 5 (PMC4744753, PMC3654394, qxmd 26011411, Dodd slides, 2024 simulation PMC10896158) |
| R3-12 | WebSearch | Zhang Chen 2013 Dodd 2008 blinded independent central review bias evaluation oncology trials PFS investigator discordance | 2026-12-13 | 10 | 4 (Zhang 2013 TIRS, Dodd 2008 JCO, PhRMA 23-trial summary, 27-trial meta-analysis) |
| R3-13 | WebSearch | p16 immunohistochemistry CDKN2A homozygous deletion glioma concordance sensitivity specificity MTAP immunohistochemistry glioblastoma | 2026-12-13 | 10 | 6 (s40478-023-01573-2, s41379-020-00701-w, PMID 37138345, PMC10799299, PMC10605896, Bern) |
| R3-14 | WebSearch | NCI-MATCH screening cost screen failure rate actionable alteration prevalence two-stage immunohistochemistry pre-screening before next-generation sequencing trial enrollment | 2026-12-13 | 10 | 4 (PMC7676882 Flaherty 2020, PMC7566320, PMC10612141, DCTD) |
| R3-15 | WebSearch | RNA expression predicts CDKN2A homozygous deletion glioblastoma classifier OR methylation OR transcriptomic | 2026-12-13 | 10 | 3 (PMC3460955 deleted genes vs expression, PMC10000516 p16 IHC, jcancer.org); 0 RNA classifiers |
| R3-16 | WebSearch | meta-analysis pseudoprogression incidence glioblastoma after chemoradiotherapy pooled rate Abbasi OR Brandes OR Zikou OR Fabi | 2026-12-13 | 10 | 4 (PMC6105173 meta-analysis, Springer s00062-017-0584-x, PMID 38222046, PMC3755387) |
| R3-17 | WebSearch | PFS6 surrogate overall survival glioblastoma trial-level meta-analysis correlation R2 hazard ratios Han 2014 Ballman Polley | 2026-12-13 | 10 | 3 (PMC3984546 Han 2014, PMC1828103 PFS6 vs OS12, PMC3984564) |
| R3-18 | WebSearch | simulation study biomarker-enriched OR biomarker-selected clinical trial design screening cost prevalence number screened enrichment design Freidlin Simon Mandrekar Sargent | 2026-12-13 | 10 | 5 (PMC5714681 BioPET, PMC7500596 BioPETsurv, PMC7446320 Polley/Korn/Freidlin, PMC5842146, arXiv 1606.03987) |
| R3-19 | WebSearch | Pediatric MATCH OR ComboMATCH glioma CDKN2A screening enrollment central testing turnaround time screen failure | 2026-12-13 | 10 | 4 (PMC9273376, PMC7643477, PMC9273373, targetedonc) |
| R3-20 | WebSearch | RNA-seq triage before DNA confirmation copy number deletion screening trial eligibility glioblastoma CDKN2A MTAP trial simulation screened patients cost | 2026-12-13 | 10 | 2 (PMC11798607-type cohort with 130/557 trial enrollment; s11060-024-04859-0); 0 triage/simulation studies |

Note: "relevant" = title/summary bears on the query topic, judged from the search summary only. Counts of relevant hits are my judgment, not verified by opening each page.

### R3-1. Numbers captured (search-summary level, unverified against primary papers)
- CDKN2A homozygous deletion/loss in IDH-wt GBM: ranges 40-56% across sources (FISH 44% of GBM; NGS cohort 61/107 = 56.0% "deletions of both types", may include hemizygous; Chinese glioma cohort n=2390: CDKN2A/B deletion 39% in IDH-wt vs 15% IDH-mut; jcancer 20/45 = 44%). No single clean population figure; definitions (zero-copy vs any loss, CDKN2A vs CDKN2A/B) differ. The project's own TCGA ASCAT3 zero-copy figure should be the primary calibration, with this range as a sensitivity bracket.
- MTAP IHC vs CDKN2A HD (178-case diffuse glioma study, s41379-020-00701-w, per summary): IDH-wt GBM sensitivity 89%, specificity 100%; IDH-mut astrocytoma 88%/98%; oligodendroglioma 67%/57%. IDH-mut reliability study (PMC10799299): sens 88%, spec ~95.5-96.3%, kappa 0.938.
- p16 IHC (Vij 2023, s40478-023-01573-2, n=100 gliomas): <=5% positive cells specificity 100% for HD; >20% excludes; 6-20% gray zone. A second report: sens 100%, spec 93% for homozygous plus heterozygous loss (PMC10605896; cohort unclear). No head-to-head p16 vs MTAP in GBM found.
- MTAP/CDKN2A co-deletion about 80-90% (case-report-level statement; weak).
- Expression vs deletion: PMC3460955 (2012): in homozygously deleted regions only MTAP expression correlated with copy number. This is the only RNA-vs-deletion evidence found; no RNA classifier for CDKN2A HD in GBM found (R3-15).

### R3-2. Progression misclassification and PFS
- AVAglio exploratory (PMC5035525, per summary): excluding confirmed PsP, bevacizumab PFS HR 0.65, close to ITT; PsP "negligible impact" on PFS. Post hoc. This is the only direct bias check found; it is a single trial and not a simulation.
- PsP incidence: RANO 15%, MacDonald 19%, RECIST 23% (n=130; PMC3755387 per summary; this repeats the Round 1 line). Meta-analysis (PMC6105173 / s00062-017-0584-x): pooled about 36% of enlargements classed PsP, 67 studies, range 3-50% (36% is my inference from "60% progression, 4% unknown" in one summary; also quoted as 36% elsewhere). Stringent vs liberal definitions: 12% vs 23%. Blakstad 2024 (PMID 38222046, summary): PsP 19.4% at 3 months, 7.0% at 6 months (still unverified, see R2-3 conflict).
- Youssef 2023 JCO (PMID 37027809; summary): ND GBM n=526, recurrent n=580; Spearman PFS-OS 0.69 (95% CI 0.62-0.75) RANO, 0.67 (0.60-0.73) mRANO in ND; recurrent 0.48 (0.40-0.55) and 0.50 (0.42-0.57); iRANO n=98: RANO 0.73, mRANO 0.65, iRANO-4 0.70. Confirmation scans helped only in ND disease within 12 weeks of RT completion. Patient-level correlation, not trial-level surrogacy.
- Han 2014 Neuro Oncol (PMC3984546; summary): 91 of 274 GBM trials; trial-level PFS-OS R2 = 0.92 (95% CI 0.71-0.99); ORR-OS R2 = 0.22. Whether PFS6 or median PFS was used not confirmed.
- Central vs local: cediranib ND GBM, 30/34 (88%) local progression calls confirmed centrally; only 49/83 (59%) local progression-free at 6 mo confirmed (PMC4201043 or similar; exact ID not verified). CABARET recurrent GBM: central review gave shorter PFS in 45% of 89 evaluable (40 pts); median PFS 3.6 central vs 3.9 months local; 33% fully concordant on progression date across three central reviewers. Those are the best GBM-specific BICR discordance numbers found; there is no GBM-wide pooled BICR discordance rate.
- Methods (not GBM): Dodd 2008 JCO and the 2011 meta-analysis of 27 phase III trials found no systematic bias between local and central PFS treatment effects; PhRMA summary of 23 trials; BICR trades subjective bias for informative censoring (Dodd slides); interval censoring/assessment-time bias (Korn/Crowley; Zeng, Cook et al. Stat Med 2015, qxmd 26011411); Lavery and Panageas commentary. I did not find a paper giving HR attenuation as a function of misclassification rate for time-to-progression endpoints.

### R3-3. Biomarker-selected trial designs and screening
- GBM AGILE (PMC9443333, PMC11485821, NCT03970447; summary): Stage 1 max 150 patients, Stage 2 50 experimental patients; endpoint OS; efficacy rule Bayesian P(HR<1) >= 98%; futility PP < 0.25; control randomization 20%. Signature-based (MGMT status, recurrence), not CDKN2A. Simulation operating characteristics were NOT in the search results.
- INSIGhT (PMID 37722087, NCT02977780): 71 control, 73 abemaciclib, 12 CC-115, 81 neratinib; abemaciclib PFS HR 0.72 (95% CI 0.49-1.06, one-sided P=.046) per summary; earlier abstract HR 0.67; OS no benefit (OS values conflict between summaries: "about 0.9" vs "0.69, p=0.053"; UNVERIFIED, must read paper). Primary endpoint OS; PFS gain without OS gain is the pattern the proposed design cares about. I did not read the authors' discussion of PFS as an endpoint.
- NCI-MATCH (Flaherty 2020 JCO, PMC7676882; summary): 5,540 profiled, 93.0% successful, actionable alteration 37.6%, match 26.4%, assignment 17.8% (985/5,540); CNS tumors matched >25%; initial design 3000 screened for 1-2% prevalence arms. Pediatric MATCH (PMC9273376, PMC7643477): 390 submitted, 357 tested (92%), median turnaround 15 days, projected assignment 10% vs actual 24%. No glioma-specific or CDKN2A-specific screen-failure rate; no ComboMATCH data.
- Academic IDH-wt GBM sequencing cohort: sequencing used for trial enrollment in 130/557 (23.3%) (PMC-ID from R3-20, not verified).
- Enrichment-design cost methods: BioPET (PMC5714681, PMC7500596; prognostic enrichment, example $1,000 per screened and $10,000 per enrolled; BioPETsurv for time-to-event), Polley/Korn/Freidlin 2019 (PMC7446320), Freidlin enrichment/stratified comparisons (arXiv 1606.03987), a Duke paper on an inexpensive auxiliary variable to avoid testing all screened patients (dukespace 25c4bd6a; closest conceptual match to cheap-test-first triage). None is glioma-specific and none models RNA-then-DNA triage or progression-call error.

### R3-4. Trials named in the brief
- NCT04074785 (UTSW, Pan): pilot abemaciclib + bevacizumab in recurrent GBM with CDKN2A/B loss (het or homozygous) or CDK4/6 gain; n=10 planned; early phase/"Phase 0"; primary = safety. Status conflicting (Terminated vs Active, not recruiting). Not PFS6 or efficacy-powered. Selection by tumor NGS (method not seen).
- NCT02981940: abemaciclib in recurrent GBM, Phase 0/2; CDKN2A not an enrollment criterion in the summary (protocol PDF exists; not opened). Brief assumed it was CDKN2A-selected; this is NOT confirmed.
- NCT05275478 (TNG908, Tango): Phase 1/2, MTAP-deleted solid tumors incl. GBM expansion; planned n=192; MTAP loss by NGS (bi-allelic deletion) or MTAP IHC absence; status Active, not recruiting. No GBM-specific screen-failure data.
- NCT06810544 (TNG456 +/- abemaciclib): Phase 1/2, up to 191; IDH-wt GBM progression defined by RANO 2.0; MTAP loss. This is a trial that already uses RANO 2.0 for the progression definition in an MTAP-selected GBM population (relevant to B).
- AMG 193 (MTAPESTRY 101, NCI-2025-02619): closed; GBM not in eligibility per summary; 47-patient phase 1 report.
- Not found in these results: a published screening-yield/screen-failure rate for any CDKN2A- or MTAP-selected GBM trial; any PFS6-primary design.

### R3-5. Novelty verdict (from logged queries only; not exhaustive)
Query-supported finding: across 20 logged queries I found no paper that (a) simulates an RNA-triage-then-DNA screening workflow for a deletion biomarker in GBM, (b) models progression-call misclassification (PsP, call contradiction, RANO 2.0 confirmation) as bias in a biomarker-selected GBM trial endpoint, or (c) combines (a) and (b) in one cost/events/bias simulation. Components exist separately: enrichment-design cost methods (BioPET, Freidlin, Polley), platform-trial simulation (GBM AGILE, INSIGhT), IHC surrogates for CDKN2A HD (p16, MTAP), PFS misclassification/interval censoring methods (non-glioma), AVAglio PsP sensitivity analysis, BICR discordance (cediranib, CABARET).
Verdict: PARTLY DONE for the components, OPEN for the integrated design. Strongest caveat: no PubMed counts this round, summaries only, 20 queries is thin for a novelty claim, and RNA-as-CDKN2A-deletion triage lacks any validated evidence (R3-15), so (A) may rest on an assumption the project must itself measure (e.g., TCGA RNA vs ASCAT3 zero-copy).

Closest 5 papers (by overlap with the integrated design):
1. Polley/Korn/Freidlin 2019 JCO Precis Oncol (PMC7446320): enrichment design efficiency with screening step.
2. BioPET/BioPETsurv (author names not checked) (PMC5714681, PMC7500596): screening cost vs enrollment cost simulation with time-to-event.
3. Wen et al. 2023 JCO INSIGhT (PMID 37722087): GBM biomarker platform, PFS gain without OS gain.
4. Youssef 2023 JCO (PMID 37027809) with Wen 2023 RANO 2.0 (PMID 37774317): confirmation-scan value and PFS-OS correlation.
5. AVAglio PsP exploratory (PMC5035525): PFS HR with and without PsP exclusion.
(Runners-up: GBM AGILE design papers; Vij 2023 p16 IHC; MTAP IHC study s41379-020-00701-w; Flaherty 2020 NCI-MATCH.)

### R3-6. Calibration numbers available (all unverified summary-level; verify before use)
| Parameter | Value | Source (per summary) | Weakness |
|---|---|---|---|
| CDKN2A HD, IDH-wt GBM | 40-56%; project TCGA zero-copy should replace | R3-1 sources | Definitions differ |
| MTAP IHC vs CDKN2A HD | sens 89%, spec 100% (GBM) | s41379-020-00701-w | n small, one site |
| p16 IHC (<=5%) | spec 100% for HD; sens not stated | Vij 2023 | gray zone 6-20% |
| Screen yield analog | 93% test success; 37.6% actionable; 26.4% matched | NCI-MATCH | Pan-cancer, not GBM |
| Turnaround analog | median 15 days | Pediatric MATCH | Pediatric, FFPE central |
| PsP rate | 15-23% by criteria; pooled about 36% of enlargements; 12% vs 23% stringent/liberal | R3-2 | Definitions, time since RT |
| PsP by time | 19.4% at 3 mo, 7.0% at 6 mo | Blakstad 2024 | UNVERIFIED |
| Local vs central progression | 88% of local PD confirmed; 59% of local PFS-free confirmed (cediranib); 45% shorter PFS centrally, medians 3.6 vs 3.9 mo (CABARET) | R3-10 | Anti-VEGF, small |
| PFS-OS | patient-level rho 0.69 ND, 0.48-0.50 recurrent; trial-level R2 0.92 | Youssef; Han | Different levels |
| Effect on HR | AVAglio HR 0.65 excl PsP vs ITT near same | AVAglio | Post hoc, one trial |
| RNA-to-DNA triage sens/spec | NONE FOUND | R3-15, R3-20 | Must be measured |
| Per-test costs, GBM screen-failure | NONE FOUND | R3-14 | Needs assumptions as scenarios |

### R3-7. Open follow-ups
- Read INSIGhT full text (OS HR conflict; PFS discussion), Flaherty 2020, CABARET and cediranib papers for exact numbers.
- Run PubMed counts (blocked this round) for: "biomarker-selected glioblastoma trial simulation", "pseudoprogression" AND "hazard ratio" AND misclassification, "central review" AND glioblastoma.
- ClinicalTrials.gov: confirm NCT02981940 eligibility and testing method for NCT04074785/NCT05275478/NCT06810544.
