# Track A: screen of question types beyond RNA-to-DNA calls (2027-01-01)

**Bottom line: no open-data route with room for a new method was found in GBM.** The two routes that may have room need something only Vihan can supply: controlled read-level access through an institutional sponsor, or GPU compute for histology, where there is also heavy prior art. No sealed set was opened (CPTAC GBM for MGMT, CGGA 325, CPTAC non-brain). The only data used were spent TCGA-GBM files.

| Type | Evidence | Verdict |
|---|---|---|
| RNA to copy number | Cognate RNA AUC 0.82-0.99 ([room map](trackA_room_map_2027-01-01.md)). CDKN2A passed on CPTAC with three genes | At the ceiling |
| RNA to point mutation | PTEN, NF1, PIK3CA/R1 0.60-0.66 even with 2,000 genes. TP53 0.81 but published | No signal, or taken |
| RNA to MGMT methylation | TCGA: simple marker model 0.94, new model 0.92. CGGA labels near chance ([result](trackA_mgmt_dev_result_2026-12-31.md)) | No-go |
| RNA to methylation class | A14 lost to a gene-level baseline | Closed |
| Protein to DNA (PTEN) | TCGA RPPA, 72 patients, 22 PTEN-altered: PTEN protein 0.55, RNA 0.59, pAKT S473 0.76 and T308 0.74 (higher when altered). [rppa.py](../output/trackA_room_map_2027-01-01/rppa.py) | Downstream pAKT beats PTEN itself. This is known biology (PTEN loss activates AKT), not a new method. n is small |
| RNA to protein or phosphosite | A09 closed on prior art (DeepGxP) | Closed |
| Single-cell and spatial truth | A01-A08, A12-A18 closed on missing truth or too few patients | Closed |
| Survival or outcome models | Track C C3: baselines near ceiling, crowded field | Closed |
| H&E to molecular status | Not run. TCGA slides are open, but CPTAC slides sit on TCIA, which is blocked here. Many published deep-learning models exist (IDH, EGFR, CDKN2A, MGMT) | Possible, but needs GPU, a new host and a full prior-art survey. Weak prospects |
| Read-level RNA (mutant allele, allele imbalance, NMD) | Point mutations leave almost no trace in processed counts, so reads are where signal could be | Plausible room. Needs dbGaP controlled access with an institutional sponsor |

**Weak points:**
- The room checks are on one spent cohort: TCGA, with 172 patients, or 72 for protein.
- Only simple and ridge models were tried.
- Prior-art notes for TP53, NF1 and H&E are from memory or abstracts.
- "No route found" is a finding of this screen, not proof that none exists.

**Options:**
1. Write up A23-P, the passed CPTAC three-gene result, as Track A's main result. It is honest and solid, but not a new method.
2. Pursue controlled access for read-level work. This needs a sponsor and takes weeks.
3. Try H&E. This needs GPU and the TCIA host, and faces heavy prior art.
