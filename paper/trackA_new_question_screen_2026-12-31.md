# Track A: screen for a new question after CDKN2A (2026-12-31)

Screening only. No test data was opened. Counts are GDC metadata (2026-12-31). Every candidate below is outside the closed list (A01-A18 in [restart candidates](trackA_restart_candidates_2026-12-11.md), plus CDKN2A A23, A23-T and A23-P).

**The three checks:**
1. Is it already published?
2. Do simple methods already solve it?
3. Is there fresh test data that needs no replies?

| # | Question (RNA to ...) | Published? | Simple methods enough? | Fresh test data | Verdict |
|---|---|---|---|---|---|
| 1 | **MGMT promoter methylation, with normal-cell MGMT modelled** | Partly. MGMT mRNA alone (Everhard 2009, about 85% agreement), a ten-gene classifier (Zhang & Zhu 2019, 77 TCGA samples, internal CV only, no purity term), scRNA showing that normal cells express MGMT (Alnahhas 2025). No RNA caller that models normal-cell MGMT and is externally validated was found ([Track C search](trackC_question_search_2026-12-11.md); abstract search here repeated it, adding only MRI and H&E predictors) | **No, room is likely.** MGMT RNA alone gave AUC 0.741 in 54 TCGA patients ([integration note](integration_protocol_methoddev_2026-11-12.md)). A23-style ceilings near 0.97 are not seen | **Yes, three cohorts, two assay types.** CGGA 325 batch (pyrosequencing label, on Vihan's PC). TCGA-GBM: 230 patients with STAR RNA and a methylation array from the same sample (157 on 27k, 80 on 450k). CPTAC GBM: 177 patients with RNA and EPIC arrays. Array labels come from the published MGMT-STP27 model, a different assay from the RNA | **Pick** |
| 2 | TERT promoter mutation | Partly (TERT expression is a known proxy) | Unknown | Weak: about 80% of IDH-wildtype GBM is mutated, so too few negatives. TERTp calls exist only for a subset | Drop |
| 3 | EGFR amplification, or +7/-10 | Yes (CNAPE, CaSpER and others) | Probably yes, like CDKN2A | Yes | Drop, likely at the ceiling |
| 4 | Methylation class (RTK I/II/MES) | - | Lost to a gene-level baseline (A14) | - | Closed before |
| 5 | Stop Track A with A23-P as the result | - | - | - | Fallback |

## Pick: MGMT caller that subtracts normal-cell MGMT
**Why:**
- It is the same mechanism we tested on CDKN2A: normal cells add RNA at the locus. Here it should matter more. Methylated tumours still carry MGMT RNA from microglia, macrophages, oligodendrocytes and vessels, all of which keep an unmethylated promoter.
- Simple methods leave room.
- The answer is clinically meaningful, since MGMT guides temozolomide.

**Already in the repo:** Track C gated this as candidate C2 on 2026-12-11 ([solve gate](trackC_solve_gates_2026-12-11.md), [code](../src/trackC_mgmt_rna.py)):
- Baselines B1-B5: MGMT alone, the ten-gene classifier, elastic net, MGMT plus purity, and MGMT plus cell markers.
- A two-part model.
- A dev go/no-go rule of at least +0.05 AUC.
- Power: n 130 detects +0.07 AUC with 65-87% power.

Its dev run stopped on low PC memory and was never restarted, so no MGMT-versus-RNA result exists.

**What would be new compared with that gate:**
- Two extra external tests on GDC methylation arrays (TCGA and CPTAC), so the caller is checked across assays and sites, not just CGGA batches.
- Track A ownership, with Track C keeping only its observational MGMT association.

**Weak points:**
- The labels are noisy. Pyrosequencing and array cutoffs disagree for borderline tumours.
- 54 TCGA patients were used once for a single-gene MGMT check (Integration), so TCGA is not perfectly untouched. It should serve as development or as a secondary test.
- CPTAC GBM is spent for CDKN2A only. It was never used for MGMT.
- Clinical use is limited. Labs can run a cheap methylation test, so the main users are RNA-only research cohorts.
- If plain "MGMT plus cell markers" (B5) is as good, the new model adds nothing. The dev go/no-go is there to stop early in that case.
- Novelty was checked at abstract level and in the earlier Track C search, not in full text or patents.

**Next step if Vihan agrees:**
1. Run the CGGA 693 dev on the PC, with a lighter elastic net.
2. Build the TCGA and CPTAC array labels with MGMT-STP27, opening labels only.
3. Write the lock.
4. Ask before any test.
