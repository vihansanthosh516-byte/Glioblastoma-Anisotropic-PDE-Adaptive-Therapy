# Track A: where do simple RNA methods leave room in GBM? (2027-01-01)

**Data.** TCGA-GBM, the 172 IDH-wildtype primary tumours from the A23-T manifest. TCGA is already spent for CDKN2A and MGMT, and it is now also used for this map. No untouched data was opened.

**Labels.**
- Gene-level ASCAT3 copy number. Amplification means at least 5 copies and at least twice the ploidy. Homozygous deletion means a maximum copy number of 0.
- GDC open mutation calls: canonical transcript, non-silent.

**Scores.**
- The cognate gene's own log TPM.
- A ridge logistic model on the 2,000 most variable genes, with 5x3 repeated cross-validation.

Code and table: [output/trackA_room_map_2027-01-01/](../output/trackA_room_map_2027-01-01/).

## Cognate-gene AUC
Read AUC = 0.5 as chance. A value below 0.5 means the RNA moves the other way. Here that is higher RNA when the gene is mutated.

| Change | Pos / neg | Cognate RNA AUC | Ridge AUC |
|---|---|---:|---:|
| CDK4, MDM2 amplification | 25/147, 16/156 | 0.987 | - |
| MDM4, PDGFRA, EGFR amplification | 16, 24, 87 | 0.93-0.97 | - |
| CDKN2A homozygous deletion | 91/81 | 0.908 | - |
| PTEN homozygous deletion | 12/160 | 0.819 (0.921 against the chr10 mean) | - |
| TP53 mutation | 38/134 | 0.416 (0.58 reversed) | 0.806 |
| RB1 mutation or deletion | 20/152 | 0.715 | 0.759 |
| NF1 mutation or deletion | 12/160 | 0.701 | 0.634 |
| PIK3CA or PIK3R1 mutation | 27/145 | 0.60-0.40 | 0.659 |
| PTEN mutation or deletion | 54/118 | 0.621 (0.686 against chr10) | 0.595 |
| PTEN truncating mutation | 23 | 0.622 (0.661 against neighbours) | - |

## Reading
1. **Copy-number changes are at the ceiling.** Amplifications and deletions are called from the gene's own RNA with AUC 0.82-0.99. This matches the CDKN2A story, so there is no room for a new method.
2. **Point mutations leave little footprint in processed RNA.** Where the cognate gene is weak (PTEN, NF1, PIK3CA/PIK3R1), the 2,000-gene model is weak too (0.60-0.66). That is lack of signal, not room. A new method would need read-level evidence: the mutant allele in RNA reads, allele imbalance, or nonsense-mediated decay at the allele. GDC keeps those files under controlled access.
3. **TP53 is learnable (0.81), but it is taken.** Pan-cancer TP53-inactivation classifiers from expression are published (Way, Greene and others in TCGA pan-cancer work). NF1 in GBM is published too (Way et al. 2017, BMC Genomics). Both need a full-text check before they are used as rivals.

**Weak points:**
- There was one cohort of 172 patients.
- Positive counts are small for NF1 (12), PTEN deletion (12) and RB1 (20).
- Only ridge and single-gene scores were tried.
- The amplification cutoff was chosen by me.
- Prior-art notes in point 3 are from memory and were not re-read this session.

## Consequence for Track A
Among RNA-to-DNA questions in GBM, open processed data gives two kinds of answer: already solved by one gene (copy number) or no signal (point mutations). The route that still has room is read-level RNA evidence, and it needs controlled access (dbGaP for TCGA, or CPTAC controlled BAMs). Otherwise Track A has to change the kind of question, not just the gene.
