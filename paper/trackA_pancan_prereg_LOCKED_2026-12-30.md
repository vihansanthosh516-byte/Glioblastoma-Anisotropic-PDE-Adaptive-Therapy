# A23-P · One-time CPTAC pan-cancer test of a simple three-gene CDKN2A-loss rule (LOCKED)

Written before any CPTAC non-brain RNA or copy-number file was downloaded or opened. Vihan chose this test by typing "2" in the PC session on 2026-12-30, in direct reply to a question that offered it and stated that it is not a new method and uses up the data.

## Question
Does a three-gene RNA rule, trained and given its cutoff on nine TCGA cancers, find most whole-gene CDKN2A losses in CPTAC cancers it has never seen, while sending at most half of the patients to DNA testing first?

## Frozen rule
Score = 4.742 - 1.559 x CDKN2A - 0.447 x CDKN2B - 0.898 x MTAP, each as log2(1+TPM). Send to DNA testing when the score is at or above -1.257. Exact values are in [model.json](../output/trackA_pancan_release/model.json), written by `src/trackA_pancan_freeze.py`. The cutoff is the mean over the nine cancers of the score that finds 90% of that cancer's losses. Development record: [gap check](trackA_pancan_gap_2026-12-31.md).

## Patients
The cloud-built, metadata-only list [`trackA_pancan_manifest.json`](../output/trackA_pancan_manifest.json), commit `6dbe0f4`, pairs SHA-256 `995d13f588c2a6cf45c2ddb260751c21321671208b1294142bae19a562194123`: 1,318 CPTAC patients, brain tumours excluded, one same-sample RNA and DNA file each. Its exclusions are in the [prior-art note](trackA_pancan_prior_art_2026-12-31.md).

Sites are set from GDC primary site and disease type: lung adeno 227, lung squamous 108, uterus 229, kidney 220, skin melanoma 151, stomach 143, pancreas 130, head and neck 110.

## DNA answer
AscatNGS gene-level CDKN2A row, as in A23. Loss means minimum = copy number = maximum = 0. Kept means minimum of at least 1. Mixed, missing, duplicate or invalid rows are excluded and counted.

RNA files that fail the GENCODE v36, TPM or format checks are excluded and counted. The RNA scores are saved and hashed before any DNA file is decoded.

## Pass rule (pooled over all sites; all five must hold)
1. Recall of at least 0.85.
2. One-sided 95% exact lower bound on recall of at least 0.80.
3. At most 0.50 of evaluable patients sent.
4. Recall minus the recall expected from sending the same number at random **within each site** of at least 0.15.
5. Site-stratified exact enrichment p of at most 0.05.

Marks 2 and 3 are stricter than the A23 rule (0.70 and 0.80). Marks 4 and 5 are within site, so the rule gets no credit for guessing the cancer type.

**Not evaluable** if there are fewer than 50 evaluable patients, fewer than 15 in either class, or more than 5% of RNA files rejected.

## Per-cancer floor
The pass or fail decision is pooled only. A site gets its own recall reading only with at least 15 losses and at least 15 kept. Sites below the floor stay in the pooled test and are reported as counts, with no claim. The number of evaluable sites with recall of at least 0.85 is reported. **If any evaluable site is below 0.85, a pass must be described as "pooled, uneven across cancers".**

## Rivals (descriptive, no superiority claim)
- CDKN2A alone, trained and cut the same way on TCGA.
- Frozen on CPTAC GBM: trio, the A23 constrained rule, the CNAPE refit and the genome-wide elastic net, at their frozen cutoffs.
- RCANE with its matching cancer-type input. It has no fixed cutoff here.
- For every score, MIX-style and BG14-style cutoffs from unlabelled scores within each site.
- Same-site AUC with 1,000 stratified bootstrap draws (seed 20261230).
- CNVkit and CopyKAT are not run. Both ranked at or below the trio on TCGA-GBM, and they are slow at this size.

## Planning
With five evaluable sites, 40 losses each, and true recall drawn from the nine leave-one-cancer-out values, the chance of recall of at least 0.85 is 0.79. The site mix and class counts are unknown, so this is a rough guide.

## Weak points (print beside the result)
1. **Not a new method.** RNA prediction of CDKN2A loss is published (CNAPE, RCANE). The uniqueness rule is not met, whatever the result.
2. In development, recall was uneven: pancreas 0.77, melanoma 0.77, stomach 0.82, mesothelioma 0.82.
3. Most test cancer types were also in the training set, from other patients. Kidney and uterus were not.
4. The training answers came from ASCAT3 on arrays, the test answers from AscatNGS on sequencing.
5. Patient overlap between CPTAC and TCGA was not checked per patient.
6. The DNA call can be wrong in samples with few tumour cells.
7. This says nothing about clinical use.

## Single use
One run. No rerun, refit or new cutoff afterwards. A fail is reported as a fail. After the start marker, CPTAC non-brain tumours are spent for CDKN2A RNA rules.
