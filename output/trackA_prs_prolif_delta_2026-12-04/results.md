# Recurrence proliferation + delta, post-recurrence survival (development, exploratory)

GLASS is a spent development cohort. Plan fixed before outcomes; nothing here is confirmatory.

Cohort: n=59, deaths=56 (IDH-wildtype, primary + first recurrence RNA, 2019-study survival). Funnel: {'idhwt_prim_rec': 200, 'rna_both': 109, 'survival_present': 59, 'age_present': 59}. Median post-recurrence survival 8.0 mo.
G2M genes in profile: 198/200. Cox L2=0.1, 3-fold x 100 repeats, seed 20261204.

| Model | CV C (mean over repeats) | C of repeat-averaged OOF risk [boot 95% CI] |
|---|---|---|
| C0 | 0.549 | 0.564 [0.461, 0.661] |
| C1 | 0.536 | 0.553 [0.460, 0.646] |
| NEW | 0.547 | 0.568 [0.466, 0.669] |

| Difference | CV mean | bootstrap point (avg OOF) | boot 95% CI |
|---|---|---|---|
| C1-C0 | -0.014 | -0.011 | [-0.048, +0.021] |
| NEW-C0 | -0.002 | +0.003 | [-0.041, +0.052] |
| NEW-C1 | +0.012 | +0.014 | [-0.028, +0.065] |

Fraction of repeats with NEW > C1: 0.83.

Verdict: NEW does not beat C1 (CI includes 0 or point diff <= 0).

Weakest points: small cohort; hypermutation label partly from a mutation-count gap rule; MGMT missing set to 0 + flag; bootstrap CI is on repeat-averaged OOF risk (resamples patients, not refits); score z-genes from training folds only; fit failures: 0. Not independent validation.
