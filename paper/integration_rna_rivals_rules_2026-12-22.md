# Integration: our correction against the real VIBP and CNVassoc software (rules locked before the run, 2026-12-22)

**SURVIVAL IS SIMULATED.** A pass is not evidence in real patients.

**Software.** VIBP: authors' code, github luyiyun/VIBPs, commit fcf69e3, default version (`wb_gamma_n`), authors' priors, up to 1000 steps. CNVassoc 2.2: authors' R code
from the CRAN archive, Weibull family, two groups. Neither code is changed or copied into this repo (VIBP has no license file).
Checks before the lock: VIBP recovers 0.688 for a true 0.70 on data of its own kind. Its three versions agree when they finish (two test data sets).

**Data.** Same 504 TCGA patients, 42 cells and lab scenarios as `paper/integration_rna_hard_sim_rules_2026-12-22.md`. New here: the source half (DNA truth known) also has
survival, with its own baseline, and EVERY method may use it. The true log HR is the same in both cohorts (assumed).
**Error.** |method log HR - log HR when the labels of all patients are known|.

**Ours.** The simpler version from the novelty check: lab shift and scale, label model with age, grade and IDH, RNA model with the same covariates (one bell curve
per group) and survival, fitted together. The two-part RNA shape is dropped, because it added nothing.
**Other rivals (our own code).** Source patients only; standardized RNA cutoff; regression calibration; latent-label EM on raw and on standardized RNA.

**Run.** Seeds 8_860_000_000 on. 80 worlds per cell; the two slow programs get the first 20 of them and are compared with ours on the same 20. One run.
A failed fit gets the worst error of that world and is counted.

**PASS needs all three:**
1. mean error at least 10% below VIBP AND at least 10% below CNVassoc, with each 95% interval above 0;
2. mean error below every other rival, with each 95% interval above 0;
3. with true log HR 0, mean bias at most 0.10 in every cell.

**Seen before the lock.** One tiny trial (3 worlds per cell, 1 for the slow programs): ours 0.066, best other rival 0.071, CNVassoc 0.094, VIBP 0.111. Rule 2 did not hold there
(interval included 0). Nothing was tuned after it.

**Fairness limits.** VIBP was made for a continuous marker; here the marker is yes/no, so it is used outside its design. CNVassoc was made for DNA signals, not RNA.
Both get age, grade and IDH in the survival part only, because they have no place for them in the RNA part. Their failure here does not mean they are bad in general.
