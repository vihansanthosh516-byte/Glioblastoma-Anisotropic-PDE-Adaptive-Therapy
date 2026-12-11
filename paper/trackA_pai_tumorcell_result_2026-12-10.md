# Track A result: tumor-cell-only test, Pai GSE286419 snRNA (2026-12-10)

Protocol: `paper/trackA_pai_tumorcell_prereg_LOCKED_2026-12-10.md`; prereg and code pushed before run. One run, no deviations.
Output: `output/trackA_pai_tumorcell/result.json`. Same samples as the spent pseudobulk test, new question (second-tier evidence).

| Metric | Value |
|---|---|
| Malignant call sanity check (7+/10- CNV) | malignant fraction core vs margin: P1 0.75/0.22, P4 0.77/0.14, P6 0.65/0.13 |
| Malignant nuclei core / margin | P1 3857/1580, P4 741/538, P6 2399/700 |
| Per patient hypoxia AUROC (malignant only) | P1 0.54, P4 0.53, P6 0.75 |
| **Primary stratified AUROC** | **0.582, cell-level perm p 0.0001 -> FAIL (bar 0.60)** |
| Core > margin | 3/3 patients |
| Bastola stratified | 0.56 |
| Cell-cycle control | 0.50 (MKI67/TOP2A likely below the 10% detection filter in nuclei: not informative) |

## Read
Direction holds in all 3 patients inside malignant nuclei, so composition does not explain it. Effect size is small
(two patients 0.53-0.54), below the pre-set 0.60 bar. Verdict FAIL stands.

## Weakest points
1. Effective n = 3 patients. Cell-level p overstates certainty.
2. Simple CNV call with no normal reference; a few normal nuclei in the margin malignant set could still bias.
3. Nuclear RNA may dilute hypoxia-response transcripts.

## Post hoc pooled view of both tumor-cell tests (not pre-registered)
Patients with core > periphery inside tumor cells: Darmanis 4/4 (2 eligible + 2 descriptive), Pai 3/3 -> 7/7.
Sign test one-sided p = 1/128 = 0.008. Per-patient AUROCs 0.53-0.82, median 0.57. Real direction, modest size.
