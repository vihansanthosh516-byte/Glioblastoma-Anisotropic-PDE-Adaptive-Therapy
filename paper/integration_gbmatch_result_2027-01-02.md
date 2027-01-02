# Integration test on real patients (GBMatch): result

**FAIL. In 41 patients, we did not find that tumors with less CDKN2A DNA come back bigger on MRI.** Run once on 2027-01-02 under `integration_gbmatch_rules_2027-01-02.md`. Numbers: `output/integration_gbmatch/result.json`.

| | Needed | Found |
|---|---|---|
| Link between CDKN2A signal and tumor size at the second operation | negative, p below 0.05 | +0.18 (95% CI -0.16 to 0.48), p = 0.27 |
| Stronger than other places in the genome | at least 95% of them | 14.3% |

Adjusted for TMZ cycles, extent of first resection, time between operations and first tumor size.

![Result](../output/integration_gbmatch/integration_gbmatch.png)

## Described only, not part of the verdict
- Total tumor size: +0.36 (0.04 to 0.62), p = 0.02, the **opposite** direction from our idea. It was named in advance as description only, is one of three results with no correction for that, and was not compared with other places in the genome. It is not a finding.
- Without the time adjustment: +0.17 (-0.16 to 0.47), p = 0.29.

## What limits this
- The gene signal is noisy. Two samples from one operation agreed only partly (r = 0.37, 17 pairs), which pulls any true link toward zero.
- 41 patients can only reliably show a measured correlation of about 0.45 or more. So this means "not shown", not "no link".
- Only patients fit for a second operation are included, and the size left after the first operation is unknown.
- CDKN2A came from DNA, not from Track A's RNA rule, and Tracks B's and C's own tools were not used.
- This data is now spent for this question.

## Where Integration stands
Integration is finished with no demonstrated link. The joint simulation was inconclusive and had design flaws (`integration_december_simulation_2027-01-02.md`). None of the seven real-data checks of MRI against tumor biology or survival, this one included, gave a confirmed link. The search on 2027-01-02 found no open patient group with RNA, repeat MRI and treatment together.

**What can be said:** "We tested whether the tracks join, in simulation and in real patients, and did not show that they do. An open patient group with RNA, repeat MRI and treatment records is what is missing."
