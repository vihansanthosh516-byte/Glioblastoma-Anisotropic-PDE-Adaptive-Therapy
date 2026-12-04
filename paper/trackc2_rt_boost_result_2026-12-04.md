# Track C2: radiotherapy boost simulation — RESULT (2026-12-04)

One locked local run (plan `trackc2_rt_boost_prereg_LOCKED_2026-12-04.md`, commit 15a9b2f; code SHA-256 47593b17...a2ea). 200 worlds x 150 virtual patients, seeds 900000-900199. Output `output/trackc2_rt_boost/eval_result.json`. SIMULATION ONLY.

| Contrast (days to progression) | Mean | 95% CI |
|---|---:|---|
| **Primary: image-guided boost vs uniform escalation (equal integral dose)** | **+0.34** | [0.30, 0.38] |
| Integration: reliability-weighted vs image boost | -0.23 | [-0.27, -0.20] |
| Integration: reliability-weighted vs uniform | +0.11 | [0.09, 0.13] |
| Uniform escalation (about 61-64 Gy equivalent) vs standard 60 Gy | +15.09 | [14.93, 15.25] |
| Oracle boost vs uniform | -0.19 | [-0.28, -0.09] |

Verdicts: primary FAIL (needed mean >= 14 days); integration FAIL (reliability weighting lost to full image boosting). The result matches the development prediction stated before the run.

## What this means (in this model)

- Extra radiation dose helps (+15 days), but where it goes inside the tumor barely matters at equal total dose. Even a perfect hypoxia map (oracle) did not beat spreading the dose evenly.
- Reason in the model: hypoxic cells grow slowly and many reoxygenate during treatment, so moving dose from fast-growing normoxic cells to hypoxic cells gives no gain on average. In development, targeting helped only at an intermediate reoxygenation rate (kappa about 0.02/day).
- Integration: weighting the boost by imaging reliability cannot add value when targeting itself adds almost none.

## Weakest points

- Lumped model without space or normal-tissue toxicity; ranges assumed. The CIs are narrow because there are many simulated worlds, not because the model is right.
- The escalation benefit ignores toxicity, which is why trials such as NRG BN001 test it clinically.
- Prior art on dose painting under reoxygenation not exhaustively checked.
