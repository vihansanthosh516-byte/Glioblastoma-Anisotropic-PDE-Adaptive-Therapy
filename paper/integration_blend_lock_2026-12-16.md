# Lock: stabilised correction, synthetic confirmation test (2026-12-16)

**Code:** src/integration_qba_blend.py, LF-normalised sha256 dc7bd6364837486a1bbee3b356ec1c06791548cc79a6d0d2f2bdca8b81970512

**Design round (exploratory):** 54 settings, 200 runs each, output/integration_qba_blend_dev_2026-12-16.json.
Both planned blends (eb_diff, blend_att) lost: higher mean RMSE than the uncorrected Cox model. They are dropped.

**Locked method:** map_0.5 = latent-label likelihood with false-event process and a N(0, 0.5^2) prior on the log HR.
Chosen after seeing the design round. It is ordinary Bayesian shrinkage; no novelty is claimed.

**Confirmation:** `confirm` grid, 72 settings (HR 1, 1.25, 1.75, 2.5; new events, p_FP and partly new accuracy), 500 runs each, seeds from 92,000,000. Run once.

**Pass needs all three:**
1. Mean RMSE at least 3% below each of naive, logF22 and rc.
2. Mean coverage in 0.93-0.97 and lowest single-setting coverage >= 0.90.
3. No estimate with |log HR| > 3.

**Report whatever happens:** number of settings below both naive and logF22; RMSE by true HR.
**Expected weakness, stated now:** at true HR 1.0 the uncorrected model should win, and at HR 2.5 the prior should pull the estimate toward 1.
**Limits:** synthetic data from the same model that the correction assumes; error rates treated as known; rc is an adaptation, not Oh 2021; MC-SIMEX and Boe 2021 are not compared.
