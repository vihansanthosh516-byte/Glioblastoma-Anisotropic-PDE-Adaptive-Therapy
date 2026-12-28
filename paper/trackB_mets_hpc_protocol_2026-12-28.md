# Track B: one HPC run on metastases (Spanish set + Yale) — locked before any scan is opened (2026-12-28)

Vihan approved the Spanish download and asked for one HPC run that includes Yale (2026-12-28).
Code: `src/track_b_mets_outline.py`, `hpc/tufts_mets_setup.sh`, `hpc/tufts_mets_run.sh`, `hpc/tufts_mets_finish.sh`.

## What the run does, and does not do
- It outlines tumors on every usable scan with one frozen tool, checks the tool on the Spanish set, and splits Yale into a development part and a sealed test part.
- It does NOT score any forecast. No forecast method has passed its gate (`paper/trackB_range_methods_result_2026-12-28.md`), so scoring one on Yale now would waste Yale.
- After the run, a new method is developed on the development part only. The sealed part is scored once, under a second locked protocol.

## Data seen before this lock
Spanish set: the paper, file sizes, and whole-group counts on a public index page. Yale: the public TCIA page. No scan, mask, table row or volume from either.

## Tool, frozen
1. T1 with contrast only. If one visit has several files, the first by name is used. Yale files count as contrast scans if the sequence name is T1CE, T1C, T1GD, T1POST, POST or similar.
2. Skull stripping with HD-BET 2.0.1 for the Spanish set. Yale is already stripped with HD-BET by its authors.
3. Rigid registration (ANTs, seed 1) to the BraTS SRI24 skull-stripped atlas at 1 mm. Rigid keeps volume.
4. AURORA 0.2.7, model `t1c-o_best`, package defaults (threshold 0.5, test-time augmentation on), torch seed 1.
   The package's weight lookup fails with the current Zenodo reply, so the weights are placed by hand and checked by MD5 `5cbb214b74196c985bde38401e0474df`.
5. Tool volume = voxels of label 2 (metastasis: enhancing part plus necrosis, as defined in medRxiv 10.1101/2023.05.02.23289342) x 1 mm3. No size filter.

## Gate on the Spanish set
- Human volume = all mask voxels x native voxel volume (enhancing + necrotic).
- d = |log(tool + 1) - log(human + 1)| per scan, volumes in mm3.
- **PASS: median d <= 0.20 AND mean d <= 0.50, with at least 95% of the outlined scans processed.** Same limits as the glioma gate G1 (`paper/trackB_vig_cfb_waw_protocol_2026-11-15.md`).
- Reported, no pass or fail: Dice; patient-averaged d; d for human volume under 500 mm3 and at least 500 mm3; first scan of a patient against later scans; error in log change between consecutive scans; matched volume (tool components that touch a human mask).
- Reason for the matched volume: the masks cover 154 of 260 metastases, so correct tool finds can look like errors. **If the main rule fails but matched volume meets both limits, the result is INCONCLUSIVE, not a pass.** It then needs a human check of the extra finds.
- One scoring run. The script refuses to overwrite the result. No retuning after it.

## Yale
- Runs whatever the gate says, because we get one run. If the gate does not pass, every Yale volume stays sealed.
- Split by patient, from the ID alone: SHA-256 of `yale-split-v1|<patient id>`, first 8 hex digits / 2^32 < 0.40 is development, the rest is test.
- `yale_dev.csv` is written only if the gate passes. `yale_test_SEALED.csv` is always written with its SHA-256. Nobody opens it, or the test masks, before the second protocol is pushed. The seal is a rule, not encryption.
- The finish step prints counts of patients and scans only. It prints no Yale volume.

## Stop rules
- Spanish index must give exactly 75 patients and 593 image/mask pairs. Yale index must give 1,000 to 1,430 patients. Otherwise the job stops before any scan is processed.
- Failed scans are listed with the error, never silently dropped, and rerun only by resubmitting the same job.

## Weakest points
1. AURORA learned from scans before surgery. Yale and the Spanish set are mostly follow-up.
2. A pass on the Spanish set does not prove accuracy on Yale: scanners differ, and Yale has older, thicker slices.
3. Yale lists no treatment records, so a drop after radiosurgery cannot be told from natural change.
4. Every Spanish patient had died, so the group leans toward advanced disease.
5. Metastases are not glioblastoma. A later pass would not be a glioblastoma result.

## Checked before the lock (made-up scans only)
The full job ran end to end on two made-up scans without a graphics card and with test-time augmentation off. This checks the plumbing, not accuracy. The made-up round lesions do not look like real tumors, and the tool missed one of three.
