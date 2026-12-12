# Track B QC dev status, 2026-12-11

- Score job `src/trackB_qc_scores.py` was stopped by Claude Code (system low on memory). It wrote no score files. Not restarted: needs the user's OK.
- Code ready, not yet run in full: `src/trackB_qc_lib.py`, `src/trackB_qc_scores.py` (7 worker processes; use fewer if memory is short), `src/trackB_qc_fm.py` (B3), `src/trackB_qc_second_model.py` (B6/B7, plain-PyTorch nnU-Net; weights load strictly), `src/trackB_qc_eval.py` (dev/test).
- Data: `data/external/upenn_hf` (147 auto masks + images; 75 dev corrected masks only). Test truth not downloaded.
- Next: rerun scores (maybe 3 workers), then B3, then B6/B7 (hours on CPU), then `trackB_qc_eval.py dev`.
