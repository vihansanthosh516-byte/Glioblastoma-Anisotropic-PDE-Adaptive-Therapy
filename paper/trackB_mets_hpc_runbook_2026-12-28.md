# Track B metastasis run on Tufts HPC: runbook (2026-12-28)

Rules: `paper/trackB_mets_hpc_protocol_2026-12-28.md`. Change no code after step 2 starts.

Before you start: check with Tufts Research Technology that your account may be used for this project.

## 1. Set up (login node, about 1 to 2 hours, mostly downloads)
Needs about 120 GB free (estimate). Home folders are often too small, so set `METS_DATA` to a project or scratch folder.
```bash
cd trackc            # or: GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy.git trackc && cd trackc
git fetch origin claude/project-thread-tz07sk && git checkout claude/project-thread-tz07sk && git pull
export METS_DATA=/path/with/space/mets
mkdir -p $METS_DATA/yale
```
If `uv` is missing: `curl -LsSf https://astral.sh/uv/install.sh | sh && source $HOME/.local/bin/env`.

**Yale images (43 GB).** Get "Radiology Images" from https://www.cancerimagingarchive.net/collection/yale-brain-mets-longitudinal/ and put the `.nii.gz` files under `$METS_DATA/yale` (subfolders are fine; unzip any archive first). Two ways:
- On your computer with the IBM Aspera Connect plugin, then upload with Globus or OnDemand.
- On the cluster with the `ascli` tool (needs Ruby): copy the Download link from that page, change `/aspera/faspex?context=` to `/aspera/faspex/public/package?context=`, then run `ascli faspex5 packages receive --url='<link>' --to-folder=$METS_DATA/yale`. Not tested by us.

Do not open the images or the clinical spreadsheet.

Then:
```bash
bash hpc/tufts_mets_setup.sh
```
It downloads the Spanish set (8.5 GB) and the tool, then prints how many scans it found and `SETUP DONE`. If it prints `STOP`, send that line to Claude.

## 2. Run
The partition names `gpu` and `batch` and the 24 h limit are guesses. Check with `sinfo` and edit the `#SBATCH` lines if needed.

Try 2 scans per job first:
```bash
sbatch --export=ALL,LIMIT=2 --array=0-0 hpc/tufts_mets_run.sh
```
The log `logs/mets_<job>_0.log` should end with `0 failed`. Then the full run:
```bash
sbatch hpc/tufts_mets_run.sh
squeue -u $USER
```
16 jobs, one graphics card each. Rough guess: 9 hours each (about 12,500 scans at 40 seconds; not measured on a graphics card). If a job stops early, submit the same command again; finished scans are skipped.

## 3. Finish
```bash
sbatch hpc/tufts_mets_finish.sh
```
Send `mets_results.tar.gz` to Claude. It prints the Spanish check and only counts for Yale. Do not open `yale_test_SEALED.csv` or the `scans` folder.
