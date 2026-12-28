# Brain metastasis run on Tufts HPC: instructions

Hi! This is a new job for Vihan's science project, separate from Track C. A program outlines brain tumors on about 12,500 public MRI scans. It needs graphics cards (GPUs), which the last job did not.

## Check these first
1. **Permission.** Make sure whoever approved the earlier runs also approves this one. Size: up to 12 GPUs at once, roughly 140 GPU-hours in total (an estimate, not measured).
2. **GPU access.** Run `sinfo -p gpu`. It should list machines. Tufts says the `gpu` partition is open to all users, up to 12 GPUs each.
3. **Space.** About 100 GB for the scans and 10 GB in your home folder (estimates). Tufts scratch allows 100 GB and deletes files unused for 21 days. A lab folder with 120 GB free is safer.

The scans are public and have no names in them. The Yale set is CC BY 4.0 and the Spanish set is CC0.

## 1. Set up (login node, about 1 to 3 hours, mostly downloads)
Use a new folder. Do not touch `~/trackc`.

```bash
ssh YOUR_UTLN@login-prod.pax.tufts.edu
tmux
cd ~
GIT_LFS_SKIP_SMUDGE=1 git clone --depth 1 -b claude/project-thread-tz07sk https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy.git mets
cd mets
export METS_DATA=/cluster/tufts/YOUR_LAB/YOUR_UTLN/mets     # or /cluster/scratch/YOUR_UTLN/mets
command -v uv || { curl -LsSf https://astral.sh/uv/install.sh | sh; source $HOME/.local/bin/env; }
bash hpc/tufts_mets_yale.sh      # Yale scans, 43 GB, straight to the cluster
bash hpc/tufts_mets_setup.sh     # the program and the Spanish scans, 8.5 GB
```

The first script should end with `YALE DONE` and the second with `SETUP DONE`. Both can be run again if the connection drops. If you log in again, repeat the `cd` and `export` lines first.

If the Yale download fails, tell Vihan. Vihan is also downloading it and can send it to your `$METS_DATA/yale` folder.

## 2. Small test (a few minutes)
```bash
sbatch --export=ALL,LIMIT=2 --array=0 hpc/tufts_mets_run.sh
squeue -u $USER
tail -n 2 logs/mets_*_0.log
```
The last line should say `0 failed`. If not, stop and send Vihan the log.

## 3. Full run
```bash
sbatch hpc/tufts_mets_run.sh
```
This is 16 jobs, 12 at a time. Rough guess: 9 hours per job, so about 18 hours plus waiting. If a job stops early, run the same command again; it skips finished scans.

## 4. Finish (when `squeue -u $USER` is empty)
```bash
sbatch hpc/tufts_mets_finish.sh
```
Send Vihan `mets_results.tar.gz`. If the log in `logs/mets_finish_*.log` says `STOP`, send that line instead.

## Rules
- Change no code or settings.
- Do not open the scans, the `output` folder or the results. Part of the Yale data is a sealed test, and looking would spoil it.
- Any line that starts with `STOP` is a safety check. Send it to Vihan and do not work around it.
