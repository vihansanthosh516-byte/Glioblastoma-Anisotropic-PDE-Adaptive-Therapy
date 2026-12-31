# Brain metastasis run on Tufts HPC

For the person with the HPC account, or their AI agent. Everything needed is in this folder (`mets/`). No GitHub access is needed.

## What this is
A frozen program outlines brain tumors on about 12,500 public, de-identified MRI scans: a Spanish set (593 scans, CC0) and the Yale set (11,892 visits, CC BY 4.0). It checks itself against expert outlines on the Spanish set. The Yale results are split into a development part and a sealed test part. No forecast is scored. The full rules are in `paper/trackB_mets_hpc_protocol_2026-12-28.md`.

## If you are an AI agent: rules
1. **Ask the account owner before you submit the full run (step 4).** Tell them the size: up to 12 GPUs at once, roughly 140 GPU-hours (an estimate). They must confirm that whoever approves their HPC use has approved this project.
2. Change no file in `src/`, no limit, no threshold and no random seed. The rules were fixed before any scan was opened, and a change would make the run invalid.
3. You may change only these, if the cluster needs it: `METS_DATA`, and the `--partition`, `--constraint`, `--time`, `--mem`, `--cpus-per-task`, `--qos` lines and the `%12` limit in `hpc/*.sh`. Keep `--array=0-15` for the full run, because the code splits the scans into 16 parts. Write down what you changed.
4. Do not open, print, plot or summarize the scans, `output/.../scans/`, or any file with `SEALED` in its name. Do not download or open the Yale clinical spreadsheet. Looking would spoil the test.
5. A line that starts with `STOP` is a safety check, not a bug. Do not work around it. Send it to Vihan.
6. Run step 5 once only, after every scan has been tried. It cannot be repeated.
7. Run heavy work through Slurm, never on the login node. Downloads and setup on the login node are fine.
8. Work in a new folder. Leave `~/trackc` alone.

## 1. Check first
```bash
ssh YOUR_UTLN@login-prod.pax.tufts.edu        # off campus: Tufts VPN first
sinfo -p gpu                                  # must list machines
df -H /cluster/tufts/YOUR_LAB                  # lab space; or: module load hpctools && hpctools (menu, 5 and 7)
```
- Scans need about 100 GB, the program about 10 GB in the home folder (estimates).
- Best place for the scans: a lab folder, `/cluster/tufts/YOUR_LAB/YOUR_UTLN/`, with 120 GB free. Scratch, `/cluster/scratch/YOUR_UTLN/`, also works but holds only 100 GB and deletes files not used for 21 days.

## 2. Copy the folder to the cluster and set up (1 to 3 hours, mostly downloads)
On your own computer:
```bash
scp mets_hpc_package.zip YOUR_UTLN@login-prod.pax.tufts.edu:
```
On the cluster:
```bash
tmux new -s mets
cd ~ && unzip mets_hpc_package.zip && cd mets
export METS_DATA=/cluster/tufts/YOUR_LAB/YOUR_UTLN/mets
command -v uv || { curl -LsSf https://astral.sh/uv/install.sh | sh; source $HOME/.local/bin/env; }
bash hpc/tufts_mets_yale.sh      # Yale scans, 43 GB; must end with YALE DONE
bash hpc/tufts_mets_setup.sh     # program + Spanish scans, 8.5 GB; must end with SETUP DONE
```
Both scripts can be run again after a dropped connection. After a new login, repeat the `cd` and `export` lines.

If the Yale download fails: Vihan has started downloading the same files. Ask Vihan to send them with Globus into `$METS_DATA/yale`, then run the setup script.

## 3. Small test (a few minutes)
```bash
sbatch --export=ALL,LIMIT=2 --array=0 hpc/tufts_mets_run.sh
squeue -u $USER
tail -n 3 logs/mets_*_0.log
```
The last line must be `shard 0: finished, 0 failed`. If not, send Vihan the log and any `output/track_b_mets_20261228/scans/*.err` file, and stop.

## 4. Full run (about 18 hours plus waiting, a rough guess)
```bash
sbatch hpc/tufts_mets_run.sh
```
16 jobs, 12 at a time (the Tufts limit per user). Check progress with counts only:
```bash
squeue -u $USER
S=output/track_b_mets_20261228
echo "all: $(( $(wc -l < $S/index.csv) - 1 ))  done: $(find $S/scans -name '*.json' | wc -l)  failed: $(find $S/scans -name '*.err' | wc -l)"
```
When the queue is empty and `done` is below `all`, submit the same command again. It skips finished scans and retries failed ones. If the same scans fail twice, leave them; failures are counted in the result.

## 5. Finish (once)
Only when the queue is empty and `done` + `failed` equals `all`:
```bash
sbatch hpc/tufts_mets_finish.sh
cat logs/mets_finish_*.log
```
Send Vihan `mets_results.tar.gz`, and a note of anything you changed under rule 3.

## Common problems
| What you see | What to do |
|---|---|
| Job stays `PD` with `QOSMaxGRESPerUser` | Normal. It waits for one of your 12 GPUs. |
| Job stays `PD` with `Resources` or `Priority` | Normal. Wait. |
| `Requested node configuration is not available` | Compare the `--constraint` line with `sinfo -p gpu -o "%f %G"`. Do not use p100. |
| `no GPU` in the log | Check `--gres=gpu:1` and the partition, then resubmit. |
| `No space left` or quota error | Move `METS_DATA` to a bigger folder and run both step 2 scripts again. |
| Job hit the time limit | Submit step 4 again. |
| `out of memory` (system memory) | Raise `--mem` to 64G and submit again. |

## What was tested
The program ran start to finish on two made-up scans without a GPU. The small tests pass. Not tested: a GPU, Tufts itself, the real downloads, and the Yale transfer. That is why step 3 matters.
