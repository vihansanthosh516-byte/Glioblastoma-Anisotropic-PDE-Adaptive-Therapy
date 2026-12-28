#!/bin/bash
# Track B metastasis run, step 2: outline every scan. Resubmit freely; finished scans are skipped.
#SBATCH --job-name=mets
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=0-15
#SBATCH --output=logs/mets_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
venv-mets/bin/python -c "import torch; assert torch.cuda.is_available(), 'no GPU'; print(torch.cuda.get_device_name(0))"
venv-mets/bin/python src/track_b_mets_outline.py run --shard "$SLURM_ARRAY_TASK_ID" --shards 16 ${LIMIT:+--limit $LIMIT}
