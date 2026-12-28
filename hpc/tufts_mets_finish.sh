#!/bin/bash
# Track B metastasis run, step 3: score the Spanish gate once and pack the results.
#SBATCH --job-name=mets_finish
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/mets_finish_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
venv-mets/bin/python src/track_b_mets_outline.py finish
tar czf mets_results.tar.gz logs/mets_* output/track_b_mets_20261228
