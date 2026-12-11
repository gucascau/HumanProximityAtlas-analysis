#!/bin/bash
#SBATCH --job-name=rerun_robust
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --output=Results/Benchmark/logs/rerun_robust_%A_%a.log
# One comparison per task: row $SLURM_ARRAY_TASK_ID of <table.tsv>.
# Usage: sbatch --array=1-N%60 1_reprocessing/rescoring/rerun_consensus_array.sh <table.tsv>
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate proxlab_r
export TMPDIR=${SLURM_TMPDIR:-/tmp}
Rscript ${HPA_CODE:-$PWD}/1_reprocessing/rescoring/rerun_consensus.R "$1" "$SLURM_ARRAY_TASK_ID"
