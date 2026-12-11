#!/bin/bash
#SBATCH --job-name=ProxLabToolkit
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=Results/ProxLabelTest/ProxLabToolkit/logs/toolkit_%A_%a.log

# One ProxLabToolkit comparison per array task (row $SLURM_ARRAY_TASK_ID of comparisons.tsv).
# Usage: sbatch --array=1-N%30 1_reprocessing/test_datasets/run_toolkit_array.sh [comparisons.tsv]   (default: ProxLabelTest)
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate proxlab_r
export TMPDIR=${SLURM_TMPDIR:-/tmp}
COMPARISONS=${1:-${HPA_ROOT:-$PWD}/Results/ProxLabelTest/ProxLabToolkit/comparisons.tsv}
Rscript ${HPA_CODE:-$PWD}/1_reprocessing/test_datasets/run_toolkit_comparison.R \
    "$COMPARISONS" "$SLURM_ARRAY_TASK_ID"
