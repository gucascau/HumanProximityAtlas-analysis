#!/bin/bash
#SBATCH --job-name=rerun_impf
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --output=Results/Benchmark/logs/rerun_impf_%A_%a.log
# One comparison per task: row $SLURM_ARRAY_TASK_ID of <table.tsv>, missing-value rule <rule>, final statistics.
# Usage: sbatch --array=1-N%60 2_benchmark/rule_variants/rerun_impute_final_array.sh <table.tsv> <rule>   (RERUN_TAG passes through)
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate proxlab_r
export TMPDIR=${SLURM_TMPDIR:-/tmp}
Rscript ${HPA_CODE:-$PWD}/2_benchmark/rule_variants/rerun_impute_final.R "$1" "$SLURM_ARRAY_TASK_ID" "$2"
