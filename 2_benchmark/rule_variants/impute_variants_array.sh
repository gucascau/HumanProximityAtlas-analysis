#!/bin/bash
# Array wrapper for 2_benchmark/rule_variants/impute_variants.R: task i (0-based) -> rule RULES[i / N], row (i % N) + 1 of impute_test.tsv.
# Submit: sbatch --array=0-239%30 2_benchmark/rule_variants/impute_variants_array.sh
#SBATCH --job-name=imp_var
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=Results/Benchmark/logs/imp_var_%A_%a.log
RULES=(oc ocmaj ocmin)
T=${HPA_ROOT:-$PWD}/Results/Benchmark/impute_test/impute_test.tsv
N=$(( $(wc -l < $T) - 1 ))
i=$SLURM_ARRAY_TASK_ID
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate proxlab_r
export TMPDIR=${SLURM_TMPDIR:-/tmp}
Rscript ${HPA_CODE:-$PWD}/2_benchmark/rule_variants/impute_variants.R "$T" $(( i % N + 1 )) ${RULES[$(( i / N ))]}
