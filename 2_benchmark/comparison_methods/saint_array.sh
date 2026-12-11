#!/bin/bash
# SAINTexpress for the benchmark comparisons, split over array tasks.
# Submit: sbatch --array=0-19 2_benchmark/comparison_methods/saint_array.sh real [spc|int]   |   sbatch --array=0-9 2_benchmark/comparison_methods/saint_array.sh null [spc|int]
#SBATCH --job-name=saint_bm
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=Results/Benchmark/logs/saint_%x_%A_%a.log
KIND=${1:-real}
MODE=${2:-spc}
N=${SLURM_ARRAY_TASK_COUNT:-1}
export TMPDIR=${SLURM_TMPDIR:-/tmp}
${PYTHON:-python3} \
    ${HPA_CODE:-$PWD}/2_benchmark/comparison_methods/run_saint_benchmark.py \
    "$KIND" "$SLURM_ARRAY_TASK_ID" "$N" "$MODE"
