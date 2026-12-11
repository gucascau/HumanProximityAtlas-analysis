#!/bin/bash
#SBATCH --job-name=wt1_tk
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=Results/WT1Proximity/ProxLabToolkit/logs/wt1_%A_%a.log
# One comparison per array task (1-5 vs Mock_Ind, 6-10 direct; see 1_reprocessing/wt1/run_wt1_vs_mock.R). Usage: sbatch --array=1-10 1_reprocessing/wt1/run_wt1_vs_mock.sh [partial_mnar|mixed]
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate proxlab_r
export TMPDIR=${SLURM_TMPDIR:-/tmp}
cd "$TMPDIR"   # MSstats writes log files into the working directory
Rscript ${HPA_CODE:-$PWD}/1_reprocessing/wt1/run_wt1_vs_mock.R "$SLURM_ARRAY_TASK_ID" "${1:-partial_mnar}"
