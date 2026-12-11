#!/bin/bash
#SBATCH --job-name=post_robust_chain
#SBATCH --partition=general
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=Results/Benchmark/logs/post_robust_chain_%j.log
# After the robust consensus reruns (Results/Rerun_robust/) finish: count STATUS, rebuild the benchmark tables
# (null, real, matched error, spike-in) and redraw Fig. 2. Submit with --dependency=afterany:<array job id>.
B=${HPA_ROOT:-$PWD}
L=$B/Results/Benchmark/logs
cd "$B"
echo "STATUS:"
find Results/Rerun_robust -name STATUS -exec head -c 7 {} \; -exec echo \; | cut -f1 | sort | uniq -c
cd "${HPA_CODE:-$B}"
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate base
export PL_TOOLKIT_RULE=robust
python 2_benchmark/benchmark_figure2.py > $L/benchmark_robust.log 2>&1 && echo "bench ok"
python 2_benchmark/matched_fpr_benchmark.py > $L/matched_robust.log 2>&1 && echo "matched ok"
python 2_benchmark/spikein_benchmark.py > $L/spikein_robust.log 2>&1 && echo "spike ok"
python figures/panels/fig2_main.py > $L/fig2_robust.log 2>&1 && echo "fig2 ok"
python figures/extended_data/ed1_ed2_collection_calibration.py calibration > $L/ed_calibration_robust.log 2>&1 && echo "ED calibration ok"
date
