#!/bin/bash
#SBATCH --job-name=bench_all
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=Results/Benchmark/logs/bench_all_%j.log
# Re-run the Figure 2 benchmarks in dependency order (matched-FPR thresholds feed reproducibility).
# PL_TOOLKIT_RULE (env) selects the toolkit run evaluated: partial_mnar (default) or mixed.
set -uo pipefail
S=${HPA_ROOT:-$PWD}/Scripts/Benchmark
PY=${PYTHON:-python3}
cd "$S"
for s in benchmark_figure2.py matched_fpr_benchmark.py reproducibility_benchmark.py spikein_benchmark.py; do
  echo "===== $(date '+%F %T') START $s (rule ${PL_TOOLKIT_RULE:-partial_mnar})"
  $PY "$S/$s" || { echo "===== FAILED: $s"; exit 1; }
  echo "===== $(date '+%F %T') DONE $s"
done
echo "===== ALL DONE"
