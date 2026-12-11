#!/bin/bash
# Extended Data Figs 7-8 on the robust toolkit results with the >= 3-test vote (2026-11-14), as Figs 2-3 and the atlas.
set -uo pipefail
S=${HPA_ROOT:-$PWD}/Scripts
PY=${PYTHON:-python3}
export PL_TOOLKIT_RULE=robust
cd "$S"
for step in "BaitInteractomes/scoring_atlas_benchmark.py" "BaitInteractomes/atlas_qc_variant.py" \
            "BaitInteractomes/fig_scoring_swap.py" "Benchmark/qc_sensitivity_benchmark.py" "Benchmark/fig_qc_sensitivity.py"; do
  echo "===== $(date '+%F %T') START $step"; t0=$SECONDS
  if ! $PY $step; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE"
