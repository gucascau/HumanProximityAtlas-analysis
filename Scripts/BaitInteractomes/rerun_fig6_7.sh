#!/bin/bash
#SBATCH --job-name=fig6_7
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=Results/BaitInteractomes/logs/fig6_7_%j.log
# Fig. 6 / Supp Fig. 9 / Hein validation / WT1 query analyses on the vote-based atlas (2026-11-13), then their figures.
# Fig. 7 / Supp Fig. 10 figures are drawn separately after their neighbourhood-name maps are re-curated.
set -uo pipefail
S=${HPA_ROOT:-$PWD}/Scripts
PY=${PYTHON:-python3}
cd "$S"
for step in "BaitInteractomes/temporal_holdout.py" "BaitInteractomes/hpa_concordance.py" \
            "NetworkComparison/string_comparison.py" "BaitInteractomes/hein2025_validation.py" \
            "BaitInteractomes/hein2025_validation.py official" "BaitInteractomes/fig_hein2025_validation.py" \
            "BaitInteractomes/fig_hein2025_remodeling.py" "BaitInteractomes/fig_ED_hein2025.py" \
            "BaitInteractomes/wt1_query.py" "BaitInteractomes/fig5_map_validation.py" "BaitInteractomes/fig6_applications.py" "BaitInteractomes/fig7_wt1.py network" "BaitInteractomes/supp_validation_figure.py" "BaitInteractomes/supp_wt1_figure.py"; do
  echo "===== $(date '+%F %T') START $step"; t0=$SECONDS
  if ! $PY $step; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE"
