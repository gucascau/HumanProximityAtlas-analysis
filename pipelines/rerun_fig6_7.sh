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
S=${HPA_CODE:-$PWD}
PY=${PYTHON:-python3}
cd "$S"
for step in "5_evaluation/temporal_holdout.py" "5_evaluation/hpa_concordance.py" \
            "3_atlas/network_comparison/string_comparison.py" "5_evaluation/hein2025_validation.py" \
            "5_evaluation/hein2025_validation.py official" "figures/panels/fig_hein2025_validation.py" \
            "figures/panels/fig_hein2025_remodeling.py" "figures/extended_data/ed9_organelle_ip.py" \
            "6_applications/wt1/wt1_query.py" "figures/panels/fig5_map_validation.py" "figures/panels/fig6_applications.py" "figures/panels/fig7_wt1.py network" "figures/supplementary/supp7_validation.py" "figures/supplementary/supp13_wt1_query.py"; do
  echo "===== $(date '+%F %T') START $step"; t0=$SECONDS
  if ! $PY $step; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE"
