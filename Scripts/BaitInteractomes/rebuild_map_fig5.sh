#!/bin/bash
#SBATCH --job-name=map_fig5
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=3:00:00
#SBATCH --output=Results/BaitInteractomes/logs/map_fig5_%j.log
# Proximity map with re-curated names, its k sweep and stability, the analyses built on it, and the Fig. 5 figures.
set -uo pipefail
S=${HPA_ROOT:-$PWD}/Scripts/BaitInteractomes
PY=${PYTHON:-python3}
cd "$S"
for step in "proximity_map.py" "proximity_map.py noHCM" "proximity_map.py sweep" "nmf_stability.py" \
            "integration_gain.py" "plot_fig_proximity_map.py" "disease_neighbourhood_enrichment.py" \
            "disease_candidate_prediction.py" "fig5_map_validation.py" "fig6_applications.py" "supp_map_nm.py" "make_figure_set.py"; do
  echo "===== $(date '+%F %T') START $step"; t0=$SECONDS
  if ! $PY $step; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE"
