#!/bin/bash
#SBATCH --job-name=map_fig5
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=3:00:00
#SBATCH --output=Results/BaitInteractomes/logs/map_fig5_%j.log
# Proximity map with re-curated names, its k sweep and stability, the analyses built on it, and the Fig. 5 figures.
set -uo pipefail
S=${HPA_CODE:-$PWD}
PY=${PYTHON:-python3}
cd "$S"
for step in "4_proximity_map/proximity_map.py" "4_proximity_map/proximity_map.py noHCM" "4_proximity_map/proximity_map.py sweep" "4_proximity_map/nmf_stability.py" \
            "4_proximity_map/integration_gain.py" "figures/panels/plot_fig_proximity_map.py" "6_applications/disease/disease_neighbourhood_enrichment.py" \
            "6_applications/disease/disease_candidate_prediction.py" "figures/panels/fig5_map_validation.py" "figures/panels/fig6_applications.py" "figures/supplementary/supp4_5_6_9_10_map_disease.py" "figures/make_figure_set.py"; do
  echo "===== $(date '+%F %T') START $step"; t0=$SECONDS
  if ! $PY $step; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE"
