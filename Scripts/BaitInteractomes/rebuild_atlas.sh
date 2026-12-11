#!/bin/bash
#SBATCH --job-name=atlas_rebuild
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=Results/BaitInteractomes/logs/rebuild_%x_%j.log
# Rebuild the integrated atlas and its downstream analyses, in dependency order.
# Usage: sbatch rebuild_atlas.sh A    (atlas, analyses not needing the proximity map, proximity map + noHCM)
#        sbatch rebuild_atlas.sh B    (analyses and figures built on the proximity map)
# START_AT (env, optional) = first step to run, e.g. START_AT=BaitInteractomes/proximity_map.py (resume after a failure).
# Stops at the first failing step. RULE (env, default partial_mnar) = which toolkit results integrate_ok_results.py reads.
set -uo pipefail
S=${HPA_ROOT:-$PWD}/Scripts
PY=${PYTHON:-python3}
RULE=${RULE:-partial_mnar}
A=(
  "BaitInteractomes/integrate_ok_results.py --rule $RULE"
  "BaitInteractomes/binary_pca_and_function.py"
  "BaitInteractomes/make_bait_binding_table.py"
  "NetworkComparison/annotate_binding_proteins.py"
  "NetworkComparison/compare_to_authors.py"
  "BaitInteractomes/bait_heatmaps.py"
  "BaitInteractomes/shared_binding_proteins.py"
  "BaitInteractomes/heatmap_shared_binding.py"
  "BaitInteractomes/project_shared_binding.py"
  "BaitInteractomes/compartment_core_binding.py"
  "BaitInteractomes/compare_cell_conditions.py"
  "BaitInteractomes/compare_technologies.py"
  "BaitInteractomes/context_interpretation.py"
  "BaitInteractomes/mito_shared_binding.py"
  "BaitInteractomes/plot_bait_comparison_changes.py"
  "BaitInteractomes/sensitivity_analysis.py"
  "BaitInteractomes/plot_core_periphery.py"
  "NetworkComparison/plot_support_figure.py"
  "NetworkComparison/plot_author_comparison.py"
  "BaitInteractomes/proximity_map.py"
  "BaitInteractomes/proximity_map.py noHCM"
)
Bsteps=(
  "BaitInteractomes/integration_gain.py"
  "BaitInteractomes/plot_fig_proximity_map.py"
  "BaitInteractomes/disease_neighbourhood_enrichment.py"
  "BaitInteractomes/disease_candidate_prediction.py"
  "BaitInteractomes/make_project_summary.py"
  "BaitInteractomes/plot_figure1_panels.py"
  "BaitInteractomes/plot_fig1c_cluster_markers.py"
  "BaitInteractomes/plot_fig1c_baits_by_function.py"
  "BaitInteractomes/plot_fig_pca_location.py"
)
if [ "${1:-A}" = "A" ]; then STEPS=("${A[@]}"); else STEPS=("${Bsteps[@]}"); fi
cd "$S"
skip=${START_AT:+1}
for step in "${STEPS[@]}"; do
  if [ -n "$skip" ] && [ "$step" != "${START_AT}" ]; then echo "===== skip $step"; continue; fi
  skip=""
  set -- $step
  echo "===== $(date '+%F %T') START $step"
  t0=$SECONDS
  if ! $PY "$S/$1" "${@:2}"; then echo "===== FAILED: $step"; exit 1; fi
  echo "===== $(date '+%F %T') DONE $step ($((SECONDS - t0)) s)"
done
echo "===== ALL DONE (${#STEPS[@]} steps)"
