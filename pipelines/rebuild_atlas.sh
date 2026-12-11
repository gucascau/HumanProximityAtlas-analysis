#!/bin/bash
#SBATCH --job-name=atlas_rebuild
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=Results/BaitInteractomes/logs/rebuild_%x_%j.log
# Rebuild the integrated atlas and its downstream analyses, in dependency order.
# Usage: sbatch pipelines/rebuild_atlas.sh A    (atlas, analyses not needing the proximity map, proximity map + noHCM)
#        sbatch pipelines/rebuild_atlas.sh B    (analyses and figures built on the proximity map)
# START_AT (env, optional) = first step to run, e.g. START_AT=4_proximity_map/proximity_map.py (resume after a failure).
# Stops at the first failing step. RULE (env, default partial_mnar) = which toolkit results 3_atlas/assembly/integrate_ok_results.py reads.
set -uo pipefail
S=${HPA_CODE:-$PWD}
PY=${PYTHON:-python3}
RULE=${RULE:-partial_mnar}
A=(
  "3_atlas/assembly/integrate_ok_results.py --rule $RULE"
  "3_atlas/organisation/binary_pca_and_function.py"
  "3_atlas/assembly/make_bait_binding_table.py"
  "3_atlas/network_comparison/annotate_binding_proteins.py"
  "3_atlas/network_comparison/compare_to_authors.py"
  "3_atlas/organisation/bait_heatmaps.py"
  "3_atlas/organisation/shared_binding_proteins.py"
  "3_atlas/organisation/heatmap_shared_binding.py"
  "3_atlas/organisation/project_shared_binding.py"
  "3_atlas/organisation/compartment_core_binding.py"
  "3_atlas/organisation/compare_cell_conditions.py"
  "3_atlas/organisation/compare_technologies.py"
  "3_atlas/organisation/context_interpretation.py"
  "3_atlas/organisation/mito_shared_binding.py"
  "3_atlas/organisation/plot_bait_comparison_changes.py"
  "3_atlas/assembly/sensitivity_analysis.py"
  "3_atlas/organisation/plot_core_periphery.py"
  "3_atlas/network_comparison/plot_support_figure.py"
  "3_atlas/network_comparison/plot_author_comparison.py"
  "4_proximity_map/proximity_map.py"
  "4_proximity_map/proximity_map.py noHCM"
)
Bsteps=(
  "4_proximity_map/integration_gain.py"
  "figures/panels/plot_fig_proximity_map.py"
  "6_applications/disease/disease_neighbourhood_enrichment.py"
  "6_applications/disease/disease_candidate_prediction.py"
  "3_atlas/assembly/make_project_summary.py"
  "figures/panels/plot_figure1_panels.py"
  "figures/panels/plot_fig1c_cluster_markers.py"
  "figures/panels/plot_fig1c_baits_by_function.py"
  "figures/panels/plot_fig_pca_location.py"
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
