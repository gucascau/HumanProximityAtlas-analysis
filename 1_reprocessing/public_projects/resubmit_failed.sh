#!/bin/bash
# Resubmit projects whose download task failed or was cancelled: their process job is stuck in
# "DependencyNeverSatisfied" (or missing). Cancels the stuck process job and submits a fresh
# download -> process chain for those projects. Partial downloads on disk are resumed.
# Usage: [AFTER_PRIDE=<jobid>] [AFTER_MassIVE=<jobid>] bash 1_reprocessing/public_projects/resubmit_failed.sh <project_list.tsv> [--all-missing]
#   default      : only projects whose process job is stuck (DependencyNeverSatisfied)
#   --all-missing: every project in the list not DONE/RUNNING and without a queued/running job
set -u
LIST=$(readlink -f "$1"); MODE=${2:-}
SCRIPTS=${HPA_CODE:-$PWD}/1_reprocessing/public_projects
RES=${HPA_ROOT:-$PWD}/Results/PLStream
TAG=$(basename "$LIST" _projects.tsv)_retry$(date +%m%d%H%M)
OUT=$RES/logs/${TAG}_projects.tsv

head -1 "$LIST" > "$OUT"
while IFS= read -r line; do
    p=${line%%$'\t'*}
    st=$(cut -f1 "$RES/$p/STATUS" 2>/dev/null)
    [[ $st == DONE || $st == RUNNING ]] && continue
    stuck=$(squeue -u "$USER" -h -n "PL_$p" -o "%i %r" | awk '/DependencyNeverSatisfied/{print $1}')
    queued=$(squeue -u "$USER" -h -n "PL_$p" -o "%i %r" | grep -v DependencyNeverSatisfied)
    if [[ -n $stuck ]]; then
        scancel $stuck; echo "$line" >> "$OUT"
    elif [[ $MODE == --all-missing && -z $queued ]]; then
        echo "$line" >> "$OUT"
    fi
done < <(tail -n +2 "$LIST")

n=$(( $(wc -l < "$OUT") - 1 ))
echo "$n project(s) to resubmit: $(tail -n +2 "$OUT" | cut -f1 | tr '\n' ' ')"
(( n > 0 )) && bash "$SCRIPTS/submit_projects.sh" "$OUT"
