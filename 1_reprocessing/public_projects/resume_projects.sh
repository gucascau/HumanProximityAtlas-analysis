#!/bin/bash
# Resume every unfinished project of a list (e.g. projects left behind by failed/cancelled jobs):
#   - download complete (.download_complete) but no FragPipe result -> 1_reprocessing/public_projects/process_project.sh now
#     (convert -> FragPipe -> verify -> delete raw/mzML/intermediates), no download dependency
#   - download missing or partial -> download -> process chain via 1_reprocessing/public_projects/submit_projects.sh
#     (partial files on disk are resumed, not re-downloaded)
# Skipped: projects DONE or RUNNING, and projects that already have a queued/running job
# (a process job stuck in DependencyNeverSatisfied is cancelled and resubmitted).
# Usage: [AFTER_PRIDE=<jobid>] [AFTER_MassIVE=<jobid>] bash 1_reprocessing/public_projects/resume_projects.sh <list.tsv> [--dry-run]
set -u
LIST=$(readlink -f "$1"); DRY=${2:-}
SCRIPTS=${HPA_CODE:-$PWD}/1_reprocessing/public_projects
WORK=${HPA_ROOT:-$PWD}/Datasets/PLStream
RES=${HPA_ROOT:-$PWD}/Results/PLStream
TAG=$(basename "$LIST" _projects.tsv)_resume$(date +%m%d%H%M)
TODL=$RES/logs/${TAG}_projects.tsv
head -1 "$LIST" > "$TODL"
# download arrays still queued/running: their project lists, to skip projects already in them
active_lists=$(squeue -u "$USER" -h -o "%j %T" | awk '$1 ~ /^PL_dl_/{sub(/^PL_dl_/, "", $1); print $1}' | sort -u |
               sed "s#^#$RES/logs/projects_#; s#\$#.tsv#")

n_proc=0; n_skip=0
while IFS= read -r line; do
    p=${line%%$'\t'*}
    runs=$(cut -f5 <<<"$line"); runs=${runs%.*}
    st=$(cut -f1 "$RES/$p/STATUS" 2>/dev/null)
    [[ $st == DONE || $st == RUNNING ]] && { n_skip=$((n_skip + 1)); continue; }
    jobs=$(squeue -u "$USER" -h -n "PL_$p" -o "%i %r")
    stuck=$(awk '/DependencyNeverSatisfied/{print $1}' <<<"$jobs")
    if [[ -n $stuck ]]; then
        [[ $DRY == --dry-run ]] || scancel $stuck
    elif [[ -n $jobs ]] || grep -qsP "^$p\t" $active_lists /dev/null; then
        echo "  $p: already queued, skipped"; n_skip=$((n_skip + 1)); continue
    fi

    if [[ -f $WORK/$p/.download_complete ]]; then
        # resources by number of runs, as in 1_reprocessing/public_projects/submit_projects.sh
        if   (( runs <= 40 ));  then R=(--cpus-per-task=16 --mem=120G --time=2-00:00:00)
        elif (( runs <= 120 )); then R=(--cpus-per-task=24 --mem=250G --time=4-00:00:00)
        elif (( runs <= 500 )); then R=(--cpus-per-task=40 --mem=500G --time=10-00:00:00)
        else                         R=(--cpus-per-task=48 --mem=900G --time=14-00:00:00); fi
        if [[ $DRY == --dry-run ]]; then
            echo "  $p: downloaded -> FragPipe (runs=$runs, ${R[*]})"
        else
            j=$(sbatch --parsable --job-name=PL_$p "${R[@]}" "$SCRIPTS/process_project.sh" "$p")
            echo "  $p: downloaded -> FragPipe job $j (runs=$runs)"
        fi
        n_proc=$((n_proc + 1))
    else
        have=$(du -sb "$WORK/$p/raw" 2>/dev/null | awk '{printf "%.1f", $1/1e9}')
        echo "  $p: download ${have:-0}/$(cut -f6 <<<"$line") GB -> download + FragPipe + cleanup"
        echo "$line" >> "$TODL"
    fi
done < <(tail -n +2 "$LIST")

n_dl=$(( $(wc -l < "$TODL") - 1 ))
echo "$(basename "$LIST"): $n_proc straight to FragPipe, $n_dl to download first, $n_skip skipped (done/queued)"
if (( n_dl > 0 )) && [[ $DRY != --dry-run ]]; then
    bash "$SCRIPTS/submit_projects.sh" "$TODL"
fi
