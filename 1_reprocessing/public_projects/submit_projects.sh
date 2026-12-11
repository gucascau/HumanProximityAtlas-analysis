#!/bin/bash
# Submit the download -> process (convert, FragPipe, cleanup) chain for every project in a list.
#   download: one SLURM array per repository, throttled (MassIVE rate-limits; PRIDE bandwidth ~2 MB/s)
#   process : one job per project, starts when that project's download task succeeds (afterok)
# The 8 TB storage cap is enforced inside 1_reprocessing/public_projects/download_project.sh via disk reservations.
# Usage: bash 1_reprocessing/public_projects/submit_projects.sh tierA_projects.tsv
#        AFTER_PRIDE=<jobid> AFTER_MassIVE=<jobid> bash 1_reprocessing/public_projects/submit_projects.sh tierB_projects.tsv
#        (optional: start that repository's downloads only after an earlier download array ends,
#         so tiers do not compete for the same limited bandwidth)
set -u
LIST=$(readlink -f "$1")
TAG=$(basename "$LIST" _projects.tsv)
SCRIPTS=${HPA_CODE:-$PWD}/1_reprocessing/public_projects
LOGS=${HPA_ROOT:-$PWD}/Results/PLStream/logs
mkdir -p "$LOGS"

for REPO in PRIDE MassIVE; do
    sub=$LOGS/projects_${TAG}_$REPO.tsv
    # skip projects already DONE or RUNNING (raw data may already be cleaned up)
    RES=${HPA_ROOT:-$PWD}/Results/PLStream
    { head -1 "$LIST"; awk -F'\t' -v r=$REPO 'NR>1 && $2==r' "$LIST" | while IFS= read -r line; do
          st=$(cut -f1 "$RES/${line%%$'\t'*}/STATUS" 2>/dev/null)
          [[ $st == DONE || $st == RUNNING ]] || echo "$line"; done; } > "$sub"
    n=$(( $(wc -l < "$sub") - 1 )); (( n > 0 )) || continue
    [[ $REPO == PRIDE ]] && THR=2 || THR=1          # concurrent projects per repository (MassIVE rate-limits)
    after_var=AFTER_$REPO; DEP=()
    [[ -n ${!after_var:-} ]] && DEP=(--dependency=afterany:${!after_var})
    # PRIDE files over Aspera by default (see 1_reprocessing/public_projects/download_project.sh); TRANSFER=ftp bash 1_reprocessing/public_projects/submit_projects.sh ... for FTP/HTTPS
    DL=$(sbatch --parsable --job-name=PL_dl_${TAG}_$REPO --array=1-$n%$THR "${DEP[@]}" \
         --export=ALL,TRANSFER=${TRANSFER:-aspera} \
         "$SCRIPTS/download_project.sh" "$sub")
    echo "$REPO: $n projects, download array $DL"

    for i in $(seq 1 $n); do
        row=$(awk -F'\t' -v k=$((i + 1)) 'NR==k' "$sub")
        PXD=$(cut -f1 <<<"$row"); RUNS=$(cut -f5 <<<"$row"); RUNS=${RUNS%.*}
        # resources by number of runs (FragPipe/IonQuant memory grows with runs)
        if   (( RUNS <= 40 ));  then R=(--cpus-per-task=16 --mem=120G --time=2-00:00:00)
        elif (( RUNS <= 120 )); then R=(--cpus-per-task=24 --mem=250G --time=4-00:00:00)
        elif (( RUNS <= 500 )); then R=(--cpus-per-task=40 --mem=500G --time=10-00:00:00)
        else                         R=(--cpus-per-task=48 --mem=900G --time=14-00:00:00); fi
        P=$(sbatch --parsable --job-name=PL_$PXD --dependency=afterok:${DL}_$i "${R[@]}" \
            "$SCRIPTS/process_project.sh" "$PXD")
        printf "  %-10s runs=%-4s download=%s_%s process=%s\n" "$PXD" "$RUNS" "$DL" "$i" "$P"
    done
done
