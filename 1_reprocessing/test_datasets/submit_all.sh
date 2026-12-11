#!/bin/bash
# Submit the ProxLabelTest FragPipe pipeline:
#   per Thermo dataset: raw->mzML array job  ->  FragPipe LFQ-MBR job (afterok)
#   PXD036769 (SCIEX .wiff): FragPipe job waits on the wiff conversion job given as $1
# Usage: bash 1_reprocessing/test_datasets/submit_all.sh [wiff_conversion_jobid]
# Re-running is safe: already converted mzML files are skipped.

SCRIPTS=${HPA_CODE:-$PWD}/1_reprocessing/test_datasets
RES=${HPA_ROOT:-$PWD}/Results/ProxLabelTest/FragPipe
WIFF_JOB=$1
mkdir -p "$RES/logs"

for DS in PXD015530_MSV000084359 PXD015531_MSV000084360 PXD048043_MSV000093705 \
          PXD030970 PXD067868 PXD070586; do
    LIST=$RES/$DS/raw_files.txt
    tail -n +2 "$RES/$DS/sample_annotation.tsv" | cut -f1 > "$LIST"
    N=$(wc -l < "$LIST")
    CONV=$(sbatch --parsable --job-name="raw2mzML_$DS" --array=1-"$N"%40 \
           "$SCRIPTS/convert_raw_mzML.sh" "$LIST")

    # the 399-run dataset gets a bigger allocation
    if [[ $DS == PXD015531_MSV000084360 ]]; then RSRC=(--cpus-per-task=40 --mem=600G)
    else RSRC=(--cpus-per-task=24 --mem=250G); fi
    FP=$(sbatch --parsable --job-name="FP_$DS" --dependency=afterok:"$CONV" "${RSRC[@]}" \
         "$SCRIPTS/run_fragpipe.sh" "$DS")
    echo "$DS: $N runs  convert=$CONV  fragpipe=$FP"
done

DS=PXD036769_MSV000090338
DEP=(); [[ -n $WIFF_JOB ]] && DEP=(--dependency=afterok:"$WIFF_JOB")
FP=$(sbatch --parsable --job-name="FP_$DS" "${DEP[@]}" "$SCRIPTS/run_fragpipe.sh" "$DS")
echo "$DS: wiff=${WIFF_JOB:-none}  fragpipe=$FP"
