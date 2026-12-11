#!/bin/bash
#SBATCH --job-name=raw2mzML
#SBATCH --partition=general
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=Results/ProxLabelTest/FragPipe/logs/raw2mzML_%A_%a.log

# Convert one Thermo .raw file (line $SLURM_ARRAY_TASK_ID of the list) to mzML in <dataset>/mzML/.
# Usage: sbatch --array=1-N%50 1_reprocessing/test_datasets/convert_raw_mzML.sh raw_files.txt
# (1_reprocessing/test_datasets/submit_all.sh builds the list from the manifests' sample_annotation.tsv)

LIST=$1
RAW=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
TRFP=${SOFTWARE_DIR:-$HOME/Software}/fragpipe/tools/ThermoRawFileParser/ThermoRawFileParser

# raw files live in <dataset>/ or <dataset>/raw/RAW/; mzML always goes to <dataset>/mzML/
DS=$(echo "$RAW" | sed -E 's#(/ProxLabelTest/[^/]+)/.*#\1#')
OUTDIR=$DS/mzML
OUT=$OUTDIR/$(basename "$RAW" .raw).mzML
mkdir -p "$OUTDIR"

if [[ -s "$OUT" ]] && tail -c 200 "$OUT" | grep -q "</indexedmzML>"; then
    echo "Already converted: $OUT"; exit 0
fi

echo "Converting $RAW -> $OUT"
# -f=2: indexed mzML; peak picking is on by default (centroided MS1 and MS2)
$TRFP -i="$RAW" -o="$OUTDIR" -f=2 -L=1-
tail -c 200 "$OUT" | grep -q "</indexedmzML>" || { echo "ERROR: incomplete $OUT"; exit 1; }
