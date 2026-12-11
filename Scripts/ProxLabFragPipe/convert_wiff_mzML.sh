#!/bin/bash
#SBATCH --job-name=wiff2mzML
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=2-00:00:00
#SBATCH --output=Results/ProxLabelTest/FragPipe/logs/wiff2mzML_%j.log

# SCIEX .wiff -> mzML for PXD036769 using ProteoWizard msconvert (Windows build under wine)
# in the official pwiz container. ThermoRawFileParser and Linux msconvert cannot read .wiff.

PWIZ_DIR=${SOFTWARE_DIR:-$HOME/Software}/pwiz
SIF=$PWIZ_DIR/pwiz-skyline.sif
DS=${HPA_ROOT:-$PWD}/Datasets/ProxLabelTest/PXD036769_MSV000090338
NPAR=4

export APPTAINER_CACHEDIR=$PWIZ_DIR/cache APPTAINER_TMPDIR=$PWIZ_DIR/tmp
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR" "$DS/mzML"
if [[ ! -s $SIF ]]; then
    apptainer pull "$SIF" docker://proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses:latest || exit 1
fi

convert() {
    local name=$1 out=$DS/mzML/${1%.wiff}.mzML
    if [[ -s "$out" ]] && tail -c 200 "$out" | grep -q "</indexedmzML>"; then
        echo "Already converted: $out"; return 0
    fi
    # each conversion gets its own writable overlay for the wine prefix
    apptainer exec --cleanenv --writable-tmpfs -B "$DS":/data --pwd /data/raw/RAW "$SIF" \
        mywine msconvert "$name" --mzML --zlib -o /data/mzML \
        --filter "peakPicking vendor msLevel=1-" --filter "titleMaker <RunId>.<ScanNumber>.<ScanNumber>.<ChargeState>"
    tail -c 200 "$out" | grep -q "</indexedmzML>" && echo "OK $name" || { echo "ERROR $name"; return 1; }
}
export -f convert; export DS SIF

ls "$DS"/raw/RAW/*.wiff | xargs -n1 basename | xargs -P $NPAR -I{} bash -c 'convert "$@"' _ {}
# fail the job (and its dependent FragPipe job) if any file is missing
n_wiff=$(ls "$DS"/raw/RAW/*.wiff | wc -l); n_ok=$(ls "$DS"/mzML/*.mzML 2>/dev/null | wc -l)
echo "$n_ok / $n_wiff converted"; [[ $n_ok -eq $n_wiff ]]
