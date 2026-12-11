#!/bin/bash
#SBATCH --job-name=FragPipe
#SBATCH --partition=himem
#SBATCH --cpus-per-task=24
#SBATCH --mem=250G
#SBATCH --time=7-00:00:00
#SBATCH --output=Results/ProxLabelTest/FragPipe/logs/fragpipe_%x_%j.log

# FragPipe LFQ-MBR (MSFragger -> MSBooster -> Percolator -> ProteinProphet -> Philosopher -> IonQuant MaxLFQ)
# for one ProxLabelTest dataset. Based on HumanUrine/Scripts/FragPipeTest_Updated.sh.
# Usage: sbatch --job-name=FP_<dataset> 1_reprocessing/test_datasets/run_fragpipe.sh <dataset>

DATASET=$1
source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate fragpipe_env

export FRAGPIPE_HOME=${SOFTWARE_DIR:-$HOME/Software}/fragpipe
RES=${HPA_ROOT:-$PWD}/Results/ProxLabelTest/FragPipe/$DATASET
DB=${HPA_ROOT:-$PWD}/Datasets/ProxLabelTest/FASTA/ProxLabel_human_sp_tags_2026-10-15.decoys-contam.fas
MANIFEST=$RES/manifest.fp-manifest
WORKFLOW=$RES/LFQ-MBR_${DATASET}.workflow
THREADS=${SLURM_CPUS_PER_TASK:-24}
RAM=$(( ${SLURM_MEM_PER_NODE:-256000} / 1024 - 20 ))   # GB, leave headroom for the JVM

# ---- workflow: stock LFQ-MBR + human/tag database + instrument-specific tolerances
# set key=value; append if the key is absent (the stock workflow has no database.db-path line,
# and FragPipe then silently falls back to the last database cached in its GUI settings)
setp() { grep -q "^$1=" "$WORKFLOW" && sed -i "s#^$1=.*#$1=$2#" "$WORKFLOW" || echo "$1=$2" >> "$WORKFLOW"; }
cp $FRAGPIPE_HOME/workflows/LFQ-MBR.workflow "$WORKFLOW"
setp database.db-path "$DB"
setp database.decoy-tag rev_

case $DATASET in
  PXD015530_MSV000084359|PXD015531_MSV000084360|PXD067868)
    # ion-trap MS2 (low-res fragments): Orbitrap Elite CID (PXD0155xx), Orbitrap Eclipse HCD-IT (PXD067868)
    setp msfragger.fragment_mass_tolerance 0.6
    setp msfragger.fragment_mass_units 0
    setp msfragger.deisotope 0
    setp msbooster.predict-spectra false   # spectral model is trained on HCD/Orbitrap
    ;;
  PXD036769_MSV000090338)
    # SCIEX TripleTOF 6600
    setp msfragger.precursor_mass_lower -50
    setp msfragger.precursor_mass_upper 50
    setp msfragger.fragment_mass_tolerance 50
    ;;
  *) ;;  # Orbitrap HCD with Orbitrap MS2 (QE-HF, HF-X, Exploris 480): stock 20 ppm / 20 ppm
esac

# ---- sanity checks: every mzML in the manifest must exist
missing=$(cut -f1 "$MANIFEST" | while read -r f; do [[ -s $f ]] || echo "$f"; done)
if [[ -n $missing ]]; then echo "Missing mzML files:"; echo "$missing"; exit 1; fi
echo "Dataset $DATASET: $(wc -l < "$MANIFEST") runs, threads=$THREADS, ram=${RAM}G"
grep -q "^database.db-path=$DB$" "$WORKFLOW" || { echo "ERROR: database not set in $WORKFLOW"; exit 1; }
grep -E "^(database.db-path|msfragger.(precursor_mass_(lower|upper)|fragment_mass_(tolerance|units)|deisotope)|msbooster.predict-spectra)=" "$WORKFLOW"

$FRAGPIPE_HOME/bin/fragpipe --headless --workflow "$WORKFLOW" --manifest "$MANIFEST" \
    --workdir "$RES" --threads "$THREADS" --ram "$RAM" \
    --config-tools-folder $FRAGPIPE_HOME/tools/
