#!/bin/bash
#SBATCH --partition=himem
#SBATCH --output=Results/PLStream/logs/process_%x_%j.log

# Convert -> FragPipe LFQ-MBR -> verify -> clean up, for one downloaded project.
# Usage: sbatch --job-name=PL_<PXD> --cpus-per-task=N --mem=XG --time=T 1_reprocessing/public_projects/process_project.sh <PXD>
# Cleanup runs only if FragPipe succeeded: raw + mzML + search intermediates are deleted,
# results needed by ProxLabToolkit are kept, the disk reservation is released.
set -u
PXD=$1
WORK=${HPA_ROOT:-$PWD}/Datasets/PLStream
# optional overrides (sbatch --export=ALL,PL_DB=...,PL_RES=...), e.g. host + pathogen databases for infection studies
RES=${PL_RES:-${HPA_ROOT:-$PWD}/Results/PLStream/$PXD}
DB=${PL_DB:-${HPA_ROOT:-$PWD}/Datasets/ProxLabelTest/FASTA/ProxLabel_human_sp_tags_2026-10-15.decoys-contam.fas}
export FRAGPIPE_HOME=${SOFTWARE_DIR:-$HOME/Software}/fragpipe
TRFP=$FRAGPIPE_HOME/tools/ThermoRawFileParser/ThermoRawFileParser
SIF=${SOFTWARE_DIR:-$HOME/Software}/pwiz/pwiz-skyline.sif
CPUS=${SLURM_CPUS_PER_TASK:-16}
RAM=$(( ${SLURM_MEM_PER_NODE:-128000} / 1024 * 8 / 10 ))   # 80%: vendor (Bruker/Thermo) readers need memory outside the Java heap
RAWD=$WORK/$PXD/raw; MZ=$WORK/$PXD/mzML
mkdir -p "$RES" "$MZ"
status() { echo -e "$1\t$(date '+%F %T')\t$2" > "$RES/STATUS"; echo "[$(date)] $1: $2"; }
fail() { status FAILED "$1"; exit 1; }

source "${CONDA_BASE:-$(conda info --base)}/etc/profile.d/conda.sh"
conda activate fragpipe_env
[[ -f $WORK/$PXD/.download_complete ]] || fail "download not complete"
status RUNNING "converting"

# ---------------------------------------------------------------- inputs per vendor (by file type)
# Bruker: unpack zipped/tarred .d folders; FragPipe reads .d natively
# Some archives hold the .d folder itself, others only its contents (analysis.tdf, *.m, ...):
# those must be unpacked into their own <run>.d/, or all runs overwrite each other in one folder.
# Archives are CRC-tested first: a damaged download (bad CRC) is deleted, not unpacked, and the
# project goes back to download. Unpacked runs get <run>.d/.unzip_ok, so 1_reprocessing/public_projects/download_project.sh does
# not fetch their (deleted) archives again. An archive that is still damaged after a re-download
# is corrupt in the repository itself: it is listed in corrupt_source.txt (1_reprocessing/public_projects/download_project.sh
# then skips it) and the run is excluded like any other corrupt run.
SEEN=$WORK/$PXD/badzip_seen.txt; SRC_BAD=$WORK/$PXD/corrupt_source.txt; touch "$SEEN" "$SRC_BAD"
n_badzip=0
while IFS= read -r z; do
    d=${z%.[zZ][iI][pP]}; b=$(basename "$d")
    if ! unzip -tqq "$z" >/dev/null 2>&1; then
        rel=${z#"$RAWD"/}; rm -f "$z"
        if grep -qxF "$rel" "$SEEN"; then
            echo "corrupt in repository (bad CRC after re-download), run excluded: $(basename "$z")"
            grep -qxF "$rel" "$SRC_BAD" || echo "$rel" >> "$SRC_BAD"
        else
            echo "corrupt archive (bad CRC), deleted for re-download: $(basename "$z")"
            echo "$rel" >> "$SEEN"; n_badzip=$((n_badzip + 1))
        fi
        continue
    fi
    if unzip -Z1 "$z" | grep -q "^$b/"; then (cd "$(dirname "$z")" && unzip -qo "$z")
    else rm -f "$d"; mkdir -p "$d" && unzip -qo "$z" -d "$d"; fi &&
        chmod -R u+w "$d" && touch "$d/.unzip_ok" && rm "$z"
done < <(find "$RAWD" -iname "*.d.zip")
if (( n_badzip > 0 )); then
    rm -f "$WORK/$PXD/.download_complete"
    fail "$n_badzip corrupt .d.zip archive(s) deleted; resubmit (1_reprocessing/public_projects/resume_projects.sh) to re-download them"
fi
find "$RAWD" -iname "*.d.tar*" -exec sh -c 'cd "$(dirname "$1")" && tar xf "$1" && rm "$1"' _ {} \;

# Duplicate run names: MassIVE "updates/<date>_<user>/" re-uploads repeat runs (identical copies or
# corrected versions). Keep one copy per run name - the newest update - and delete the others, so
# mzML/experiment names stay unique and superseded files are not searched.
python3 -I - "$RAWD" <<'PYEOF'
import os, re, sys, shutil
root = sys.argv[1]; runs = {}
for d, dirs, files in os.walk(root):
    for x in [x for x in dirs if x.lower().endswith(".d")]:
        runs.setdefault(x.lower(), []).append(os.path.join(d, x)); dirs.remove(x)
    for f in files:
        if f.lower().endswith((".raw", ".wiff")):
            runs.setdefault(f.lower(), []).append(os.path.join(d, f))
def rank(p):  # newest updates/<date> folder first, then the top-level copy
    m = re.findall(r"/updates/(\d{4}-\d{2}-\d{2})", p)
    return (max(m) if m else "", p)
for name, paths in runs.items():
    if len(paths) < 2: continue
    keep, *drop = sorted(paths, key=rank, reverse=True)
    for p in drop:
        print(f"duplicate run, keeping {os.path.relpath(keep, root)}; deleting {os.path.relpath(p, root)}")
        os.system(f"chmod -R u+w '{p}'")      # unpacked Bruker folders can be read-only
        shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
        if p.lower().endswith(".wiff") and os.path.exists(p + ".scan"): os.remove(p + ".scan")
PYEOF

# Bruker timsTOF runs: read the acquisition mode from analysis.tdf (Frames.MsMsType: 8 = ddaPASEF,
# 9 = diaPASEF). A .d without analysis.tdf/.baf holds no data (e.g. a 20 kB archive in the
# repository); DIA runs cannot be searched by this DDA workflow. Both are removed and listed in
# bruker_removed.tsv (reported with the other excluded runs); an all-DIA project fails as DIA.
python3 -I - "$RAWD" "$WORK/$PXD/bruker_removed.tsv" <<'PYEOF'
import os, sqlite3, sys, shutil
root, out = sys.argv[1], sys.argv[2]; removed = []; n_dda = n_dia = 0
for d, dirs, files in os.walk(root):
    for x in [x for x in dirs if x.lower().endswith(".d")]:
        dirs.remove(x); p = os.path.join(d, x); tdf = os.path.join(p, "analysis.tdf")
        if os.path.exists(tdf):
            try:
                con = sqlite3.connect(f"file:{tdf}?mode=ro", uri=True)
                modes = {r[0] for r in con.execute("select distinct MsMsType from Frames")}; con.close()
            except Exception as e:
                modes = None
            if modes and 9 in modes and 8 not in modes:
                n_dia += 1; removed.append((x[:-2], "diaPASEF (DIA) run", p)); continue
            n_dda += 1
        elif not os.path.exists(os.path.join(p, "analysis.baf")):
            removed.append((x[:-2], "no data in .d (analysis.tdf missing)", p))
if n_dia and not n_dda:
    print(f"all {n_dia} Bruker runs are diaPASEF"); sys.exit(3)
with open(out, "a") as f:
    for name, why, p in removed:
        print(f"removing Bruker run {name}: {why}")
        os.system(f"chmod -R u+w '{p}'"); shutil.rmtree(p); f.write(f"{name}\t{why}\n")
PYEOF
rc_bruker=$?
(( rc_bruker == 3 )) && fail "DIA project (all Bruker runs are diaPASEF); not processable with the DDA workflow"
touch "$WORK/$PXD/bruker_removed.tsv"

# valid mzML = complete (closing tag), at least one spectrum and at least one MS2 spectrum; a
# conversion that breaks off early can leave a ~1 kB header-only stub, and a run without MS2
# scans is also rejected by MSFragger ("Scans = 0" / corrupted files)
valid_mzml() {
    tail -c 200 "$1" 2>/dev/null | grep -q "</indexedmzML>" &&
        grep -m1 -qE '<spectrumList count="[1-9]' "$1" &&
        grep -m1 -qE 'accession="MS:1000511" value="2"' "$1"
}
export -f valid_mzml

convert_all() {
    # Thermo .raw -> mzML (ThermoRawFileParser, peak-picked, indexed)
    find "$RAWD" -iname "*.raw" -type f | xargs -r -P $(( CPUS / 2 > 1 ? CPUS / 2 : 1 )) -I{} \
        bash -c 'o="$2/$(basename "${1%.*}").mzML"; valid_mzml "$o" || "$0" -i="$1" -o="$2" -f=2 >/dev/null 2>&1' \
        "$TRFP" {} "$MZ"

    # SCIEX .wiff -> mzML (ProteoWizard msconvert under wine, in the pwiz container)
    if find "$RAWD" -iname "*.wiff" | grep -q .; then
        find "$RAWD" -iname "*.wiff" | xargs -r -P 4 -I{} bash -c '
            d=$(dirname "$1"); f=$(basename "$1"); o="$3/${f%.wiff}.mzML"
            valid_mzml "$o" && exit 0
            apptainer exec --cleanenv --writable-tmpfs -B "$d":/in -B "$3":/out --pwd /in "$2" \
                mywine msconvert "$f" --mzML --zlib -o /out --filter "peakPicking vendor msLevel=1-" >/dev/null 2>&1' \
            _ {} "$SIF" "$MZ"
    fi

    # Clean mzML names: msconvert names multi-sample SCIEX output "<wiff>-<sample name>.mzML", and
    # sample names can contain spaces, which break MSBooster's pin/mzML matching. Use the .wiff stem
    # for those, and replace any remaining spaces with underscores.
    for f in "$MZ"/*.mzML; do
        [[ -e $f ]] || continue
        n=$(basename "$f" .mzML); new=$n
        stem=${n%%-*}
        [[ $n == *-* ]] && find "$RAWD" -name "$stem.wiff" | grep -q . && new=$stem
        new=${new// /_}
        [[ $new != "$n" && ! -e $MZ/$new.mzML ]] && mv "$f" "$MZ/$new.mzML" && echo "renamed: '$n' -> '$new'"
    done
}

# convert; any invalid mzML (stub / incomplete / no spectra) is deleted and converted once more
convert_all
n_retry=0
for f in "$MZ"/*.mzML; do
    [[ -e $f ]] && ! valid_mzml "$f" && { echo "invalid, reconverting: $(basename "$f")"; rm -f "$f"; n_retry=$((n_retry + 1)); }
done
(( n_retry > 0 )) && convert_all

# still invalid after the retry -> corrupt raw file: excluded, if at most 2 runs or 20% of the project's runs
# (listed in excluded_runs.txt); every other raw file must have produced a valid input
: > "$RES/excluded_runs.txt"
while IFS= read -r rel; do                              # archives corrupt in the repository
    [[ -n $rel ]] && echo "$(basename "${rel%.*}")	archive corrupt in repository (bad CRC)" >> "$RES/excluded_runs.txt"
done < "$SRC_BAD"
n_src_bad=$(grep -c . "$SRC_BAD")
cat "$WORK/$PXD/bruker_removed.tsv" >> "$RES/excluded_runs.txt"   # Bruker runs without data / DIA
n_nodata=$(grep -c "no data in .d" "$WORK/$PXD/bruker_removed.tsv")
n_dia=$(grep -c "diaPASEF" "$WORK/$PXD/bruker_removed.tsv")         # excluded, but not "corrupt"
for f in "$MZ"/*.mzML; do
    [[ -e $f ]] && ! valid_mzml "$f" && { echo "$(basename "$f" .mzML)	invalid mzML after reconversion" >> "$RES/excluded_runs.txt"; rm -f "$f"; }
done
while IFS= read -r r; do                                # Thermo raw files with no mzML at all
    s=$(basename "${r%.*}"); [[ -e $MZ/$s.mzML ]] || grep -q "^$s	" "$RES/excluded_runs.txt" ||
        echo "$s	conversion failed" >> "$RES/excluded_runs.txt"
done < <(find "$RAWD" -iname "*.raw" -type f)
mapfile -t INPUTS < <( { find "$MZ" -name "*.mzML"; find "$RAWD" -type d -iname "*.d" -prune; } | sort )
n_raw=$(find "$RAWD" \( -iname "*.raw" -type f \) -o -iname "*.wiff" -o \( -type d -iname "*.d" -prune \) | wc -l)
n_raw=$((n_raw + n_src_bad + n_nodata))                 # repository-corrupt / empty runs have no raw on disk
n_excl=$(wc -l < "$RES/excluded_runs.txt")
echo "raw inputs: $n_raw, FragPipe inputs: ${#INPUTS[@]}, excluded (corrupt): $n_excl"
(( n_excl > 0 )) && sed 's/^/  excluded: /' "$RES/excluded_runs.txt"
n_corrupt=$((n_excl - n_dia))
(( ${#INPUTS[@]} > 0 && ${#INPUTS[@]} + n_corrupt >= n_raw )) || fail "conversion incomplete (${#INPUTS[@]}/$n_raw)"
(( n_corrupt <= 2 || n_corrupt * 5 <= n_raw )) || fail "too many corrupt runs ($n_corrupt of $n_raw; see excluded_runs.txt)"
(( n_excl > 0 )) || rm -f "$RES/excluded_runs.txt"

# ---------------------------------------------------------------- manifest: one experiment per run
# (bait/control conditions are assigned later for ProxLabToolkit; FragPipe LFQ does not need them)
for f in "${INPUTS[@]}"; do
    exp=$(basename "$f" | sed -E 's/\.(mzML|d)$//I; s/[^A-Za-z0-9]+/_/g; s/^_+|_+$//g')
    printf "%s\t%s\t\tDDA\n" "$f" "$exp"
done > "$RES/manifest.fp-manifest"
dups=$(cut -f2 "$RES/manifest.fp-manifest" | sort | uniq -d | head -3)
[[ -z $dups ]] || fail "duplicate experiment names: $dups"

# ---------------------------------------------------------------- workflow: stock LFQ-MBR + per-instrument tolerances
WF=$RES/LFQ-MBR_$PXD.workflow
cp "$FRAGPIPE_HOME/workflows/LFQ-MBR.workflow" "$WF"
setp() { grep -q "^$1=" "$WF" && sed -i "s#^$1=.*#$1=$2#" "$WF" || echo "$1=$2" >> "$WF"; }
setp database.db-path "$DB"
setp database.decoy-tag rev_
# Thermo: decide ion-trap vs Orbitrap MS2 from scan filters of up to 3 runs
n_it=0; n_ft=0
for f in $(printf "%s\n" "${INPUTS[@]}" | grep "\.mzML$" | head -3); do
    n_it=$((n_it + $(grep -c "ITMS[^\"]* ms2 " "$f"))); n_ft=$((n_ft + $(grep -c "FTMS[^\"]* ms2 " "$f")))
done
if (( n_it > n_ft )); then
    MODE="ion-trap MS2"
    setp msfragger.fragment_mass_tolerance 0.6; setp msfragger.fragment_mass_units 0
    setp msfragger.deisotope 0;                 setp msbooster.predict-spectra false
    # mass calibration needs all spectra in memory and gains nothing at 0.6 Da: it caused
    # MSFragger "Not enough memory" on ion-trap projects
    setp msfragger.calibrate_mass 0
elif find "$RAWD" -iname "*.wiff" | grep -q .; then
    MODE="SCIEX TOF"
    setp msfragger.precursor_mass_lower -50; setp msfragger.precursor_mass_upper 50
    setp msfragger.fragment_mass_tolerance 50
else
    MODE="high-res MS2 (Orbitrap/timsTOF), stock 20/20 ppm"
fi
# per-project overrides: sbatch --export=ALL,FP_PARAMS="ionquant.mbr=0;msfragger.calibrate_mass=0"
for kv in ${FP_PARAMS:+${FP_PARAMS//;/ }}; do setp "${kv%%=*}" "${kv#*=}"; MODE="$MODE, $kv"; done
grep -q "^database.db-path=$DB$" "$WF" || fail "database not set in workflow"
echo "mode: $MODE (ITMS ms2=$n_it, FTMS ms2=$n_ft); runs=${#INPUTS[@]} threads=$CPUS ram=${RAM}G"

# ---------------------------------------------------------------- FragPipe
status RUNNING "FragPipe ($MODE, ${#INPUTS[@]} runs)"
# FragPipe instances share ~/.config/FragPipe and collide if they start together: serialize startup
exec 9>"$WORK/.fragpipe_start.lock"; flock 9
"$FRAGPIPE_HOME/bin/fragpipe" --headless --workflow "$WF" --manifest "$RES/manifest.fp-manifest" \
    --workdir "$RES" --threads "$CPUS" --ram "$RAM" --config-tools-folder "$FRAGPIPE_HOME/tools/" 9>&- &
FP_PID=$!
sleep 120; flock -u 9; exec 9>&-
wait $FP_PID; rc=$?

# ---------------------------------------------------------------- verify
nprot=$(( $(wc -l < "$RES/combined_protein.tsv" 2>/dev/null || echo 1) - 1 ))
nerr=$(cat "$RES"/log_*.txt 2>/dev/null | grep -cE "exit code: [1-9]|exit code: -")
echo "FragPipe rc=$rc, proteins=$nprot, failed steps=$nerr"
(( rc == 0 && nprot > 0 && nerr == 0 )) || fail "FragPipe rc=$rc proteins=$nprot failed_steps=$nerr (raw kept for debugging)"

# ---------------------------------------------------------------- clean up
status RUNNING "cleanup"
cp "$WORK/$PXD/filelist.tsv" "$RES/raw_filelist.tsv"          # names/sizes/URLs to re-download if ever needed
find "$RES" -type f \( -name "*.pepXML" -o -name "*.pin" -o -name "*.mzBIN*" -o -name "*.ms1bin" \) -delete
find "$RES" -type f \( -name "interact-*.pep.xml" -o -name "msstats*.csv" -o -name "combined_ion.tsv" \) -exec gzip -f {} \;
chmod -R u+w "$WORK/$PXD" 2>/dev/null                         # unzipped Bruker folders can be read-only
rm -rf "$RES/.fphome" "$WORK/$PXD"                            # raw + mzML + MSFragger caches
rm -f "$WORK/.reserve/$PXD.gb"                                 # free the disk reservation
status DONE "$nprot proteins, ${#INPUTS[@]} runs$( (( n_excl > 0 )) && echo " ($n_excl excluded, see excluded_runs.txt)"), $MODE, results $(du -sh "$RES" | cut -f1)"
