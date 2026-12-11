#!/bin/bash
#SBATCH --job-name=PL_download
#SBATCH --partition=general
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=21-00:00:00
#SBATCH --output=Results/PLStream/logs/download_%x_%A_%a.log

# Download the raw files of one project (row $SLURM_ARRAY_TASK_ID of the project list) into
# Datasets/PLStream/<PXD>/raw/, keeping total PLStream disk use under the budget.
# PRIDE: file list from the PRIDE API, files over FTP (faster than HTTPS from this cluster).
# MassIVE: file list from the GNPS2 dataset cache (MassIVE FTP is blocked), files over HTTPS,
#          few connections + back-off because MassIVE rate-limits (HTTP 429).
# Usage: sbatch --array=1-N%K 1_reprocessing/public_projects/download_project.sh <project_list.tsv>
set -u
LIST=$1
ROW=$(awk -F'\t' -v n=$((SLURM_ARRAY_TASK_ID + 1)) 'NR==n' "$LIST")
PXD=$(cut -f1 <<<"$ROW"); REPO=$(cut -f2 <<<"$ROW"); MSV=$(cut -f3 <<<"$ROW"); RAW_GB=$(cut -f6 <<<"$ROW")

WORK=${HPA_ROOT:-$PWD}/Datasets/PLStream
BUDGET_GB=8000          # hard storage cap for everything in $WORK
FACTOR=1.75             # peak footprint per project = raw + mzML (~0.6x) + FragPipe intermediates
OUT=$WORK/$PXD/raw
mkdir -p "$OUT" "$WORK/.reserve"
echo "[$(date)] $PXD ($REPO $MSV), ~${RAW_GB} GB raw"

# ---- reserve disk: wait until this project fits in the budget (reservations are freed at cleanup)
NEED=$(awk -v g="$RAW_GB" -v f=$FACTOR 'BEGIN{printf "%d", g*f+1}')
RES=$WORK/.reserve/$PXD.gb
while true; do
    ok=$( {
        flock 9
        used=$(cat "$WORK"/.reserve/*.gb 2>/dev/null | awk '{s+=$1} END{print s+0}')
        if [[ -f $RES ]]; then echo yes
        elif (( used + NEED <= BUDGET_GB )); then echo "$NEED" > "$RES"; echo yes
        else echo "$used"; fi
    } 9>"$WORK/.reserve/.lock" )
    [[ $ok == yes ]] && break
    echo "[$(date)] waiting for disk budget: $ok GB reserved, need $NEED of $BUDGET_GB GB"; sleep 1800
done
echo "[$(date)] reserved $NEED GB"

# ---- file list: <relative path> <size bytes> <url> <required: 1 = raw file, 0 = optional metadata>
# Optional metadata = small SDRF/README/design/tables only; never processed results (mzTab etc.),
# whose listed paths are sometimes missing on the server.
FILES=$WORK/$PXD/filelist.tsv
if [[ $REPO == PRIDE ]]; then
    curl -s -m 600 "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/$PXD/files/all" | python3 -I -c '
import json, re, sys
meta = re.compile(r"sdrf|design|readme|\.(txt|tsv|csv|xlsx?|docx?|pdf)$", re.I)
for f in json.load(sys.stdin):
    raw = f.get("fileCategory", {}).get("value", "") == "RAW"
    if not raw and not (f.get("fileSizeBytes", 0) < 100e6 and meta.search(f["fileName"])):
        continue
    url = [l["value"] for l in f["publicFileLocations"] if l["value"].startswith("ftp://")][0]
    print(f["fileName"], f["fileSizeBytes"], url, int(raw), sep="\t")' > "$FILES"
else
    curl -s -m 600 "https://datasetcache.gnps2.org/datasette/database/filename.csv?_stream=on&dataset__exact=$MSV" |
    python3 -I -c '
import csv, re, sys, urllib.parse
msv = sys.argv[1]
raw = re.compile(r"(\.raw|\.wiff|\.wiff\.scan|\.d\.zip|\.d\.tar(\.gz)?)$|\.d/", re.I)
for r in csv.DictReader(sys.stdin):
    p = r["filepath"]
    small = int(r["size"] or 0) < 100e6 and p.split("/")[0] in ("metadata", "other", "methods", "sequence")
    if not (raw.search(p) or small):
        continue
    rel = p.split("/", 1)[1] if p.split("/")[0] in ("raw", "peak", "ccms_peak") and "/" in p else p
    url = ("https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f." + msv + "/"
           + urllib.parse.quote(p) + "&forceDownload=true")
    print(rel, r["size"], url, int(bool(raw.search(p))), sep="\t")' "$MSV" > "$FILES"
fi
N=$(wc -l < "$FILES")
[[ $N -gt 0 ]] || { echo "ERROR: empty file list for $PXD"; exit 1; }
echo "[$(date)] $N files, $(awk -F'\t' '{s+=$2} END{printf "%.1f", s/1e9}' "$FILES") GB"

# ---- download with resume + size check (no curl --retry: with -C - it can re-append bytes)
# TRANSFER=aspera (sbatch --export=ALL,TRANSFER=aspera): PRIDE files over Aspera (ascp from the
# IBM Aspera Transfer SDK, RSA bypass key; EBI no longer accepts the old DSA key), resuming
# from <file>.partial; falls back to FTP/HTTPS if Aspera makes no progress.
TRANSFER=${TRANSFER:-ftp}
ASPERA=$HOME/.aspera/sdk
fetch_aspera() {
    local rel=$1 size=$2 url=$3 dest=$OUT/$1 stall=0 prev=-1 cur
    local path=${url#ftp://ftp.pride.ebi.ac.uk/}
    while (( stall < 3 )); do
        "$ASPERA/ascp" -k 2 -l 300m -P33001 -i "$ASPERA/aspera_bypass_rsa.pem" \
            "prd_ascp@fasp.ebi.ac.uk:$path" "$(dirname "$dest")/" </dev/null >/dev/null 2>&1
        # (a curl partial <file>.part from an earlier FTP/HTTPS attempt is obsolete once done)
        [[ -f $dest && $(stat -c %s "$dest") == "$size" ]] && { rm -f "$dest.part"; echo "OK   $rel (aspera)"; return 0; }
        cur=$(stat -c %s "$dest.partial" 2>/dev/null || echo 0)
        (( cur > prev )) && stall=0 || stall=$((stall + 1))
        prev=$cur; sleep 30
    done
    rm -f "$dest.partial"; return 1                  # no progress: let fetch() use FTP/HTTPS
}
fetch() {
    local rel=$1 size=$2 url=$3 required=$4 dest=$OUT/$1
    [[ -f $dest && $(stat -c %s "$dest") == "$size" ]] && return 0
    # .d.zip already unpacked and verified by 1_reprocessing/public_projects/process_project.sh (archive itself deleted)
    [[ $dest == *.[dD].[zZ][iI][pP] && -f ${dest%.*}/.unzip_ok ]] && return 0
    # archive found corrupt in the repository itself (bad CRC twice, see 1_reprocessing/public_projects/process_project.sh)
    grep -qxF "$rel" "$OUT/../corrupt_source.txt" 2>/dev/null && { echo "SKIP $rel (corrupt in repository)"; return 0; }
    mkdir -p "$(dirname "$dest")"
    # empty files (Bruker .d lock/journal files): curl writes nothing, so create them locally
    # instead of requesting them over and over (which triggers MassIVE rate limiting)
    [[ $size == 0 ]] && { : > "$dest"; echo "OK   $rel (empty)"; return 0; }
    [[ $TRANSFER == aspera && $url == ftp://ftp.pride.ebi.ac.uk/* ]] && fetch_aspera "$@" && return 0
    # Servers drop long transfers; keep resuming while the file grows. Give up on a raw file only
    # after 10 consecutive attempts without progress. Optional metadata: one attempt only.
    local max_stall=10 stall=0 prev=-1 cur code
    [[ $required == 1 ]] || max_stall=1
    while (( stall < max_stall )); do
        [[ -f $dest.part && $(stat -c %s "$dest.part") -gt $size ]] && rm -f "$dest.part"
        # PRIDE FTP refuses connections beyond a per-host limit: after an attempt without progress,
        # alternate to the PRIDE HTTPS mirror of the same path (separate service, supports ranges)
        local u=$url
        [[ $url == ftp://ftp.pride.ebi.ac.uk/* ]] && (( stall % 2 == 1 )) && u=${url/ftp:/https:}
        local before; before=$(stat -c %s "$dest.part" 2>/dev/null || echo 0)
        code=$(curl -sS -f --connect-timeout 60 --speed-limit 1000 --speed-time 300 -C - \
               -o "$dest.part" -w '%{http_code}' "$u" 2>/dev/null)
        cur=$(stat -c %s "$dest.part" 2>/dev/null || echo 0)
        # Some servers (MassIVE for some files) ignore the resume range and send the whole file
        # (HTTP 200 instead of 206): curl then appends it to the partial file. Start over fresh.
        if (( before > 0 )) && [[ $code == 200 ]]; then
            if (( cur - before == size )); then tail -c "$size" "$dest.part" > "$dest.full" && mv "$dest.full" "$dest.part"
            else rm -f "$dest.part"; prev=-1; continue; fi
            cur=$(stat -c %s "$dest.part")
        fi
        if [[ $cur == "$size" ]]; then
            mv "$dest.part" "$dest"; echo "OK   $rel"; return 0
        fi
        (( cur > prev )) && stall=0 || stall=$((stall + 1))
        prev=$cur
        (( stall < max_stall )) || break
        [[ $code == 429 ]] && sleep $(( (stall + 1) * 120 )) || sleep 30   # MassIVE rate limit: back off
    done
    [[ $required == 1 ]] && { echo "FAIL $rel (partial kept for resume)"; return 1; }
    rm -f "$dest.part"; echo "SKIP $rel (optional metadata)"
}
export -f fetch fetch_aspera; export OUT TRANSFER ASPERA
echo "[$(date)] transfer: $TRANSFER"
# raw files first so metadata never delays them; MassIVE: few connections (rate limit, HTTP 429)
[[ $REPO == PRIDE ]] && PAR=6 || PAR=3
: > "$WORK/$PXD/download_status.txt"
TODO=$WORK/$PXD/todo.tsv
sort -t$'\t' -k4,4r "$FILES" > "$TODO"
# Repeated passes: servers (PRIDE FTP, MassIVE) refuse connections or rate-limit for a while,
# so failed raw files are retried in later passes instead of failing the whole project.
for pass in $(seq 1 20); do
    tr '\t' '\n' < "$TODO" | xargs -d '\n' -n 4 -P $PAR bash -c 'fetch "$@"' _ \
        | tee -a "$WORK/$PXD/download_status.txt" > "$WORK/$PXD/pass.txt"
    grep '^FAIL' "$WORK/$PXD/pass.txt" | sed -E 's/^FAIL ([^ ]+).*/\1/' > "$WORK/$PXD/failed.txt"
    nfail=$(wc -l < "$WORK/$PXD/failed.txt")
    echo "[$(date)] pass $pass: $(grep -c '^OK' "$WORK/$PXD/pass.txt") downloaded, $nfail raw files still missing"
    (( nfail == 0 )) && break
    awk -F'\t' 'NR==FNR{f[$1]; next} ($1 in f)' "$WORK/$PXD/failed.txt" "$FILES" > "$TODO"
    sleep 600
done
rm -f "$TODO" "$WORK/$PXD/pass.txt"
(( nfail == 0 )) || { echo "ERROR: $nfail raw files failed after 20 passes; resubmit to resume"; exit 1; }
touch "$WORK/$PXD/.download_complete"
