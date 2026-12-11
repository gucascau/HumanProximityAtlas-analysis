#!/bin/bash
# Fetch the authors' small metadata files (SDRF, experimental design, README) of finished
# PLStream projects into Results/PLStream/<PXD>/metadata/, for bait/control annotation.
# One request at a time, with pauses (MassIVE rate-limits with HTTP 429).
R=${HPA_ROOT:-$PWD}/Results/PLStream
for f in "$R"/PXD*/raw_filelist.tsv; do
    d=$(dirname "$f"); [[ $(cut -f1 "$d/STATUS") == DONE ]] || continue; mkdir -p "$d/metadata"
    awk -F'\t' '$2 < 5000000 && tolower($1) ~ /sdrf|design|readme|sample.?(info|annot|list|table)|annotation|experiment/ \
                && tolower($1) !~ /evidence|proteingroups|peptides|msms|sites|summary\.txt|parameters|mqpar/ {print $1"\t"$3}' "$f" |
    while IFS=$'\t' read -r rel url; do
        out=$d/metadata/$(basename "$rel"); [[ -s $out ]] && continue
        u=$url; [[ $u == ftp://ftp.pride.ebi.ac.uk/* ]] && u=${u/ftp:/https:}
        for try in 1 2 3; do
            code=$(curl -sS -m 120 -o "$out" -w '%{http_code}' "$u" 2>/dev/null)
            [[ $code == 200 ]] && break; rm -f "$out"; sleep $(( try * 60 ))
        done
        [[ $u == *massive.ucsd.edu* ]] && sleep 3
    done
done
for d in "$R"/PXD*/metadata; do n=$(ls "$d" | wc -l); (( n > 0 )) && echo "$(basename "$(dirname "$d")")	$(ls "$d" | tr '\n' ' ')"; done > "$R/metadata_files.txt"
echo "projects with metadata: $(wc -l < "$R/metadata_files.txt"), with SDRF: $(grep -ci sdrf "$R/metadata_files.txt")"
