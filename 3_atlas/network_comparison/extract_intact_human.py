#!/usr/bin/env python3
"""Stream IntAct MITAB 2.7 (intact.zip/intact.txt, ~11 GB) and keep human-human, non-negative
interactions as gene-symbol pairs: geneA, geneB, detection method, interaction type, PubMed IDs.
Output: Datasets/PublishedNetwork/processed/intact_human.tsv.gz
Usage: unzip -p intact.zip intact.txt | python3 extract_intact_human.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import gzip
import re
import sys

OUT = _HPA_ROOT + "/Datasets/PublishedNetwork/processed/intact_human.tsv.gz"
gene = re.compile(r"uniprotkb:([^|(]+)\(gene name\)")
term = re.compile(r'\(([^)]*)\)\s*$')


def name(field):
    m = gene.search(field)
    return m.group(1) if m else ""


def label(field):
    return ";".join(sorted({term.search(x).group(1) for x in field.split("|") if term.search(x)}))


n_in = n_out = 0
with gzip.open(OUT, "wt") as out:
    out.write("geneA\tgeneB\tmethod\ttype\tpmid\n")
    for line in sys.stdin:
        n_in += 1
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 36 or not f[9].startswith("taxid:9606") or not f[10].startswith("taxid:9606") or f[35] == "true":
            continue
        a, b = name(f[4]), name(f[5])
        if not a or not b:
            continue
        pm = ";".join(sorted(set(re.findall(r"pubmed:(\d+)", f[8]))))
        out.write(f"{a}\t{b}\t{label(f[6])}\t{label(f[11])}\t{pm}\n")
        n_out += 1
print(f"read {n_in} lines, kept {n_out} human-human interactions", file=sys.stderr)
