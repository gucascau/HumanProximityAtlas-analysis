#!/usr/bin/env python3
"""Summarize tier A/B proximity-labeling projects: baits, cell types, technologies, samples.

Per project (no raw data downloaded):
  samples     = raw runs (from the project lists)
  technology  = labeling enzyme family + instrument vendor
  cell types  = cell lines / cell types named in title, description, sample protocol, PRIDE sample
                attributes (regex dictionary of common lines)
  baits       = ESTIMATE: human gene symbols (from the search FASTA) found as tokens in raw file
                names or in the title; tokens frequent across many projects (run labels, words that
                happen to be gene symbols) are removed.
Outputs: Results/PLStream/PL_dataset_summary.tsv (per project) and PL_dataset_totals.txt
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import csv
import io
import json
import re
import time
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

SCRIPTS = _CODE + "/1_reprocessing/public_projects"
OUT = _HPA_ROOT + "/Results/PLStream"
FASTA = _HPA_ROOT + "/Datasets/ProxLabelTest/FASTA/human_sp.fasta"

CELLS = {  # display name: regex
    "HEK293 (incl. 293T, Flp-In T-REx)": r"hek[- ]?293|\b293[- ]?t\b|flp-?in|t-?rex|expi293",
    "HeLa": r"\bhela\b", "U2OS": r"\bu-?2 ?os\b", "A549": r"\ba549\b", "HCT116": r"\bhct-?116\b",
    "MCF7": r"\bmcf-?7\b", "MDA-MB-231": r"mda-?mb-?231", "K562": r"\bk-?562\b", "Jurkat": r"\bjurkat\b",
    "HepG2": r"\bhep-?g2\b", "Huh7": r"\bhuh-?7", "SH-SY5Y": r"sh-?sy5y", "RPE-1": r"\brpe-?1\b|hTERT-?RPE",
    "IMR-90": r"imr-?90", "HAP1": r"\bhap-?1\b", "iPSC / iPSC-derived": r"ipsc|induced pluripotent",
    "hESC": r"\bhesc|embryonic stem", "neurons": r"\bneurons?\b", "cardiomyocytes": r"cardiomyocyte",
    "fibroblasts": r"fibroblast", "HUVEC / endothelial": r"huvec|endothelial", "Caco-2": r"caco-?2",
    "THP-1": r"thp-?1", "A375": r"\ba375\b", "U251": r"\bu-?251\b", "U87": r"\bu-?87", "HT-29": r"ht-?29",
    "DLD-1": r"dld-?1", "Calu-3": r"calu-?3", "BEAS-2B": r"beas-?2b", "organoids": r"organoid",
    "LNCaP": r"lncap", "PC-3": r"\bpc-?3\b", "SK-N-SH / SK-N-BE": r"sk-?n-?(sh|be)", "T98G": r"t98g",
    "COS-7 (monkey)": r"cos-?7", "HL-60": r"hl-?60", "MOLM-13": r"molm", "primary T cells": r"\bt[- ]cells?\b|\bt[- ]lymphocyte",
    "platelets": r"platelet", "keratinocytes": r"keratinocyte|hacat", "HTR-8 / trophoblast": r"htr-?8|trophoblast",
    "Ishikawa": r"ishikawa", "SW480/620": r"sw-?4?6?[28]0\b", "MCF10A": r"mcf-?10a", "NIH-3T3 (mouse)": r"3t3",
}
ENZYME = {"BioID": "BioID (BirA*/BioID2)", "TurboID/miniTurbo": "TurboID / miniTurbo", "APEX": "APEX / APEX2",
          "AirID/UltraID/microID": "AirID / UltraID / microID", "other": "other (PUP-IT etc.)",
          "APEX/FlexID/TurboID": "multiple (APEX, FlexID, TurboID)"}


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(8 * (i + 1))
    return ""


def fetch(row):
    pxd, repo, msv = row.PXD, row.repository, row.MSV if isinstance(row.MSV, str) else ""
    text, files = row.title, []
    px = get(f"https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets/{pxd}")
    try:
        d = json.loads(px)
        text += " " + str(d.get("description", "")) + " " + json.dumps(d.get("instruments", ""))
    except ValueError:
        pass
    if repo == "PRIDE":
        try:
            d = json.loads(get(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}") or "{}")
            text += " " + " ".join(str(d.get(k, "")) for k in ("projectDescription", "sampleProcessingProtocol",
                                                              "sampleAttributes", "organismParts"))
            files = [f["fileName"] for f in json.loads(get(
                f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}/files/all") or "[]")
                if f.get("fileCategory", {}).get("value") == "RAW"]
        except (ValueError, KeyError, TypeError):
            pass
    elif msv:
        txt = get("https://datasetcache.gnps2.org/datasette/database/filename.csv?_stream=on&dataset__exact=" + msv)
        paths = [r["filepath"] for r in csv.DictReader(io.StringIO(txt))]
        files = sorted({re.sub(r"(\.d)/.*", r"\1", p, flags=re.I).rsplit("/", 1)[-1] for p in paths
                        if re.search(r"\.(raw|wiff|d\.zip)$|\.d/", p, re.I)})
    return pxd, text, files


def tokens(name):
    stem = re.sub(r"\.(raw|wiff|d|zip|d\.zip)$", "", name, flags=re.I)
    return {t for t in re.split(r"[^A-Za-z0-9]+", stem) if len(t) >= 3 and re.search(r"[A-Za-z]", t)}


CURATED_CELLS = {"PXD036769": ["HEK293 (incl. 293T, Flp-In T-REx)"],    # untrans293 / Flp-In lines
                 "PXD048043": ["HEK293 (incl. 293T, Flp-In T-REx)"]}    # "_293_" in every run name
ALIAS = {"SMN": "SMN1", "SMN-Y109C": "SMN1", "Nterm": "SOX10", "SOX10": "SOX10", "SLX4M1A": "SLX4",
         "HIST1H2BG": "H2BC21", "HIST1H3A": "H3C1", "Pxn": "PXN", "CD3EAP": "POLR1G", "MLLT4": "AFDN",
         "KIAA1429": "VIRMA", "C11orf52": "C11orf52", "TARDBP": "TARDBP"}


def known_baits(pxd, symbols):
    """Bait genes from the curated ProxLabelTest sample annotation (bait runs only)."""
    import glob
    ann = pd.read_csv(glob.glob(f"{_HPA_ROOT}/Results/ProxLabelTest/FragPipe/{pxd}*/sample_annotation.tsv")[0], sep="\t")
    genes = set()
    for b in ann.loc[ann.sample_type == "bait", "bait"].unique():
        g = b.split("_")[0]
        g = ALIAS.get(g, g)
        genes.add(g.upper() if g.upper() in symbols else g)
    return sorted(genes)


def main():
    proj = pd.concat([pd.read_csv(f"{SCRIPTS}/{f}_projects.tsv", sep="\t").assign(tier=t)
                      for f, t in [("ProxLabelTest", "ProxLabelTest"), ("tierA", "A"), ("tierB", "B")]])
    # tier B subset (B1-B5) for each tier B project
    subset = {p: f"B{i}" for i in range(1, 6)
              for p in pd.read_csv(f"{SCRIPTS}/tierB{i}_projects.tsv", sep="\t").PXD}
    proj["subset"] = [subset.get(p, t) for p, t in zip(proj.PXD, proj.tier)]
    symbols = set(re.findall(r"GN=(\S+)", open(FASTA).read()))
    cache = f"{OUT}/.pl_metadata_cache.json"           # repository metadata, fetched once
    try:
        meta = {k: tuple(v) for k, v in json.load(open(cache)).items()}
    except (OSError, ValueError):
        meta = {}
    todo = [r for r in proj.itertuples() if r.PXD not in meta]
    with ThreadPoolExecutor(6) as ex:
        meta.update({p: (t, f) for p, t, f in ex.map(fetch, todo)})
    json.dump(meta, open(cache, "w"))

    # gene-symbol tokens per project (file names + title); drop tokens common across projects
    cand = {}
    for p, (text, files) in meta.items():
        ftok = set().union(*(tokens(f) for f in files)) if files else set()
        ttok = set(re.findall(r"\b[A-Z][A-Z0-9]{2,}\b", proj.set_index("PXD").loc[p, "title"]))
        cand[p] = {t.upper() for t in ftok | ttok if t.upper() in symbols}
    freq = Counter(g for s in cand.values() for g in s)
    common = {g for g, n in freq.items() if n > 0.08 * len(cand)}       # e.g. run labels that are symbols

    rows = []
    for r in proj.itertuples():
        text, files = meta[r.PXD]
        low = text.lower()
        cells = [k for k, pat in CELLS.items() if re.search(pat, low)]
        if r.PXD in CURATED_CELLS:                          # known from the processed raw files
            cells = CURATED_CELLS[r.PXD]
        baits = sorted(cand[r.PXD] - common)
        if r.tier == "ProxLabelTest":                       # curated baits from the authors' sample tables
            baits = known_baits(r.PXD, symbols)
        rows.append(dict(PXD=r.PXD, tier=r.tier, subset=r.subset, repository=r.repository, technology=ENZYME.get(r.labeling, r.labeling),
                         vendor=r.vendor, samples=int(r.n_runs), raw_GB=r.raw_GB,
                         cell_types="; ".join(cells) or "not stated", n_bait_candidates=len(baits),
                         bait_candidates=", ".join(baits), title=r.title))
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/PL_dataset_summary.tsv", sep="\t", index=False)

    lines = []
    for scope, sub in [("ProxLabelTest", df[df.tier == "ProxLabelTest"]), ("Tier A", df[df.tier == "A"]),
                       ("Tier B", df[df.tier == "B"]), ("Tier A + B", df[df.tier.isin(["A", "B"])]),
                       ("ALL (ProxLabelTest + A + B)", df)]:
        genes = set(g for s in sub.bait_candidates for g in s.split(", ") if g)
        cells = Counter(c for s in sub.cell_types for c in s.split("; "))
        lines += [f"== {scope}: {len(sub)} projects",
                  f"samples (raw runs): {sub.samples.sum()}   raw data: {sub.raw_GB.sum() / 1000:.2f} TB",
                  f"bait proteins (estimated unique human genes): {len(genes)}",
                  f"cell types named: {len([c for c in cells if c != 'not stated'])} "
                  f"(projects with none stated: {cells.get('not stated', 0)})",
                  "  top cell types: " + ", ".join(f"{c} ({n})" for c, n in cells.most_common(12) if c != "not stated"),
                  "technologies: " + ", ".join(f"{k} ({v})" for k, v in sub.technology.value_counts().items()),
                  "instruments: " + ", ".join(f"{k} ({v})" for k, v in sub.vendor.value_counts().items()), ""]
    open(f"{OUT}/PL_dataset_totals.txt", "w").write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
