#!/usr/bin/env python3
"""Build a PLStream project list (input of submit_projects.sh) from the triage table, using the
real repository file lists rather than the triage estimates.

For each PRIDE / MassIVE project of the chosen tier: list files with the same rules as
download_project.sh, count runs (.raw files, .wiff files, Bruker .d folders or .d archives),
measure raw size, detect the vendor, and exclude projects that cannot be processed:
  - repository not downloadable from the cluster (jPOST, iProX, PanoramaPublic)
  - no vendor raw files (e.g. only mzML/mgf or opaque .zip archives)
  - fewer than 6 runs
Usage: python prepare_project_list.py B   ->  tierB_projects.tsv, tierB_excluded.tsv
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import csv
import io
import json
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

TRIAGE = _HPA_ROOT + "/Datasets/ProxLabelTest/human_PL_triage.tsv"
OUTDIR = _CODE + "/1_reprocessing/public_projects"
RAW = re.compile(r"(\.raw|\.wiff|\.wiff\.scan|\.d\.zip|\.d\.tar(\.gz)?)$|\.d/", re.I)
MIN_RUNS = 6


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(10 * (i + 1))
    return None


def list_files(pxd, repo, msv):
    """[(path, size)] of raw files, same selection as download_project.sh."""
    if repo == "PRIDE":
        txt = get(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}/files/all")
        if txt is None:
            return None
        return [(f["fileName"], f.get("fileSizeBytes", 0)) for f in json.loads(txt)
                if f.get("fileCategory", {}).get("value") == "RAW"]
    txt = get("https://datasetcache.gnps2.org/datasette/database/filename.csv?_stream=on&dataset__exact=" + msv)
    if txt is None:
        return None
    return [(r["filepath"], int(r["size"] or 0)) for r in csv.DictReader(io.StringIO(txt))
            if RAW.search(r["filepath"])]


def describe(row):
    pxd, repo, msv = row.PXD, row.repository, row.MSV if isinstance(row.MSV, str) else ""
    base = dict(PXD=pxd, repository=repo, MSV=msv, labeling=row.labeling, title=row.title)
    if repo not in ("PRIDE", "MassIVE") or (repo == "MassIVE" and not msv):
        return {**base, "exclude": f"{repo}: not downloadable from cluster"}
    files = list_files(pxd, repo, msv)
    if files is None:
        return {**base, "exclude": "file list not retrievable"}
    n_thermo = sum(1 for p, _ in files if p.lower().endswith(".raw"))
    n_sciex = sum(1 for p, _ in files if p.lower().endswith(".wiff"))
    n_bruker = len({re.sub(r"\.d/.*", ".d", p, flags=re.I) for p, _ in files if re.search(r"\.d/", p, re.I)}) \
        + sum(1 for p, _ in files if re.search(r"\.d\.(zip|tar(\.gz)?)$", p, re.I))
    gb = round(sum(s for p, s in files if RAW.search(p)) / 1e9, 1)
    counts = {"thermo": n_thermo, "sciex": n_sciex, "bruker": n_bruker}
    runs = sum(counts.values())
    vendor = "+".join(k for k, v in counts.items() if v) or "none"
    out = {**base, "vendor": vendor, "n_runs": int(runs), "raw_GB": gb}
    if runs == 0:
        other = sorted({p.rsplit(".", 1)[-1].lower() for p, _ in files})[:5]
        return {**out, "exclude": f"no vendor raw files (RAW category: {', '.join(other) or 'empty'})"}
    if runs < MIN_RUNS:
        return {**out, "exclude": f"only {runs} runs"}
    return {**out, "exclude": ""}


def main(tier):
    tri = pd.read_csv(TRIAGE, sep="\t")
    sel = tri[tri.tier == tier]
    with ThreadPoolExecutor(6) as ex:
        res = pd.DataFrame(list(ex.map(describe, sel.itertuples())))
    cols = ["PXD", "repository", "MSV", "vendor", "n_runs", "raw_GB", "labeling", "title"]
    ok = res[res.exclude == ""].sort_values("raw_GB")          # small projects first
    ok = ok.astype({"n_runs": int})
    ok[cols].to_csv(f"{OUTDIR}/tier{tier}_projects.tsv", sep="\t", index=False)
    res[res.exclude != ""].to_csv(f"{OUTDIR}/tier{tier}_excluded.tsv", sep="\t", index=False)
    print(f"tier {tier}: {len(ok)} projects to run, {ok.raw_GB.sum() / 1000:.2f} TB raw, "
          f"{int(ok.n_runs.sum())} runs; {len(res) - len(ok)} excluded")
    print(ok.groupby(["repository", "vendor"]).agg(projects=("PXD", "size"), TB=("raw_GB", lambda x: round(x.sum() / 1000, 2))).to_string())
    print(res[res.exclude != ""].exclude.str.split(":").str[0].str.split("(").str[0].value_counts().to_string())


if __name__ == "__main__":
    main(sys.argv[1])
