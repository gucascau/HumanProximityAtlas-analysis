#!/usr/bin/env python3
"""Build FragPipe manifests for the ProxLabelTest datasets.

For each dataset this writes, under Results/ProxLabelTest/FragPipe/<dataset>/:
  manifest.fp-manifest   FragPipe manifest: <mzML path> <experiment> <bioreplicate> DDA
  sample_annotation.tsv  per-run condition / bait / labeling method / control flag

Condition (FragPipe "experiment") = <bait>_<labeling method>[_<protocol>], taken from
the authors' sample tables where available, otherwise from the raw file names.
Manifest paths point to mzML files in <dataset>/mzML/ (made by convert_to_mzML.sh).

Usage: python make_manifests.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import re
from pathlib import Path

import pandas as pd

DATA = Path(_HPA_ROOT + "/Datasets/ProxLabelTest")
OUT = Path(_HPA_ROOT + "/Results/ProxLabelTest/FragPipe")


# Raw files that cannot be read (Thermo API: "RAW file is likely corrupted"); the local size
# matches MassIVE, so they are corrupt at the source.
EXCLUDE = {
    "32970_5902_GFP_BirAFLAG_August2016_Go_RIPA_26082016.raw",
    "37811_8004_VAPA_BirAFLAG_Go_RIPA_24052017_BR1.raw",
}


def clean(s):
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9]+", "_", str(s))).strip("_")


def read_table(path, key):
    """Read an author xlsx table whose header row is the first row containing `key`."""
    raw = pd.read_excel(path, header=None)
    hdr = raw.index[raw.apply(lambda r: r.astype(str).str.strip().eq(key).any(), axis=1)][0]
    tbl = raw.iloc[hdr + 1:].copy()
    tbl.columns = [str(c).strip() for c in raw.iloc[hdr]]
    return tbl.dropna(how="all")


# ---------------------------------------------------------------- per-dataset parsers
# Each returns rows: dict(file, bait, method, protocol, sample_type)

def gingras(ds, table, method):
    """Gingras-lab MassIVE sets: raw = <run#>_<SampleID>_<name>.raw; table keyed on Sample ID."""
    tbl = read_table(DATA / ds / "other" / table, "Bait Name")
    info = {str(int(r["Sample ID"])): r for _, r in tbl.iterrows() if pd.notna(r["Sample ID"])}
    rows = []
    for f in sorted((DATA / ds / "raw" / "RAW").glob("*.raw")):
        sid = f.name.split("_")[1]
        r = info.get(sid)
        if r is None:
            print(f"  [{ds}] WARNING: sample {sid} not in {table}: {f.name}")
            continue
        bait = str(r["Bait Name"]).split(" (")[0]
        ctrl = str(r["Control/test sample"]).strip().upper() == "C"
        tag = str(r["Bait Name"]).partition(" (")[2]       # e.g. "C-BirA-FLAG)" or "C-Flag)"
        rows.append(dict(file=f, bait=bait, method=method if "BirA" in tag else "none", protocol="",
                         sample_type="control" if ctrl else "bait"))
    return rows


def aprosoff():
    ds = "PXD036769_MSV000090338"
    tbl = read_table(DATA / ds / "other" / "Aprosoff_MassIVE_Table_1.xlsx", "Bait Name")
    info = {str(int(r["Sample ID"])): r for _, r in tbl.iterrows() if pd.notna(r["Sample ID"])}
    rows = []
    for f in sorted((DATA / ds / "raw" / "RAW").glob("*.wiff")):
        sid = f.name.split("_")[1]
        r = info.get(sid)
        if r is None:
            print(f"  [{ds}] WARNING: sample {sid} not in table: {f.name}")
            continue
        bait = str(r["Bait Name"]).split(" (")[0]
        ctrl = not bait.startswith("SLX4")
        rows.append(dict(file=f, bait=bait, method="BioID2" if "untrans" not in bait else "none",
                         protocol="", sample_type="control" if ctrl else "bait"))
    return rows


def schreiber():
    ds = "PXD048043_MSV000093705"
    tbl = read_table(DATA / ds / "other" / "Table I.xlsx", "Sample Name")
    info = {str(int(r["Sample ID"])): r for _, r in tbl.iterrows() if pd.notna(r["Sample ID"])}
    rows = []
    for f in sorted((DATA / ds / "raw" / "RAW").glob("*.raw")):
        sid = f.name.split("_")[0]
        r = info.get(sid)
        if r is None:
            print(f"  [{ds}] WARNING: sample {sid} not in table: {f.name}")
            continue
        gene = str(r["Bait Gene Name"])
        if "APEX" in f.name:
            method = "APEX2"
        elif "mT" in f.name:
            method = "miniTurbo"
        else:
            method = "unknown"
        bait = "Parental" if gene.startswith("Parental") else gene.split(" (")[0]
        m = re.search(r"_(S10|M10|M20|M40)_", f.name)
        protocol = m.group(1) if m else "Std"
        rows.append(dict(file=f, bait=bait, method=method, protocol=protocol,
                         sample_type="control" if bait in ("Parental", "GFP") else "bait"))
    return rows


def pxd030970():
    ds = "PXD030970"
    rows = []
    for f in sorted((DATA / ds).glob("*.raw")):
        bait = re.sub(r"_R\d+$", "", f.stem)              # BirA / BirA-SMN / BirA-SMN-Y109C
        bait = "BirA_only" if bait == "BirA" else bait.replace("BirA-", "")
        rows.append(dict(file=f, bait=bait, method="BioID", protocol="",
                         sample_type="control" if bait == "BirA_only" else "bait"))
    return rows


def pxd067868():
    ds = "PXD067868"
    names = {"NLS-mT": ("NLS", "control"), "mT-hSOX10": ("Nterm_SOX10", "bait"),
             "hSOX10-mT": ("SOX10_Cterm", "bait")}
    rows = []
    for f in sorted((DATA / ds).glob("*.raw")):
        if "PostBlank" in f.name:                          # wash blanks: not samples
            continue
        key = re.search(r"A375_(.+?)-2hB", f.name).group(1)
        bait, st = names[key]
        rows.append(dict(file=f, bait=bait, method="miniTurbo", protocol="2hBiotin", sample_type=st))
    return rows


def pxd070586():
    ds = "PXD070586"
    names = {"GFP_MT_NLS": ("GFP_NLS", "control"), "MTGFP": ("GFP", "control"),
             "GPATCH4MT": ("GPATCH4", "bait"), "GPATCH4MT_N140": ("GPATCH4_N140", "bait"),
             "RPL10MT": ("RPL10A", "bait"), "RPL3MT": ("RPL3", "bait"),
             "RPL4MT": ("RPL4", "bait"), "RPL4_N266MT": ("RPL4_N266", "bait")}
    rows = []
    for f in sorted((DATA / ds).glob("*.raw")):
        key = re.match(r"\d+_DS_(.+)_R\d+$", f.stem).group(1)
        bait, st = names[key]
        rows.append(dict(file=f, bait=bait, method="miniTurbo", protocol="", sample_type=st))
    return rows


DATASETS = {
    "PXD015530_MSV000084359": lambda: gingras("PXD015530_MSV000084359", "Table_I_ID3535_Sample_Info.xlsx", "BioID"),
    "PXD015531_MSV000084360": lambda: gingras("PXD015531_MSV000084360", "Table_I_ID3582_Sample_Info.xlsx", "BioID"),
    "PXD036769_MSV000090338": aprosoff,
    "PXD048043_MSV000093705": schreiber,
    "PXD030970": pxd030970,
    "PXD067868": pxd067868,
    "PXD070586": pxd070586,
}


def main():
    for ds, parse in DATASETS.items():
        rows = [r for r in parse() if Path(r["file"]).name not in EXCLUDE]
        df = pd.DataFrame(rows)
        df["condition"] = [
            clean("_".join(x for x in (b, m if m not in ("none", "unknown") else "", p) if x))
            for b, m, p in zip(df.bait, df.method, df.protocol)]
        # bioreplicate = 1..n within condition, in raw-file (acquisition) order
        df["bioreplicate"] = df.groupby("condition").cumcount() + 1
        df["mzML"] = [str(DATA / ds / "mzML" / (Path(f).stem + ".mzML")) for f in df.file]
        df["data_type"] = "DDA"

        out = OUT / ds
        out.mkdir(parents=True, exist_ok=True)
        df[["mzML", "condition", "bioreplicate", "data_type"]].to_csv(
            out / "manifest.fp-manifest", sep="\t", header=False, index=False)
        df.rename(columns={"file": "raw_file"})[
            ["raw_file", "mzML", "condition", "bioreplicate", "bait", "method", "protocol",
             "sample_type", "data_type"]].to_csv(out / "sample_annotation.tsv", sep="\t", index=False)
        print(f"{ds}: {len(df)} runs, {df.condition.nunique()} conditions "
              f"({(df.sample_type == 'control').sum()} control runs) -> {out}")


if __name__ == "__main__":
    main()
