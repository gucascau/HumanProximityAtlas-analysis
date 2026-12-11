#!/usr/bin/env python3
"""Prepare ProxLabToolkit inputs and bait-vs-control comparisons for the ProxLabelTest datasets.

Per dataset, writes Results/ProxLabelTest/ProxLabToolkit/<dataset>/inputs/:
  combined_protein.csv     FragPipe combined_protein.tsv as CSV (toolkit reads it with read.csv)
  combined_peptide.tsv     slim copy: Gene + '<sample> Intensity' columns (peptide-support QC)
  msstats/<sample>.csv     FragPipe msstats.csv split per sample (Condition_BioReplicate), so each
                           comparison only reads its own samples (PXD015531's file is 6.7 GB)
and one row per comparison to Results/ProxLabelTest/ProxLabToolkit/comparisons.tsv.

Comparison design: each bait condition (>= 2 replicates) vs control samples of the same dataset
  - only controls expressing the labeling enzyme (BirA-FLAG, GFP-BirA-FLAG, BirA-only, BioID2-eGFP,
    GFP-miniTurbo, GFP-APEX2 ...); FLAG-alone, empty vector, untransfected/parental cells excluded
  - PXD048043: additionally same labeling enzyme (APEX2 / miniTurbo) and protocol
  - more than MAX_CTRL such controls: the MAX_CTRL acquired closest in time to the bait runs
    (date in the raw file name, DDMMYYYY or YYYYMMDD; else the leading acquisition number)
  - max_na = number of control samples (a protein absent from every control but present in all
    bait replicates is kept), following the toolkit's 3-vs-3 convention
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import re
from datetime import date

import pandas as pd

FP = _HPA_ROOT + "/Results/ProxLabelTest/FragPipe"
OUT = _HPA_ROOT + "/Results/ProxLabelTest/ProxLabToolkit"
DATASETS = ["PXD015530_MSV000084359", "PXD015531_MSV000084360", "PXD030970", "PXD036769_MSV000090338",
            "PXD048043_MSV000093705", "PXD067868", "PXD070586"]
NO_LIGASE = re.compile(r"^(FLAG|FLAG_alone|FLAG_Alone_Cterm.*|Empty.*|untrans.*|Parental.*)$", re.I)
MAX_CTRL = 6


def run_time(raw_file):
    """Acquisition time proxy from a raw file name: date (days) if present, else run number."""
    name = os.path.basename(raw_file)
    for tok in re.findall(r"(?<!\d)\d{8}(?!\d)", name):
        for y, m, d in ((tok[:4], tok[4:6], tok[6:]), (tok[4:], tok[2:4], tok[:2])):
            try:
                if 2000 <= int(y) <= 2030:
                    return date(int(y), int(m), int(d)).toordinal()
            except ValueError:
                pass
    lead = re.match(r"\d+", name)
    return float(lead.group(0)) if lead else float("nan")


def pick_controls(ctrl, bait):
    """Ligase-containing controls; the MAX_CTRL closest in acquisition time if more."""
    ctrl = ctrl[~ctrl.condition.str.match(NO_LIGASE)]
    if len(ctrl) <= MAX_CTRL:
        return ctrl
    t_bait = bait.raw_file.map(run_time).mean()
    dist = (ctrl.raw_file.map(run_time) - t_bait).abs()
    return ctrl.loc[dist.sort_values(kind="stable").index[:MAX_CTRL]]


def prepare_inputs(ds, samples):
    inp = f"{OUT}/{ds}/inputs"
    os.makedirs(f"{inp}/msstats", exist_ok=True)
    if not os.path.exists(f"{inp}/combined_protein.csv"):
        pd.read_csv(f"{FP}/{ds}/combined_protein.tsv", sep="\t", low_memory=False) \
          .to_csv(f"{inp}/combined_protein.csv", index=False)
    if not os.path.exists(f"{inp}/combined_peptide.tsv"):
        cols = ["Gene"] + [f"{s} Intensity" for s in samples]
        pd.read_csv(f"{FP}/{ds}/combined_peptide.tsv", sep="\t", usecols=cols, low_memory=False) \
          .to_csv(f"{inp}/combined_peptide.tsv", sep="\t", index=False)
    if not os.path.exists(f"{inp}/msstats/.done"):
        for f in os.listdir(f"{inp}/msstats"):
            os.remove(f"{inp}/msstats/{f}")
        header = {}
        for chunk in pd.read_csv(f"{FP}/{ds}/msstats.csv", chunksize=2_000_000, low_memory=False):
            chunk["_s"] = chunk.Condition.astype(str) + "_" + chunk.BioReplicate.astype(str)
            for s, part in chunk.groupby("_s"):
                path = f"{inp}/msstats/{s}.csv"
                part.drop(columns="_s").to_csv(path, mode="a", index=False, header=s not in header)
                header[s] = True
        open(f"{inp}/msstats/.done", "w").close()


def main():
    rows = []
    for ds in DATASETS:
        ann = pd.read_csv(f"{FP}/{ds}/sample_annotation.tsv", sep="\t")
        ann["sample"] = ann.condition + "_" + ann.bioreplicate.astype(str)
        prepare_inputs(ds, ann["sample"].tolist())
        ann["group"] = (ann.method + "_" + ann.protocol.astype(str)) if ds.startswith("PXD048043") else ds
        for cond, b in ann[ann.sample_type == "bait"].groupby("condition", sort=False):
            g = b.group.iloc[0]
            ctrl = pick_controls(ann[(ann.sample_type == "control") & (ann.group == g)], b)
            if len(b) < 2 or len(ctrl) < 2:
                print(f"skip {ds} {cond}: {len(b)} bait / {len(ctrl)} control samples")
                continue
            rows.append(dict(dataset=ds, name=f"{cond}_vs_controls", group1_name=cond,
                             group1_cols=",".join(b["sample"]), group2_name="Controls",
                             group2_cols=",".join(ctrl["sample"]), n_bait=len(b), n_ctrl=len(ctrl),
                             max_na=len(ctrl), controls=";".join(sorted(ctrl.condition.unique()))))
        print(f"{ds}: inputs ready, {sum(r['dataset'] == ds for r in rows)} comparisons")
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/comparisons.tsv", sep="\t", index=False)
    print(f"total comparisons: {len(df)}")


if __name__ == "__main__":
    main()
