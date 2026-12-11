#!/usr/bin/env python3
"""Summarize protein counts from FragPipe combined_protein.tsv for each ProxLabelTest dataset.

Writes to Results/ProxLabelTest/FragPipe/:
  protein_count_summary.tsv  one row per dataset
  protein_count_per_run.tsv  one row per run (human proteins with MaxLFQ > 0)
Datasets without combined_protein.tsv yet are listed as "running".
Re-run after the remaining FragPipe jobs finish to fill them in.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import pandas as pd

RES = _HPA_ROOT + "/Results/ProxLabelTest/FragPipe"
INFO = {  # labeling method, instrument
    "PXD015530_MSV000084359": ("BioID", "Orbitrap Elite (CID, ion-trap MS2)"),
    "PXD015531_MSV000084360": ("BioID", "Orbitrap Elite (CID, ion-trap MS2)"),
    "PXD030970": ("BioID", "Q Exactive HF"),
    "PXD036769_MSV000090338": ("BioID2", "TripleTOF 6600"),
    "PXD048043_MSV000093705": ("APEX2 / miniTurbo", "Orbitrap Exploris 480"),
    "PXD067868": ("miniTurbo", "Orbitrap Eclipse (HCD, ion-trap MS2)"),
    "PXD070586": ("miniTurbo", "Q Exactive HF-X"),
}
SUFFIX = " MaxLFQ Intensity"

summary, per_run = [], []
for ds, (method, instrument) in INFO.items():
    ann = pd.read_csv(f"{RES}/{ds}/sample_annotation.tsv", sep="\t")
    row = dict(dataset=ds, labeling=method, instrument=instrument, runs=len(ann),
               conditions=ann.condition.nunique())
    f = f"{RES}/{ds}/combined_protein.tsv"
    if not os.path.exists(f):
        summary.append({**row, "status": "running"})
        continue
    d = pd.read_csv(f, sep="\t", low_memory=False)
    human = d["Entry Name"].str.endswith("_HUMAN")
    cols = [c for c in d.columns if c.endswith(SUFFIX)]
    quant = d.loc[human, cols] > 0
    n_run = quant.sum()
    summary.append({**row, "status": "done",
                    "proteins_identified": len(d),
                    "human_identified": int(human.sum()),
                    "human_quantified_MaxLFQ": int(quant.any(axis=1).sum()),
                    "per_run_median": int(n_run.median()),
                    "per_run_min": int(n_run.min()),
                    "per_run_max": int(n_run.max()),
                    "min_run": n_run.idxmin().removesuffix(SUFFIX)})
    # per-run table, joined to condition / bait / control flag
    ann["sample"] = ann.condition + "_" + ann.bioreplicate.astype(str)
    runs = pd.DataFrame({"sample": [c.removesuffix(SUFFIX) for c in cols],
                         "human_proteins_quantified": n_run.values})
    runs = runs.merge(ann[["sample", "condition", "bioreplicate", "bait", "method",
                           "sample_type", "raw_file"]], on="sample", how="left")
    runs.insert(0, "dataset", ds)
    per_run.append(runs)

summary = pd.DataFrame(summary)
counts = [c for c in summary.columns if c.startswith(("proteins_", "human_", "per_run_"))]
summary[counts] = summary[counts].astype("Int64")   # keep integers despite empty "running" rows
summary.to_csv(f"{RES}/protein_count_summary.tsv", sep="\t", index=False)
if per_run:
    pd.concat(per_run).to_csv(f"{RES}/protein_count_per_run.tsv", sep="\t", index=False)
print(summary.drop(columns=["instrument"]).to_string(index=False))
