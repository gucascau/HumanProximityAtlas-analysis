#!/usr/bin/env python3
"""ProxLabToolkit inputs + bait-vs-best-control comparisons for annotated PLStream projects.

For every 'high'-confidence project in PLStream_annotation_summary.tsv (see annotate_pl_runs.py):
  Results/PLStream/<PXD>/toolkit/inputs/
     combined_protein.csv   FragPipe combined_protein.tsv as CSV (the toolkit reads it with read.csv)
     combined_peptide.tsv   slim copy: Gene + '<run> Intensity' columns (peptide-support QC)
     msstats/<run>.csv      msstats.csv.gz split per run (Condition_BioReplicate == run name)
and one row per bait condition (>= 2 replicates) in Results/PLStream/ProxLabToolkit_comparisons.tsv.

Best controls for each bait (as for ProxLabelTest, generalised):
  1. ligase-containing controls (no-ligase controls - parental, mock, empty, tag-only FLAG - only
     if a project has no ligase control at all)
  2. same labelling-enzyme family as the bait when known for both (BioID/BirA, TurboID/miniTurbo,
     APEX, AirID/UltraID)
  3. most shared context tokens (localisation tag, treatment, cell line, batch)
  4. acquired closest in time to the bait runs (date in the name, else run number)
  at most MAX_CTRL control samples, at least 2; max_na = number of control samples.
Samples quantifying < MIN_FRAC of the project median protein count are left out first.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import csv
import math
import os
import re
from collections import defaultdict

import pandas as pd

B = _HPA_ROOT
R = f"{B}/Results/PLStream"
MAX_CTRL = 6
MIN_FRAC = 0.10   # samples quantifying < 10 % of the project median protein count are left out


def family(enzyme):
    e = enzyme.lower()
    for fam, pat in (("APEX", r"apex"), ("TurboID", r"turbo|tid|tbo|fmt|mtf|flagmt|(^|\+)mt($|\+)"),
                     ("AirID", r"airid|ultraid|microid"), ("BioID", r"bira|bioid|birfl|fb")):
        if re.search(pat, e):
            return fam
    return ""


def alias(run):
    """R-safe sample label used in every toolkit input: read.csv() renames columns that start with
    a digit or contain '-', so 'S_<experiment>' keeps protein, peptide, PSM and MSstats names equal."""
    return "S_" + run


def prepare_inputs(pxd, runs):
    inp = f"{R}/{pxd}/toolkit/inputs"
    done = f"{inp}/.done_v3"
    if os.path.exists(done):
        return
    os.makedirs(f"{inp}/msstats", exist_ok=True)
    ren = lambda c: next((alias(r) + c[len(r):] for r in runs if c.startswith(r + " ")), c)
    pro = pd.read_csv(f"{R}/{pxd}/combined_protein.tsv", sep="\t", low_memory=False)
    pro.rename(columns=ren).to_csv(f"{inp}/combined_protein.csv", index=False)
    cols = pd.read_csv(f"{R}/{pxd}/combined_peptide.tsv", sep="\t", nrows=0).columns
    keep = ["Gene"] + [f"{r} Intensity" for r in runs if f"{r} Intensity" in cols]
    pd.read_csv(f"{R}/{pxd}/combined_peptide.tsv", sep="\t", usecols=keep, low_memory=False) \
      .rename(columns=ren).to_csv(f"{inp}/combined_peptide.tsv", sep="\t", index=False)
    # PSM folders under the alias names (symlinks to FragPipe's <experiment>/psm.tsv)
    os.makedirs(f"{R}/{pxd}/toolkit/psm", exist_ok=True)
    for r in runs:
        link = f"{R}/{pxd}/toolkit/psm/{alias(r)}"
        if not os.path.lexists(link) and os.path.isdir(f"{R}/{pxd}/{r}"):
            os.symlink(f"{R}/{pxd}/{r}", link)
    # MSstats per sample: FragPipe writes Condition = experiment (or its prefix) and BioReplicate =
    # a running number or the experiment suffix; map back to the experiment, then rewrite
    # Condition/BioReplicate so that Condition_BioReplicate == alias (what the toolkit filters on)
    for f in os.listdir(f"{inp}/msstats"):
        os.remove(f"{inp}/msstats/{f}")
    exps = set(runs)
    src = f"{R}/{pxd}/msstats.csv.gz" if os.path.exists(f"{R}/{pxd}/msstats.csv.gz") else f"{R}/{pxd}/msstats.csv"
    header = set()
    for chunk in pd.read_csv(src, chunksize=2_000_000, low_memory=False, dtype={"Condition": str, "BioReplicate": str}):
        cb = chunk.Condition + "_" + chunk.BioReplicate
        chunk["_e"] = chunk.Condition.where(chunk.Condition.isin(exps), cb)
        chunk = chunk[chunk["_e"].isin(exps)]
        for e, part in chunk.groupby("_e"):
            a = alias(e); c, b = a.rsplit("_", 1)
            part = part.drop(columns="_e").assign(Condition=c, BioReplicate=b)
            part.to_csv(f"{inp}/msstats/{a}.csv", mode="a", index=False, header=a not in header)
            header.add(a)
    open(done, "w").close()


def protein_counts(pxd):
    """Proteins with a MaxLFQ intensity per toolkit sample (alias name)."""
    pro = pd.read_csv(f"{R}/{pxd}/toolkit/inputs/combined_protein.csv", low_memory=False)
    return {c[:-len(" MaxLFQ Intensity")]: int((pro[c].fillna(0) > 0).sum())
            for c in pro.columns if c.endswith(" MaxLFQ Intensity")}


def best_controls(bait_rows, ctrl_rows):
    lig = [c for c in ctrl_rows if c["ligase_control"] == "True"]
    pool = lig or ctrl_rows
    fam_b = family(bait_rows[0]["enzyme"])
    ctx_b = set(" ".join(b["context"] for b in bait_rows).split())
    t_b = [b["run_time"] for b in bait_rows if not math.isnan(b["run_time"])]
    t_b = sum(t_b) / len(t_b) if t_b else float("nan")

    def score(c):
        fam_c = family(c["enzyme"])
        fam_ok = 1 if (not fam_b or not fam_c or fam_b == fam_c) else 0
        shared = len(ctx_b & set(c["context"].split()))
        dt = abs(c["run_time"] - t_b) if not (math.isnan(t_b) or math.isnan(c["run_time"])) else 1e9
        return (-fam_ok, -shared, dt, c["run"])

    ranked = sorted(pool, key=score)
    if fam_b and any(family(c["enzyme"]) == fam_b for c in ranked):
        ranked = [c for c in ranked if not family(c["enzyme"]) or family(c["enzyme"]) == fam_b]
    chosen = ranked[:MAX_CTRL]
    why = (("ligase controls" if lig else "no ligase control in project: all controls") +
           (f", {fam_b} family" if fam_b else "") +
           (f", shared context {sorted(ctx_b & set(' '.join(c['context'] for c in chosen).split()))}"
            if ctx_b & set(" ".join(c["context"] for c in chosen).split()) else "") +
           ", closest in acquisition time")
    return chosen, why


def main():
    summ = list(csv.DictReader(open(f"{R}/PLStream_annotation_summary.tsv"), delimiter="\t"))
    rows = []
    for s in summ:
        if s["confidence"] != "high":
            continue
        pxd = s["PXD"]
        ann = list(csv.DictReader(open(f"{R}/{pxd}/toolkit/sample_annotation.tsv"), delimiter="\t"))
        for a in ann:
            a["run_time"] = float(a["run_time"]) if a["run_time"] not in ("", "nan") else float("nan")
        prepare_inputs(pxd, [a["run"] for a in ann])
        n_prot = protein_counts(pxd)
        med = sorted(n_prot.values())[len(n_prot) // 2] if n_prot else 0
        low = [a["run"] for a in ann if n_prot.get(alias(a["run"]), 0) < MIN_FRAC * med]
        if low:
            print(f"{pxd}: left out {len(low)} near-empty samples: {', '.join(low)}")
        ann = [a for a in ann if a["run"] not in low]
        ctrl = [a for a in ann if a["sample_type"] == "control"]
        by_cond = defaultdict(list)
        for a in ann:
            if a["sample_type"] == "bait":
                by_cond[a["condition"]].append(a)
        for cond, b in by_cond.items():
            if len(b) < 2:
                continue
            chosen, why = best_controls(b, ctrl)
            if len(chosen) < 2:
                continue
            name = re.sub(r"[^A-Za-z0-9]+", "_", cond).strip("_") + "_vs_controls"
            rows.append(dict(dataset=pxd, name=name, group1_name=re.sub(r"[^A-Za-z0-9]+", "_", cond),
                             group1_cols=",".join(alias(x["run"]) for x in b), group2_name="Controls",
                             group2_cols=",".join(alias(x["run"]) for x in chosen), n_bait=len(b),
                             n_ctrl=len(chosen), max_na=len(chosen), bait_gene=b[0]["bait"],
                             controls=";".join(sorted({x["condition"] for x in chosen})), control_choice=why,
                             inputs_dir=f"{R}/{pxd}/toolkit/inputs", psm_dir=f"{R}/{pxd}/toolkit/psm",
                             out_dir=f"{R}/{pxd}/toolkit/{name}"))
        print(f"{pxd}: {sum(r['dataset'] == pxd for r in rows)} comparisons")
    df = pd.DataFrame(rows)
    df.to_csv(f"{R}/ProxLabToolkit_comparisons.tsv", sep="\t", index=False)
    print(f"total: {len(df)} comparisons in {df.dataset.nunique()} projects, {df.bait_gene.nunique()} bait genes")


if __name__ == "__main__":
    main()
