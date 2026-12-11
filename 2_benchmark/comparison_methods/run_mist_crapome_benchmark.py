#!/usr/bin/env python3
"""MiST and CRAPome-style fold changes for every benchmark comparison (spectral counts).

MiST (Jager et al. 2011; Verschueren et al. 2015), reimplemented from the published definitions, per project
with the same bait grouping as run_multibait_benchmark.R (one pseudo-bait per distinct set of bait runs, pooled
controls as bait 'CTRL'; nulls add 'PSEUDO'):
  x = spectral count / protein length (size scaling)
  abundance     A = mean over the bait's replicate runs, scaled by the maximum A in the project
  reproducibility R = normalized entropy of the replicate values, H / log(n) (1 if detected in a single run
                  bait; 0 if never detected)
  specificity   S = A(bait, prey) / sum of A(any bait, prey) over all baits incl. CTRL
  MiST = 0.309 R + 0.685 S + 0.006 A   (published HIV-trained weights); call MiST >= 0.75
CRAPome-style fold changes (Mellacheruvu et al. 2013), on each comparison's own samples:
  FC-A = (mean bait SpC + 1) / (mean control SpC + 1); FC-B = (mean bait SpC + 1) / (mean of the 3 highest
  control SpC + 1); call FC >= 3
Output: Results/Benchmark/{MiST,CRAPome_FCA,CRAPome_FCB}/{real,null}/<key>.tsv (prey, score)
Usage: python3 run_mist_crapome_benchmark.py [real|all]   (all = all_comparisons via all.tsv; every bait of a
       project, QC-passed or not, enters the project matrix; no nulls)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import re
import sys

import numpy as np
import pandas as pd

B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
W_R, W_S, W_A = 0.309, 0.685, 0.006


def safe(x):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", x)


def gene_matrix(cp, runs):
    cols = [f"{r} Spectral Count" for r in runs]
    g = cp["Gene"].fillna(cp["Protein ID"]).astype(str)
    m = cp[cols].fillna(0).copy()
    m.columns = runs
    m["len"] = cp["Protein Length"].fillna(500).astype(float)
    m["gene"] = g
    return m.groupby("gene").agg({**{r: "sum" for r in runs}, "len": "max"})


def mist(gm, groups):
    """groups: bait id -> runs. Returns {bait id: Series MiST score per prey}."""
    x = gm.drop(columns="len").div(gm["len"], axis=0)
    A = pd.DataFrame({b: x[r].mean(axis=1) for b, r in groups.items()})
    Rr = {}
    for b, r in groups.items():
        v = x[r].values
        s = v.sum(axis=1, keepdims=True)
        if len(r) == 1:
            Rr[b] = (v[:, 0] > 0).astype(float)
        else:
            p = np.divide(v, s, out=np.zeros_like(v), where=s > 0)
            h = -(np.where(p > 0, p * np.log(p), 0)).sum(axis=1)
            Rr[b] = np.where(s[:, 0] > 0, h / np.log(len(r)), 0.0)
    R = pd.DataFrame(Rr, index=x.index)
    S = A.div(A.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    An = A / A.values.max()
    return {b: (W_R * R[b] + W_S * S[b] + W_A * An[b]) for b in groups}


def fold_changes(gm, g1, g2):
    b = gm[g1].mean(axis=1)
    c = gm[g2]
    top3 = np.sort(c.values, axis=1)[:, ::-1][:, : min(3, c.shape[1])].mean(axis=1)
    return (b + 1) / (c.mean(axis=1) + 1), (b + 1) / (pd.Series(top3, index=gm.index) + 1)


def write(method, kind, key, s):
    os.makedirs(f"{BM}/{method}/{kind}", exist_ok=True)
    pd.DataFrame({"prey": s.index, "score": s.values}).to_csv(f"{BM}/{method}/{kind}/{safe(key)}.tsv", sep="\t",
                                                             index=False)


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else "real"
    real = pd.read_csv(f"{BM}/{kind}.tsv", sep="\t")
    null = pd.read_csv(f"{BM}/null.tsv", sep="\t")
    if kind != "real":
        null = null.iloc[0:0]
    for inp, rr in real.groupby("inputs_dir"):
        cp = pd.read_csv(f"{inp}/combined_protein.csv", low_memory=False)
        have = lambda runs: [r for r in runs if f"{r} Spectral Count" in cp.columns]  # noqa: E731
        rr = rr.assign(runs=rr.group1_cols.map(lambda x: ",".join(sorted(x.split(",")))))
        ids = list(dict.fromkeys(rr.runs))
        bid = {x: f"B{i + 1}" for i, x in enumerate(ids)}
        groups = {bid[x]: have(x.split(",")) for x in ids}
        ctrl = have(sorted(set(",".join(rr.group2_cols).split(",")) - set(sum(groups.values(), []))))
        groups = {k: v for k, v in groups.items() if v}
        allruns = sorted(set(sum(groups.values(), [])) | set(ctrl))
        gm = gene_matrix(cp, allruns)
        sc = mist(gm, {**groups, "CTRL": ctrl})
        for r in rr.itertuples():
            write("MiST", kind, r.comparison_id, sc[bid[r.runs]])
            fa, fb = fold_changes(gm, have(r.group1_cols.split(",")), have(r.group2_cols.split(",")))
            write("CRAPome_FCA", kind, r.comparison_id, fa)
            write("CRAPome_FCB", kind, r.comparison_id, fb)
        for n in null[null.inputs_dir == inp].itertuples():
            g1, g2 = have(n.group1_cols.split(",")), have(n.group2_cols.split(","))
            runs = sorted(set(sum(groups.values(), [])) | set(g1) | set(g2))
            gmn = gene_matrix(cp, runs)
            key = f"{n.dataset}|{n.name}"
            write("MiST", "null", key, mist(gmn, {**groups, "PSEUDO": g1, "CTRL": g2})["PSEUDO"])
            fa, fb = fold_changes(gmn, g1, g2)
            write("CRAPome_FCA", "null", key, fa)
            write("CRAPome_FCB", "null", key, fb)
        print(f"{inp.split('/')[-3]}: {len(rr)} real, {int((null.inputs_dir == inp).sum())} null", flush=True)


if __name__ == "__main__":
    main()
