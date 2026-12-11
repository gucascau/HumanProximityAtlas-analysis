#!/usr/bin/env python3
"""Collect the final ProxLabToolkit result of every bait-vs-control comparison (ProxLabelTest +
PLStream + curated PLStream extras + in-house WT1) under one folder, one sub-folder per bait gene.

Results/BaitInteractomes/
  genes/<GENE>/<collection>__<PXD>__<comparison>  -> symlink to the toolkit output folder
  bait_index.tsv     one row per comparison: paths, sizes and QC (see below)
  gene_index.tsv     one row per bait gene: number of comparisons / projects / collections
Non-gene baits (localisation markers such as SV40_NLS, Lyn membrane target, signal sequences) go
under genes/_markers/.

QC columns (from STATUS and <comparison>__DEPs.csv):
  n_methods, proteins_tested, n_DEP, n_high, frac_DEP = n_DEP / proteins_tested,
  bait_rank   rank of the bait gene among DEPs by max_logFC (empty if not called a DEP),
  qc_flag     ok | bait_not_enriched | high_frac_DEP (> 50 %, typical of sparse controls) |
              no_DEPs | not_done
Usage: python3 link_bait_results.py   (re-run any time; links and tables are rebuilt)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import glob
import os
import re

import pandas as pd

B = _HPA_ROOT
OUT = f"{B}/Results/BaitInteractomes"
PLT = f"{B}/Results/ProxLabelTest/ProxLabToolkit"
PLS = f"{B}/Results/PLStream"

# ProxLabelTest baits whose label is not (yet) an approved symbol
PLT_GENE = {"HIST1H2BG": "H2BC8", "SEC61B_Cterm": "SEC61B", "SEC61B_Nterm": "SEC61B",
            "SLX4M1A_NB2F": "SLX4"}
MARKERS = {"LYN_target", "LYN", "SV40_NLS", "CYP2C1_sigseq"}   # localisation reporters, not genes
# in-house WT1 data; out_dir = toolkit run with the original missing-value rule (the "partial_mnar" version is linked
# under Results/Rerun_partial_mnar/ like every other comparison)
WT1 = f"{B}/Results/WT1Proximity/ProxLabToolkit/mixed"
# atlas: wild-type WT1 only. PostKTSwt (+KTS isoform) and the R467W / V167D variants vs Mock are analysed separately
# (WT1 variant analysis), not as atlas baits.
WT1_COMPARISONS = [("NegKTSwt_vs_Mock", "NegKTSwt_Ind")]


def comparisons():
    summ = pd.read_csv(f"{PLS}/bait_summary_all_collections.tsv", sep="\t")
    plt = summ[summ.collection == "ProxLabelTest"]
    dirs = {os.path.basename(d).split("_")[0]: d for d in glob.glob(f"{PLT}/PXD*")}
    for r in plt.itertuples():
        gene = r.bait_gene if isinstance(r.bait_gene, str) and r.bait_gene else PLT_GENE.get(r.bait_label, "")
        if r.bait_label in MARKERS:
            gene = "_markers"
        yield dict(collection="ProxLabelTest", dataset=r.dataset, comparison=r.comparison,
                   bait_label=r.bait_label, bait_gene=gene, enzyme=r.enzyme, n_bait=r.n_bait,
                   n_ctrl=r.n_ctrl, out_dir=f"{dirs[r.dataset.split('_')[0]]}/{r.comparison}")
    for f, coll in ((f"{PLS}/ProxLabToolkit_comparisons.tsv", "PLStream"),
                    (f"{PLS}/ProxLabToolkit_comparisons_extra.tsv", "PLStream_curated")):
        for r in pd.read_csv(f, sep="\t").itertuples():
            yield dict(collection=coll, dataset=r.dataset, comparison=r.name, bait_label=r.group1_name,
                       bait_gene=r.bait_gene, enzyme="", n_bait=r.n_bait, n_ctrl=r.n_ctrl,
                       out_dir=r.out_dir)
    # in-house WT1 proximity labelling (1_reprocessing/wt1/run_wt1_vs_mock.R): induced
    # wild-type WT1 (-KTS) vs induced Mock (Mock_Ind_1-3). The uninduced NegKTSwt_no_Ind vs Mock_Ind comparison is a
    # leakiness control (WT1 only ~12-fold enriched, rank 17, induction differs between groups) and is left out.
    for comp, label in WT1_COMPARISONS:
        yield dict(collection="WT1Proximity", dataset="WT1Proximity", comparison=comp, bait_label=label,
                   bait_gene="WT1", enzyme="miniTurbo", n_bait=3, n_ctrl=3, out_dir=f"{WT1}/{comp}")


def qc(row):
    st = f"{row['out_dir']}/STATUS"
    line = open(st).readline().rstrip("\n").split("\t") if os.path.exists(st) else ["NONE", "", ""]
    q = dict(status=line[0], n_methods="", proteins_tested="", n_DEP="", n_high="", frac_DEP="",
             bait_rank="", qc_flag="not_done", deps_csv="", fused_csv="")
    if line[0] != "DONE":
        return q
    m = re.search(r"(\d+) proteins tested, (\d) methods, (\d+) DEPs \((\d+) high", line[2])
    q.update(proteins_tested=int(m[1]), n_methods=int(m[2]), n_DEP=int(m[3]), n_high=int(m[4]))
    q["frac_DEP"] = round(q["n_DEP"] / q["proteins_tested"], 3) if q["proteins_tested"] else 0
    deps = f"{row['out_dir']}/{row['comparison']}__DEPs.csv"
    q["deps_csv"] = deps if os.path.exists(deps) else ""
    fused = f"{row['out_dir']}/{row['comparison']}__FusedInteractomeScore.csv"
    q["fused_csv"] = fused if os.path.exists(fused) else ""
    genes = set(re.split(r"[-;]", row["bait_gene"])) if row["bait_gene"] != "_markers" else set()
    if q["deps_csv"] and genes:
        d = pd.read_csv(deps, usecols=["ID", "max_logFC"]).sort_values("max_logFC", ascending=False)
        ranks = [i + 1 for i, g in enumerate(d.ID.astype(str)) if g in genes]
        q["bait_rank"] = min(ranks) if ranks else ""
    if q["n_DEP"] == 0:
        q["qc_flag"] = "no_DEPs"
    elif q["frac_DEP"] > 0.5:
        q["qc_flag"] = "high_frac_DEP"
    elif genes and q["bait_rank"] == "":
        q["qc_flag"] = "bait_not_enriched"
    else:
        q["qc_flag"] = "ok"
    return q


def main():
    rows = []
    for r in comparisons():
        r.update(qc(r))
        rows.append(r)
    df = pd.DataFrame(rows)
    df["bait_gene"] = df.bait_gene.fillna("").replace("", "_unmapped")
    # links (rebuilt from scratch: only symlinks and empty folders are removed)
    gdir = f"{OUT}/genes"
    for link in glob.glob(f"{gdir}/*/*"):
        if os.path.islink(link):
            os.remove(link)
    for r in df[df.status == "DONE"].itertuples():
        d = f"{gdir}/{r.bait_gene}"
        os.makedirs(d, exist_ok=True)
        link = f"{d}/{r.collection}__{r.dataset.split('_')[0]}__{r.comparison}"
        os.symlink(r.out_dir, link)
        df.loc[r.Index, "link"] = link
    for d in glob.glob(f"{gdir}/*"):
        if os.path.isdir(d) and not os.listdir(d):
            os.rmdir(d)
    df.to_csv(f"{OUT}/bait_index.tsv", sep="\t", index=False)
    done = df[df.status == "DONE"]
    g = done.groupby("bait_gene").agg(n_comparisons=("comparison", "size"),
                                      n_ok=("qc_flag", lambda x: int((x == "ok").sum())),
                                      n_projects=("dataset", "nunique"),
                                      collections=("collection", lambda x: ";".join(sorted(set(x)))),
                                      projects=("dataset", lambda x: ";".join(sorted(set(x)))),
                                      best_bait_rank=("bait_rank", lambda x: min([v for v in x if v != ""], default="")))
    g.sort_values(["n_projects", "n_comparisons"], ascending=False).to_csv(f"{OUT}/gene_index.tsv", sep="\t")
    print(f"{len(df)} comparisons, {len(done)} done -> {done.bait_gene.nunique()} gene folders")
    print(done.qc_flag.value_counts().to_string())
    print("bait genes in >= 2 projects:", int((g.n_projects >= 2).sum()))
    print("not done:", df[df.status != "DONE"][["collection", "dataset", "comparison", "status"]].values.tolist())


if __name__ == "__main__":
    main()
