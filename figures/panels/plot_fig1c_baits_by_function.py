#!/usr/bin/env python3
"""Bait genes (grouped by UniProt function class) x the Figure 1c marker binding proteins.

Columns: the same markers as Figure 1c, in the same order (figures/fig1c_cluster_markers_source_data.tsv).
Rows: bait genes of integrated/heatmap/bait_clusters.tsv, grouped by the bait's primary UniProt function class
(annotation/protein_function_classes.tsv; classes by size; classes with < 5 baits and unclassified baits
last as 'Other / small classes'), ordered within a class by
compartment family of their Figure 1c cluster, then by binding pattern.
Cell (representative comparison per bait): binding (adj. P <= 0.05, logFC > 0.25) | quantified, not binding |
not quantified. Left bars: function class; compartment family of the bait's cluster.
Output: Results/BaitInteractomes/figures/fig1c_baits_by_function.{pdf,png} + _source_data.tsv
Usage: python3 plot_fig1c_baits_by_function.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import dendrogram, linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
MM = 1 / 25.4
INK, INK2 = "#2b2a27", "#52514e"
STATES = ["#ffffff", "#e8e7e2", "#184f95"]                 # not quantified, quantified not binding, binding
# Figure 1c cluster -> compartment family (8 families; mixed = grey)
FAMILY = {1: "Mitochondria", 14: "Mitochondria", 15: "Mitochondria", 2: "ER", 11: "ER",
          3: "Endolysosome / plasma membrane", 4: "Endolysosome / plasma membrane", 8: "Endolysosome / plasma membrane",
          7: "Cytoskeleton/centrosome", 5: "RNA granules / RNA-binding", 13: "RNA granules / RNA-binding",
          10: "Nucleus", 9: "Nucleus", 6: "Nucleus", 12: "Mixed / low specificity"}   # re-curated 2026-11-13 (vote atlas)
FAM_ORDER = ["Mitochondria", "ER", "Endolysosome / plasma membrane", "Cytoskeleton/centrosome",
             "RNA granules / RNA-binding", "Nucleus", "Mixed / low specificity"]
FAM_COL = dict(zip(FAM_ORDER, ["#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6", "#2a78d6", "#d3d1c7"]))
FUN_SHADES = ["#52514e", "#b4b2a9"]                         # alternating bands for function-class blocks


def main():
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    markers = list(pd.read_csv(f"{FIG}/fig1c_cluster_markers_source_data.tsv", sep="\t", index_col=0).columns)
    cl = pd.read_csv(f"{IN}/heatmap/bait_clusters.tsv", sep="\t").set_index("bait_gene").cluster
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t").set_index("bait_gene").comparison_id
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(rep.reindex(cl.index).dropna()) & long.prey.isin(markers)]
    long["state"] = np.where((long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS), 2, 1)
    mat = long.pivot_table(index="bait_gene", columns="prey", values="state", aggfunc="max")
    mat = mat.reindex(index=cl.index, columns=markers).fillna(0).astype(int)
    mat.loc[mat.index.isin(markers), :] = mat.loc[mat.index.isin(markers), :]   # bait's own column stays as called

    fun = ann.function_class.reindex(mat.index).fillna("Other/unclassified").replace({"Not in UniProt": "Other/unclassified"})
    small = fun.value_counts()[lambda x: x < 5].index                 # too few baits to show as their own block
    fun = fun.replace({f: "Other/unclassified" for f in small}).replace({"Other/unclassified": "Other / small classes"})
    fam = cl.reindex(mat.index).map(FAMILY)
    sizes = fun.value_counts()
    fun_order = [f for f in sizes.index if f != "Other / small classes"] + ["Other / small classes"]

    order = []
    for f in fun_order:
        ids = mat.index[fun == f]
        for fm in FAM_ORDER:
            sub = [i for i in ids if fam[i] == fm]
            if len(sub) > 2:
                b = (mat.loc[sub] == 2).values
                d = np.nan_to_num(pdist(b, "jaccard"), nan=1.0)
                sub = [sub[k] for k in dendrogram(linkage(d, "average"), no_plot=True)["leaves"]]
            order += sub
    m = mat.loc[order]
    out = m.replace({0: "not quantified", 1: "not binding", 2: "binding"})
    out.insert(0, "cluster_family", fam[order].values)
    out.insert(0, "function_class", fun[order].values)
    out.to_csv(f"{FIG}/fig1c_baits_by_function_source_data.tsv", sep="\t")

    n = len(order)
    fig = plt.figure(figsize=(175 * MM, max(150, 0.33 * n + 40) * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 0.9, len(markers)], wspace=0.02)
    axf, axc, ax = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
    ax.imshow(m.values, aspect="auto", cmap=ListedColormap(STATES), vmin=0, vmax=2, interpolation="nearest")
    ax.set_xticks(range(len(markers)))
    ax.set_xticklabels(markers, rotation=90, fontsize=4.8, color=INK2)
    ax.xaxis.tick_top()
    ax.set_yticks(range(n))
    ax.set_yticklabels(order, fontsize=1.8, color=INK2)
    ax.yaxis.tick_right()
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # marker blocks from Figure 1c (5 per cluster)
    for x in range(5, len(markers), 5):
        ax.axvline(x - 0.5, color="white", lw=0.6)
    # function-class bands with labels
    fun_seq = fun[order].values
    starts = [0] + [i for i in range(1, n) if fun_seq[i] != fun_seq[i - 1]] + [n]
    band = np.zeros((n, 1))
    for k in range(len(starts) - 1):
        a, b = starts[k], starts[k + 1]
        band[a:b] = k % 2
        axf.text(-0.6, (a + b - 1) / 2, f"{fun_seq[a]} ({b - a})", ha="right", va="center", fontsize=5.3, color=INK2)
        if a:
            ax.axhline(a - 0.5, color=INK, lw=0.4)
    axf.imshow(band, aspect="auto", cmap=ListedColormap(FUN_SHADES), interpolation="nearest")
    axf.set_axis_off()
    fam_seq = fam[order].values
    fam_rgb = np.array([[matplotlib.colors.to_rgb(FAM_COL[f])] for f in fam_seq])
    axc.imshow(fam_rgb, aspect="auto", interpolation="nearest")
    axc.set_axis_off()
    axc.set_title("Cluster", fontsize=5, color=INK2, rotation=90, va="bottom")
    handles = [Patch(color=STATES[2], label="binding"), Patch(facecolor=STATES[1], label="quantified, not binding"),
               Patch(facecolor=STATES[0], edgecolor="#b4b2a9", label="not quantified")]
    handles += [Patch(color=FAM_COL[f], label=f) for f in FAM_ORDER]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.92, 0.88), fontsize=5.5, frameon=False,
               title="Cell / bait cluster family", title_fontsize=6)
    fig.suptitle(f"{n} bait genes grouped by UniProt function class x the Figure 1c marker binding proteins "
                 f"({len(markers)}; 5 per cluster)", x=0.02, ha="left", y=0.995, fontsize=7, color=INK)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig1c_baits_by_function.{ext}", dpi=400, bbox_inches="tight")
    print(f"{n} baits x {len(markers)} markers; function classes:", sizes.to_dict())
    tab = pd.crosstab(fun, fam).reindex(index=fun_order, columns=FAM_ORDER).fillna(0).astype(int)
    tab.to_csv(f"{FIG}/fig1c_function_by_cluster_family.tsv", sep="\t")
    print(tab.to_string())


if __name__ == "__main__":
    main()
