#!/usr/bin/env python3
"""Heatmap of the broadly shared binding proteins (shared_binding/protein_sharing.tsv, sharing_class
'broad': binding in >= 25 % of projects) across all QC-passing bait comparisons.

Cell states: binding (adj. P <= 0.05 and logFC > 0.25) | tested, not binding | not quantified.
Rows (proteins) and columns (comparisons) are clustered on the binding pattern (Jaccard, average
linkage). Column bars: bait localization, technology; row bars: function class, frequency in the
Human Cell Map negative controls. Comparisons of PXD058982 (re-deposit of PXD013527) are left out.
Output: Results/BaitInteractomes/integrated/shared_binding/heatmap_broad_binding_proteins.{png,pdf}
        + heatmap_broad_binding_proteins_matrix.tsv (0 not tested, 1 tested, 2 binding)
Usage: python3 heatmap_shared_binding.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/shared_binding"
DROP = {"PXD058982"}
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#d3d1c7"
STATES = ["#ffffff", "#e8e7e2", "#184f95"]          # not tested, tested not binding, binding
INK, INK2 = "#2b2a27", "#52514e"


def palette(values):
    order = [v for v in pd.Series(values).value_counts().index
             if v not in ("Other/unclassified", "Not in UniProt", "NA", "")][:len(SLOTS)]
    return {v: SLOTS[i] for i, v in enumerate(order)}


def legend(fig, cmap, title, x, y, extra_other=True):
    h = [Patch(color=c, label=v) for v, c in cmap.items()]
    if extra_other:
        h.append(Patch(color=OTHER, label="other / unclassified"))
    fig.legend(handles=h, title=title, loc="upper left", bbox_to_anchor=(x, y), fontsize=7, title_fontsize=8,
               frameon=False)


def main():
    share = pd.read_csv(f"{OUT}/protein_sharing.tsv", sep="\t", index_col=0)
    broad = share[share.sharing_class == "broad"]
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").set_index("comparison_id")
    summ = summ[~summ.PXD_ID.isin(DROP)]
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")

    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & long.prey.isin(broad.index) & (long.prey != long.bait_gene)]
    long["state"] = np.where((long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS), 2, 1)
    m = long.pivot(index="prey", columns="comparison_id", values="state").reindex(
        index=broad.index, columns=summ.index).fillna(0).astype(int)
    m.to_csv(f"{OUT}/heatmap_broad_binding_proteins_matrix.tsv", sep="\t")

    bind = (m == 2)
    keep_cols = bind.any(axis=0)
    m, bind = m.loc[:, keep_cols], bind.loc[:, keep_cols]
    row_link = linkage(pdist(bind.values, "jaccard"), "average")
    col_link = linkage(pdist(bind.values.T, "jaccard"), "average")

    bait_loc = summ.loc[m.columns, "bait_gene"].map(ann.location_class).fillna("NA")
    loc_map = palette(bait_loc)
    tech = summ.loc[m.columns, "technology"].fillna("NA")
    tech_map = {t: SLOTS[i] for i, t in enumerate(["BioID", "TurboID", "APEX"]) if t in set(tech)}
    fun = broad.function_class.fillna("NA")
    fun_map = palette(fun)
    ctrl = broad.HCM_control_frequency
    greys = sns.light_palette("#52514e", as_cmap=True)
    ctrl_col = ctrl.map(lambda v: matplotlib.colors.to_hex(greys(v)) if pd.notna(v) else "#ffffff")

    col_colors = pd.DataFrame({"Bait localization": bait_loc.map(lambda v: loc_map.get(v, OTHER)),
                               "Technology": tech.map(lambda v: tech_map.get(v, OTHER))}, index=m.columns)
    row_colors = pd.DataFrame({"Function": fun.map(lambda v: fun_map.get(v, OTHER)),
                               "Control freq.": ctrl_col}, index=m.index)

    g = sns.clustermap(m, row_linkage=row_link, col_linkage=col_link, cmap=ListedColormap(STATES), vmin=0, vmax=2,
                       row_colors=row_colors, col_colors=col_colors, cbar_pos=None, xticklabels=False,
                       yticklabels=True, figsize=(20, 16), dendrogram_ratio=(0.06, 0.07), colors_ratio=(0.012, 0.016))
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=4.2, color=INK2)
    g.ax_heatmap.set_ylabel(f"{m.shape[0]} broadly shared binding proteins (binding in >= 25% of projects)",
                            fontsize=10, color=INK2)
    g.ax_heatmap.yaxis.set_label_position("right")
    g.ax_heatmap.set_xlabel(f"{m.shape[1]} bait comparisons ({summ.loc[m.columns, 'bait_gene'].nunique()} bait genes, "
                            f"{summ.loc[m.columns, 'PXD_ID'].nunique()} projects)", fontsize=10, color=INK2)
    g.ax_row_colors.set_xticklabels(g.ax_row_colors.get_xticklabels(), fontsize=7, color=INK2)
    g.ax_col_colors.set_yticklabels(g.ax_col_colors.get_yticklabels(), fontsize=7, color=INK2)
    g.fig.suptitle("Broadly shared binding proteins across bait comparisons", x=0.02, ha="left", y=1.01,
                   fontsize=14, color=INK)
    fig = g.fig
    fig.legend(handles=[Patch(color=STATES[2], label="binding"),
                        Patch(facecolor=STATES[1], label="tested, not binding"),
                        Patch(facecolor=STATES[0], edgecolor="#b4b2a9", label="not quantified")],
               title="Cell", loc="upper left", bbox_to_anchor=(1.0, 0.97), fontsize=7, title_fontsize=8, frameon=False)
    legend(fig, loc_map, "Bait localization", 1.0, 0.86)
    legend(fig, tech_map, "Technology", 1.0, 0.64)
    legend(fig, fun_map, "Protein function", 1.0, 0.54)
    cax = fig.add_axes([1.01, 0.12, 0.012, 0.15])
    cb = plt.colorbar(matplotlib.cm.ScalarMappable(cmap=greys, norm=matplotlib.colors.Normalize(0, 1)), cax=cax)
    cb.set_label("Frequency in Human Cell Map\nnegative controls (86)", fontsize=7, color=INK2)
    cb.ax.tick_params(labelsize=7)
    for ext in ("png", "pdf"):
        g.savefig(f"{OUT}/heatmap_broad_binding_proteins.{ext}", dpi=300 if ext == "png" else None,
                  bbox_inches="tight")
    print(f"heatmap: {m.shape[0]} proteins x {m.shape[1]} comparisons "
          f"({(~keep_cols).sum()} comparisons without any of these proteins left out)")
    print(f"binding cells: {bind.values.mean():.1%}; tested-not-binding: {(m.values == 1).mean():.1%}; "
          f"not quantified: {(m.values == 0).mean():.1%}")


if __name__ == "__main__":
    main()
