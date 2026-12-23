#!/usr/bin/env python3
"""Clustered heatmaps of the bait interactomes (binary binding proteins, see binary_pca_and_function.py).

One representative comparison per bait gene (integrated/gene_level/representative_comparisons.tsv).
  heatmap_bait_x_protein.{png,pdf}  baits x binding proteins (0/1), proteins bound by >= MIN_BAITS
                                    baits; baits clustered by Ward linkage on IDF-weighted, unit-length
                                    binding profiles (cosine geometry: proteins bound by most baits
                                    weigh little), proteins on Jaccard distance (average linkage);
                                    colour bars: bait localization / function, protein localization.
                                    Endogenously biotinylated carboxylases (BACKGROUND) are left out.
  heatmap_bait_similarity.{png,pdf} bait x bait Jaccard similarity of their full binding-protein sets,
                                    same bait order as the cluster tree
  bait_clusters.tsv                 bait -> cluster (tree cut into N_CLUSTERS)
  cluster_summary.tsv               per cluster: size, dominant localization / function, the binding
                                    proteins shared by most of its baits
Output: Results/BaitInteractomes/integrated/heatmap/
Usage: python3 bait_heatmaps.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage  # noqa: E402
from scipy.spatial.distance import pdist, squareform  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/heatmap"
MIN_BAITS, MIN_BINDERS, N_CLUSTERS = 10, 5, 15
# naturally biotinylated carboxylases: labelled in every PL experiment, not proximity partners
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#d3d1c7"
HIT = "#184f95"


def palette(values):
    """Fixed slots for the 8 most frequent named levels, grey for the rest."""
    order = [v for v in pd.Series(values).value_counts().index
             if v not in ("Other/unclassified", "Not in UniProt", "NA")][:len(SLOTS)]
    cmap = {v: SLOTS[i] for i, v in enumerate(order)}
    return pd.Series(values).map(lambda v: cmap.get(v, OTHER)).values, cmap


def legend(fig, cmap, title, x, y):
    handles = [Patch(color=c, label=v) for v, c in cmap.items()] + [Patch(color=OTHER, label="other / unclassified")]
    fig.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=(x, y), fontsize=7,
               title_fontsize=8, frameon=False)


REF_CLUSTERS = f"{B}/reference_v1_published/bait_clusters.tsv"


def match_clusters_to_reference(clusters):
    """2026-12-22 rebuild: tree-cut cluster numbers are arbitrary, so renumber them to best match the published v1
    clusters (Hungarian assignment on the number of shared baits), keeping the curated cluster names in
    plot_fig1c_cluster_markers.py / plot_fig1c_baits_by_function.py attached to the same baits. Overlap (Jaccard) per
    cluster is written to cluster_matching.tsv."""
    from scipy.optimize import linear_sum_assignment
    if not os.path.exists(REF_CLUSTERS):
        return clusters
    ref = pd.read_csv(REF_CLUSTERS, sep="\t").set_index("bait_gene").cluster
    new_ids, ref_ids = sorted(clusters.unique()), sorted(ref.unique())
    ov = np.array([[len(set(clusters.index[clusters == a]) & set(ref.index[ref == b])) for b in ref_ids]
                   for a in new_ids])
    r, c = linear_sum_assignment(-ov)
    mp = {new_ids[i]: ref_ids[j] for i, j in zip(r, c)}
    out = clusters.map(mp).rename("cluster")
    rows = []
    for a, b in mp.items():
        sa, sb = set(clusters.index[clusters == a]), set(ref.index[ref == b])
        rows.append(dict(cluster=b, n_baits=len(sa), n_baits_v1=len(sb), shared=len(sa & sb),
                         jaccard=round(len(sa & sb) / len(sa | sb), 3)))
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).sort_values("cluster").to_csv(f"{OUT}/cluster_matching.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).sort_values("cluster").to_string(index=False))
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    bind = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    bind = bind[bind.comparison_id.isin(rep.comparison_id) & ~bind.prey.isin(BACKGROUND)]
    full = pd.crosstab(bind.bait_gene, bind.prey).clip(upper=1).astype(bool)
    full = full[full.sum(axis=1) >= MIN_BINDERS]
    m = full.loc[:, full.sum() >= MIN_BAITS]
    m = m[m.sum(axis=1) > 0]
    full = full.loc[m.index]
    full = full.loc[:, full.any()]

    # bait tree on the full binding-protein sets (also used to cut clusters); protein tree on the shown set
    idf = np.log(len(full) / full.sum())
    w = full.values * idf.values
    w = w / np.linalg.norm(w, axis=1, keepdims=True)
    row_link = linkage(w, "ward")
    col_link = linkage(pdist(m.values.T, "jaccard"), "average")
    clusters = pd.Series(fcluster(row_link, N_CLUSTERS, "maxclust"), index=full.index, name="cluster")
    clusters = match_clusters_to_reference(clusters)

    bait_loc = ann.location_class.reindex(m.index).fillna("NA")
    bait_fun = ann.function_class.reindex(m.index).fillna("NA")
    prey_loc = ann.location_class.reindex(m.columns).fillna("NA")
    _, loc_map = palette(pd.concat([bait_loc, prey_loc]))
    rc_loc = bait_loc.map(lambda v: loc_map.get(v, OTHER))
    fun_cols, fun_map = palette(bait_fun)
    rc = pd.DataFrame({"Bait localization": rc_loc, "Bait function": pd.Series(fun_cols, index=m.index)})
    cc = pd.DataFrame({"Protein localization": prey_loc.map(lambda v: loc_map.get(v, OTHER))})

    g = sns.clustermap(m.astype(int), row_linkage=row_link, col_linkage=col_link, row_colors=rc,
                       col_colors=cc, cmap=ListedColormap(["#ffffff", HIT]), cbar_pos=None,
                       xticklabels=False, yticklabels=True, figsize=(18, 20), dendrogram_ratio=(0.08, 0.06),
                       colors_ratio=(0.012, 0.008))
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=2.2)
    g.ax_heatmap.set_xlabel(f"{m.shape[1]} binding proteins (bound by >= {MIN_BAITS} baits)", fontsize=10)
    g.ax_heatmap.set_ylabel(f"{m.shape[0]} bait genes", fontsize=10)
    g.ax_heatmap.yaxis.set_label_position("right")
    g.fig.suptitle("Bait interactomes: binding proteins (adj. P <= 0.05, logFC > 0.25), baits: Ward on IDF-weighted profiles",
                   x=0.02, ha="left", y=1.0, fontsize=13)
    legend(g.fig, loc_map, "Localization (bait / protein)", 1.0, 0.95)
    legend(g.fig, fun_map, "Bait function", 1.0, 0.70)
    g.fig.legend(handles=[Patch(color=HIT, label="binding protein"), Patch(facecolor="#ffffff", edgecolor="#b4b2a9",
                 label="not called")], loc="upper left", bbox_to_anchor=(1.0, 0.45), fontsize=7, frameon=False)
    for ext in ("png", "pdf"):
        g.savefig(f"{OUT}/heatmap_bait_x_protein.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(g.fig)

    # bait x bait similarity on the full sets, in the bait tree order
    order = full.index[dendrogram(row_link, no_plot=True)["leaves"]]
    sim = pd.DataFrame(1 - squareform(pdist(full.values, "jaccard")), index=full.index, columns=full.index)
    sim = sim.loc[order, order]
    vmax = np.quantile(sim.values[~np.eye(len(sim), dtype=bool)], 0.99)
    cl_order = clusters.reindex(order)
    band = (cl_order != cl_order.shift()).cumsum() % 2          # alternating grey bands, one per cluster block
    rc2 = pd.DataFrame({"Bait localization": ann.location_class.reindex(order).fillna("NA")
                        .map(lambda v: loc_map.get(v, OTHER)),
                        "Cluster": band.map({0: "#8f8d85", 1: "#d3d1c7"})})
    blues = sns.light_palette(HIT, as_cmap=True)
    g2 = sns.clustermap(sim, row_cluster=False, col_cluster=False, row_colors=rc2, col_colors=rc2,
                        cmap=blues, vmin=0, vmax=vmax, xticklabels=False, yticklabels=True, figsize=(18, 18),
                        cbar_pos=(1.02, 0.30, 0.015, 0.2), colors_ratio=0.012,
                        cbar_kws={"label": f"Jaccard similarity (capped at 99th pct, {vmax:.2f})"})
    g2.ax_heatmap.set_yticklabels(g2.ax_heatmap.get_yticklabels(), fontsize=2.2)
    g2.ax_heatmap.set_xlabel("")
    g2.ax_heatmap.set_ylabel("")
    pos = np.arange(len(cl_order))
    for c in pd.unique(cl_order):                                # cluster number at the middle of its block
        mid = pos[cl_order.values == c].mean()
        g2.ax_col_colors.text(mid, -0.4, str(c), ha="center", va="bottom", fontsize=7, color="#52514e")
    g2.fig.suptitle(f"Bait x bait similarity of binding-protein sets ({len(sim)} baits, order = cluster tree; "
                    f"numbers = clusters in cluster_summary.tsv)", x=0.02, ha="left", y=1.0, fontsize=13)
    legend(g2.fig, loc_map, "Bait localization", 1.0, 0.95)
    for ext in ("png", "pdf"):
        g2.savefig(f"{OUT}/heatmap_bait_similarity.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(g2.fig)

    # clusters and what defines them
    cl = clusters.to_frame().join(ann[["function_class", "location_class"]]).rename_axis("bait_gene")
    cl.to_csv(f"{OUT}/bait_clusters.tsv", sep="\t")
    rows = []
    for c, sub in cl.groupby("cluster"):
        frac = full.loc[sub.index].mean().sort_values(ascending=False)
        top_loc = sub.location_class.value_counts()
        top_fun = sub.function_class.value_counts()
        rows.append(dict(cluster=c, n_baits=len(sub),
                         top_localization=f"{top_loc.index[0]} ({top_loc.iloc[0]}/{len(sub)})",
                         top_function=f"{top_fun.index[0]} ({top_fun.iloc[0]}/{len(sub)})",
                         shared_binding_proteins=", ".join(f"{p} ({v:.0%})" for p, v in frac.head(12).items()),
                         baits=", ".join(sorted(sub.index)[:40]) + (" ..." if len(sub) > 40 else "")))
    summ = pd.DataFrame(rows).sort_values("n_baits", ascending=False)
    summ.to_csv(f"{OUT}/cluster_summary.tsv", sep="\t", index=False)
    print(f"heatmap: {m.shape[0]} baits x {m.shape[1]} proteins; similarity: {len(sim)} baits; "
          f"{N_CLUSTERS} clusters")
    with pd.option_context("display.width", 250, "display.max_colwidth", 110):
        print(summ[["cluster", "n_baits", "top_localization", "top_function", "shared_binding_proteins"]]
              .to_string(index=False))


if __name__ == "__main__":
    main()
