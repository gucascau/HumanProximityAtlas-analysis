#!/usr/bin/env python3
"""Figure 1c: bait clusters x marker binding proteins (reduced version of the bait x protein heatmap).

Clusters: integrated/heatmap/bait_clusters.tsv (Ward on IDF-weighted binding profiles, bait_heatmaps.py).
Cell value: fraction of the cluster's bait genes that bind the protein (representative comparison per
bait gene; binding = adj. P <= 0.05 and logFC > 0.25).
Markers per cluster: fraction in cluster >= MIN_IN, ranked by (fraction in cluster - mean fraction in the
other clusters); endogenously biotinylated carboxylases and proteins in >= CTRL_MAX of the Human Cell Map
negative controls are excluded; N_MARK per cluster; the mixed low-specificity cluster gets no markers.
Output: Results/BaitInteractomes/figures/fig1c_cluster_markers.{pdf,png} + _source_data.tsv
Usage: python3 plot_fig1c_cluster_markers.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{B}/Results/BaitInteractomes/figures"
CRAP = f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/crapome-matrix-v1.txt"
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_IN, CTRL_MAX, N_MARK = 0.4, 0.5, 5
MM = 1 / 25.4
INK, INK2 = "#2b2a27", "#52514e"

# cluster number -> label, in display order (grouped by compartment); names from each cluster's baits, their UniProt
# locations and the marker proteins. Re-curated 2026-11-13 for the atlas rebuilt from the robust toolkit results with
# the >= 3-method vote (earlier curation: 2026-11-08, partial_mnar). Re-check whenever bait_heatmaps.py is re-run.
CLUSTERS = [(1, "Mito. matrix"), (14, "Mito. inner membrane"), (15, "Mito. outer membrane / ER contacts"),
            (2, "ER membrane / nuclear envelope"), (11, "ER lumen / secretory pathway"), (3, "Endolysosome / Golgi"),
            (4, "Plasma membrane / junctions"), (8, "Rho GTPases"), (7, "Cytoskeleton / centrosome / junctions"),
            (5, "Stress granules / P-bodies"), (13, "mRNA export / decay"), (10, "Splicing / hnRNPs"),
            (9, "Chromatin / transcription"), (6, "Nucleolus / nuclear bodies"), (12, "Mixed / low specificity")]
NO_MARKERS = {12}


def main():
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    cl = pd.read_csv(f"{IN}/heatmap/bait_clusters.tsv", sep="\t").set_index("bait_gene").cluster
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    bind = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t", usecols=["comparison_id", "bait_gene", "prey"])
    bind = bind[bind.comparison_id.isin(rep.comparison_id) & bind.bait_gene.isin(cl.index)]
    m = pd.crosstab(bind.bait_gene, bind.prey).clip(upper=1).reindex(cl.index, fill_value=0)
    frac = m.groupby(cl).mean()                                   # cluster x protein
    n = cl.value_counts()

    crap = pd.read_csv(CRAP, sep="\t")
    ctrl = crap.groupby("GENE").NUM_EXPT.max() / (crap.shape[1] - 4)
    excluded = BACKGROUND | set(ctrl.index[ctrl >= CTRL_MAX])
    cand = frac.loc[:, ~frac.columns.isin(excluded)]

    cols, owner = [], []
    for c, _ in CLUSTERS:
        if c in NO_MARKERS:
            continue
        others = cand.drop(index=c).mean()
        score = (cand.loc[c] - others)[cand.loc[c] >= MIN_IN].drop(labels=cols, errors="ignore")
        top = list(score.sort_values(ascending=False).index[:N_MARK])
        cols += top
        owner += [c] * len(top)
    order = [c for c, _ in CLUSTERS]
    mat = frac.loc[order, cols]
    mat.index = [f"{lab} ({n[c]})" for c, lab in CLUSTERS]
    mat.to_csv(f"{OUT}/fig1c_cluster_markers_source_data.tsv", sep="\t")

    fig, ax = plt.subplots(figsize=(165 * MM, 60 * MM))
    cmap = sns.light_palette("#184f95", as_cmap=True)
    hm = ax.imshow(mat.values, aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest")
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels(mat.index, fontsize=6, color=INK2)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=90, fontsize=5, color=INK2)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # marker blocks: thin white separators and a diagonal outline per cluster
    bounds = np.cumsum([owner.count(c) for c, _ in CLUSTERS if c not in NO_MARKERS])
    for b in bounds[:-1]:
        ax.axvline(b - 0.5, color="white", lw=0.8)
    for i in range(len(order) - 1):
        ax.axhline(i + 0.5, color="white", lw=0.8)
    start = 0
    for row, (c, _) in enumerate(CLUSTERS):
        if c in NO_MARKERS:
            continue
        k = owner.count(c)
        ax.add_patch(plt.Rectangle((start - 0.5, row - 0.5), k, 1, fill=False, edgecolor=INK, lw=0.6))
        start += k
    cax = fig.add_axes([0.93, 0.55, 0.012, 0.3])
    cb = fig.colorbar(hm, cax=cax)
    cb.set_label("Fraction of cluster\nbaits binding", fontsize=6, color=INK2)
    cb.ax.tick_params(labelsize=5.5, length=2)
    cb.outline.set_visible(False)
    ax.set_xlabel(f"Marker binding proteins ({N_MARK} per cluster; controls-frequent proteins excluded)",
                  fontsize=6, color=INK2)
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/fig1c_cluster_markers.{ext}", dpi=400, bbox_inches="tight")
    print(f"{len(order)} clusters x {len(cols)} markers; excluded as background: {len(excluded & set(frac.columns))}")
    for (c, lab) in CLUSTERS:
        if c not in NO_MARKERS:
            print(f"  {lab}: {', '.join(col for col, o in zip(cols, owner) if o == c)}")


if __name__ == "__main__":
    main()
