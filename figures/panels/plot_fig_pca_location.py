#!/usr/bin/env python3
"""Main-figure PCA of the bait genes coloured by UniProt localization.

One point per bait gene (representative comparison, integrated/gene_level/representative_comparisons.tsv).
Input profile: binding proteins (adj. P <= 0.05, logFC > 0.25; binary/binding_proteins.tsv.gz), bait and
endogenously biotinylated carboxylases removed, proteins bound by >= MIN_N baits; each bait's 0/1 profile
scaled to unit length, then centred (as pca_binary_l2). Colour: primary UniProt localization class
(annotation/protein_function_classes.tsv); the 8 largest classes get fixed categorical slots, the rest grey.
Axis guides: the binding proteins with the largest positive / negative loadings on PC1 and PC2.
Separation of compartments is summarised by the silhouette width on PC1-10 and a permutation test.
Output: Results/BaitInteractomes/figures/fig_pca_location.{pdf,png} + _source_data.tsv
Usage: python3 plot_fig_pca_location.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import silhouette_score  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{B}/Results/BaitInteractomes/figures"
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_N = 3
MM = 1 / 25.4
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#c9c7bd"
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"
RENAME = {"Plasma membrane/junction": "Plasma membrane", "Endoplasmic reticulum": "ER",
          "Endosome/lysosome": "Endosome/lysosome"}


def main():
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans",
                         "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6})
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    b = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t", usecols=["comparison_id", "bait_gene", "prey"])
    b = b[b.comparison_id.isin(rep.comparison_id) & ~b.prey.isin(BACKGROUND) & (b.prey != b.bait_gene)]
    m = pd.crosstab(b.bait_gene, b.prey).clip(upper=1).astype(float)
    m = m.loc[:, m.sum() >= MIN_N]
    m = m[m.sum(axis=1) > 0]
    x = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    x = x - x.mean(axis=0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    sc = pd.DataFrame(u[:, :10] * s[:10], index=m.index, columns=[f"PC{i + 1}" for i in range(10)])
    load = pd.DataFrame(vt[:2].T, index=m.columns, columns=["PC1", "PC2"])

    loc = sc.index.map(ann.location_class).fillna("Other/unclassified")
    loc = pd.Series(loc, index=sc.index).replace(RENAME).replace({"Not in UniProt": "Other/unclassified"})
    named = [v for v in loc.value_counts().index if v != "Other/unclassified"][:len(SLOTS)]
    colour = {v: SLOTS[i] for i, v in enumerate(named)}
    sc["location"] = loc
    sc["location_plot"] = np.where(loc.isin(named), loc, "Other")
    sc.to_csv(f"{OUT}/fig_pca_location_source_data.tsv", sep="\t")

    # separation of the named compartments in PC1-10
    lab = sc[sc.location_plot != "Other"]
    sil = silhouette_score(lab[[f"PC{i + 1}" for i in range(10)]], lab.location_plot)
    rng = np.random.default_rng(1)
    null = [silhouette_score(lab[[f"PC{i + 1}" for i in range(10)]], rng.permutation(lab.location_plot.values))
            for _ in range(200)]
    p_sil = (np.sum(np.array(null) >= sil) + 1) / (len(null) + 1)

    fig, ax = plt.subplots(figsize=(92 * MM, 82 * MM))
    oth = sc.location_plot == "Other"
    ax.scatter(sc.PC1[oth], sc.PC2[oth], s=7, c=OTHER, linewidths=0.25, edgecolors="white", zorder=1,
               label=f"Other/unclassified ({oth.sum()})")
    for v in named[::-1]:                                     # largest classes drawn last (on top)
        sel = sc.location_plot == v
        ax.scatter(sc.PC1[sel], sc.PC2[sel], s=9, c=colour[v], linewidths=0.25, edgecolors="white", zorder=2,
                   label=f"{v} ({sel.sum()})")
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(l) for l in sorted(labels, key=lambda t: (t.startswith("Other"), -int(t.split("(")[-1][:-1])))]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], frameon=False, fontsize=5.8, markerscale=1.4,
              loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.3, title="Bait localization (UniProt)",
              title_fontsize=6.2)
    ax.grid(color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=6)

    # axis guides: top loading proteins at each end, written into the axis labels (outside the data)
    def top(pc, sign, k=3):
        sr = load[pc] * sign
        return ", ".join(sr.nlargest(k).index)
    ax.set_xlabel(f"PC1 ({var[0] * 100:.1f}%)\n← {top('PC1', -1)}          {top('PC1', 1)} →", color=INK2,
                  fontsize=6.3, linespacing=1.6)
    ax.set_ylabel(f"PC2 ({var[1] * 100:.1f}%)\n← {top('PC2', -1)}          {top('PC2', 1)} →", color=INK2,
                  fontsize=6.3, linespacing=1.6)
    ax.set_title(f"{len(sc)} bait genes; binary binding profiles ({m.shape[1]:,} proteins)", loc="left",
                 fontsize=6.2, color=INK2)
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/fig_pca_location.{ext}", dpi=400, bbox_inches="tight")
    print(f"PCA: {len(sc)} baits x {m.shape[1]} proteins; variance PC1-4 {np.round(var[:4] * 100, 1)}")
    print(f"silhouette of {len(named)} compartments on PC1-10: {sil:.3f} (permutation mean {np.mean(null):.3f}, P = {p_sil:.3f})")
    print("PC1 +:", top("PC1", 1, 8), "| -:", top("PC1", -1, 8))
    print("PC2 +:", top("PC2", 1, 8), "| -:", top("PC2", -1, 8))
    print(sc.groupby("location_plot")[["PC1", "PC2"]].median().round(3).to_string())


if __name__ == "__main__":
    main()
