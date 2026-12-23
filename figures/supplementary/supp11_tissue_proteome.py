#!/usr/bin/env python
"""Supplementary Figure - the Human Proximity Atlas in the human pan-tissue and pan-cancer proteome (Yue et al., Nature
2026; PXD063370).

 a  fold enrichment of same-group pairs among the top 0.1% most correlated protein pairs per sample set (B4,
    tphp_top_pairs.py): atlas neighbourhood (all; High confidence), atlas compartment, UniProt compartment, CORUM complex
    (upper reference)
 b  fold enrichment against the correlation-rank cut-off, healthy adult tissues, by atlas confidence tier; UniProt dashed
 (all-pairs AUROCs, B1, are in the source data)
 c  relative neighbourhood activity across healthy adult solid tissues (median per tissue)
 d  tumour versus paired non-tumour tissue: median paired difference of relative neighbourhood activity per cancer type;
    dot = FDR < 0.05

Input: Results/TissueProteomePXD063370/ (tphp_atlas_analysis.py)
Output: Results/BaitInteractomes/figures/SuppFig_tissue_application.{pdf,png} + _source_data.xlsx
Usage: python3 supp_tissue_application.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util as _ilu

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402

_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

B = _HPA_ROOT
R = f"{B}/Results/TissueProteomePXD063370"
ATL = f"{B}/Results/BaitInteractomes/integrated/proximity_map/protein_localization_predictions.tsv"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED = nm.INK, nm.INK2, nm.GREY_D
NAVY = nm.NAVY[3]
COMP_ORDER = ["Nucleus", "Nucleolus", "ER / nuclear envelope", "Golgi", "Endosome / lysosome / vesicle", "Plasma membrane / junction", "Mitochondrion",
              "Cytoskeleton / centrosome", "Cytosol / RNA granules"]
CCOL = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
        "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
        "Nucleolus": "#56B4E9", "Golgi": "#882255", "Endosome / lysosome / vesicle": "#AA4499"}
SETS = [("healthy adult", "Healthy adult"), ("fetal", "Fetal"), ("tumour", "Tumour"),
        ("paired non-tumour", "Paired non-tumour")]
TISSUE_NAME = {"Nose-olfactory eplithelium": "olfactory epithelium", "bone union": "bone callus"}
DIV = LinearSegmentedColormap.from_list("div", ["#2166ac", "#92c5de", "#f7f7f7", "#f4a582", "#b2182b"])


def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.5, length=2, width=0.5)


def main():
    nm.rc()
    b1 = pd.read_csv(f"{R}/B1_coherence.tsv", sep="\t")
    tis = pd.read_csv(f"{R}/B2_neighbourhood_by_tissue.tsv", sep="\t", index_col=0)
    b3 = pd.read_csv(f"{R}/B3_tumour_vs_nontumour.tsv", sep="\t")
    a = pd.read_csv(ATL, sep="\t")
    a = a[a.confidence.isin(["High", "Medium", "Low"])]
    comp = a.groupby("component_label").predicted_compartment.agg(lambda s: s.mode()[0])

    # neighbourhood order: by compartment, then by mean tumour shift
    can = b3.pivot(index="neighbourhood", columns="cancer", values="median_diff")
    fdr = b3.pivot(index="neighbourhood", columns="cancer", values="FDR")
    rows = sorted(tis.index, key=lambda k: (COMP_ORDER.index(comp[k]), -can.loc[k].mean()))
    tcols = tis.columns[leaves_list(linkage(tis.loc[rows].T.values, "average", metric="correlation"))]
    ccols = can.columns[leaves_list(linkage(can.loc[rows].T.values, "average", metric="correlation"))]
    T = tis.loc[rows, tcols]
    C = can.loc[rows, ccols]
    F = fdr.loc[rows, ccols]

    fig = plt.figure(figsize=(180 * nm.MM, 170 * nm.MM))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.8, 1.45], left=0.2, right=0.98, top=0.95, bottom=0.115, hspace=0.42)
    top = gs[0].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.55)
    bot = gs[1].subgridspec(1, 3, width_ratios=[T.shape[1], C.shape[1], 9], wspace=0.06)

    # a  fold enrichment among the top 0.1% most correlated pairs
    ax = fig.add_subplot(top[0])
    b4 = pd.read_csv(f"{R}/B4_top_pair_enrichment.tsv", sep="\t")
    groups = [("CORUM complex", "CORUM complex (reference)", "#a9a9a9", "D"),
              ("Atlas neighbourhood, High", "Atlas neighbourhood, High conf.", NAVY, "o"),
              ("Atlas neighbourhood", "Atlas neighbourhood, all", "#6f8fb3", "o"),
              ("Atlas compartment", "Atlas compartment", "#6f8fb3", "s"),
              ("UniProt compartment", "UniProt compartment", "#a9a9a9", "s")]
    y = np.arange(len(SETS))[::-1]
    for (key, lab), yy in zip(SETS, y):
        sub = b4[(b4.set == key) & (b4.top_fraction == 0.001)].set_index("group")
        for j, (g, gl, col, mk) in enumerate(groups):
            face = col if mk == "o" or g == "CORUM complex" else "white"
            ax.scatter(sub.loc[g, "fold"], yy + (2 - j) * 0.13, s=14, marker=mk, facecolor=face, edgecolor=col,
                       lw=0.8, zorder=3, label=gl if yy == y[0] else None)
    ax.axvline(1, color=MUTED, lw=0.5, ls=(0, (2, 2)))
    ax.set_xscale("log")
    ax.set_xlim(0.8, 250)
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100, 200])
    ax.set_xticklabels(["1", "2", "5", "10", "20", "50", "100", "200"])
    ax.minorticks_off()
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lab} ({int(b4[b4.set == k].samples.iloc[0])})" for k, lab in SETS], fontsize=5.5)
    ax.set_ylim(-0.6, len(SETS) - 0.4)
    ax.set_xlabel("Fold enrichment of same-group pairs\namong the top 0.1% most correlated pairs", fontsize=6)
    ax.legend(fontsize=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, borderaxespad=0.2,
              handletextpad=0.3, columnspacing=0.8)
    style(ax)
    nm.letter(fig, ax, "a", dx=-0.2)

    # b  enrichment by correlation rank, healthy adult tissues
    ax = fig.add_subplot(top[1])
    sub = b4[b4.set == "healthy adult"]
    lines = [("Atlas neighbourhood, High", "High", NAVY, "-"), ("Atlas neighbourhood, Medium", "Medium", "#6f8fb3", "-"),
             ("Atlas neighbourhood, Low", "Low", "#c0ccd9", "-"), ("UniProt compartment", "UniProt", "#a9a9a9", "--")]
    for g, gl, col, ls in lines:
        v = sub[sub.group == g].sort_values("top_fraction", ascending=False)
        ax.plot(v.top_fraction * 100, v.fold, color=col, ls=ls, lw=1.2, marker="o", ms=2.5, label=gl)
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_xticks([10, 5, 1, 0.5, 0.1])
    ax.set_xticklabels(["10", "5", "1", "0.5", "0.1"])
    ax.minorticks_off()
    ax.axhline(1, color=MUTED, lw=0.5, ls=(0, (2, 2)))
    ax.set_ylim(0, None)
    ax.set_xlabel("Top % most correlated pairs\n(healthy adult tissues)", fontsize=6)
    ax.set_ylabel("Fold enrichment of\nsame-neighbourhood pairs", fontsize=6)
    ax.legend(title="Atlas confidence", title_fontsize=5, fontsize=5, frameon=False, ncol=4, loc="lower left",
              bbox_to_anchor=(0, 1.0), borderaxespad=0.2, handlelength=1.4, columnspacing=0.8)
    style(ax)
    nm.letter(fig, ax, "b", dx=-0.08)

    # c, d heatmaps
    norm = TwoSlopeNorm(vmin=-0.8, vcenter=0, vmax=0.8)
    axc = fig.add_subplot(bot[0])
    axc.imshow(T.values, aspect="auto", cmap=DIV, norm=norm, interpolation="nearest")
    axc.set_xticks(range(T.shape[1]))
    axc.set_xticklabels([TISSUE_NAME.get(c, c) for c in T.columns], rotation=90, fontsize=5)
    axc.set_yticks(range(len(rows)))
    axc.set_yticklabels(rows, fontsize=5.3)
    for i, k in enumerate(rows):       # compartment colour strip
        axc.add_patch(plt.Rectangle((-1.6, i - 0.5), 0.8, 1, color=CCOL[comp[k]], clip_on=False, lw=0))
    axc.set_xlim(-0.5, T.shape[1] - 0.5)
    axc.set_title("Healthy adult tissues", fontsize=6, color=INK, pad=3)
    axc.tick_params(length=0, colors=INK2)
    axc.tick_params(axis="y", pad=7)
    for sp in axc.spines.values():
        sp.set_visible(False)
    nm.letter(fig, axc, "c", dx=-0.2)

    axd = fig.add_subplot(bot[1])
    im = axd.imshow(C.values, aspect="auto", cmap=DIV, norm=norm, interpolation="nearest")
    yy, xx = np.where(F.values < 0.05)
    axd.scatter(xx, yy, s=1.6, color=INK, lw=0)
    axd.set_xticks(range(C.shape[1]))
    axd.set_xticklabels(C.columns, rotation=90, fontsize=5)
    axd.set_yticks([])
    axd.set_title("Tumour minus paired non-tumour", fontsize=6, color=INK, pad=3)
    axd.tick_params(length=0, colors=INK2)
    for sp in axd.spines.values():
        sp.set_visible(False)
    nm.letter(fig, axd, "d", dx=-0.012)

    pos = axd.get_position()
    cax = fig.add_axes([pos.x1 + 0.02, pos.y1 - 0.2, 0.012, 0.2])
    cb = fig.colorbar(im, cax=cax)
    cb.ax.tick_params(labelsize=5, length=2, width=0.4, colors=INK2)
    cb.outline.set_linewidth(0.4)
    cb.set_label("Relative neighbourhood\nactivity (z)", fontsize=5.5, color=INK2)
    fdr_txt = fig.text(pos.x1 + 0.02, pos.y1 - 0.225, "• FDR < 0.05", fontsize=5, color=INK2, va="top")
    hand = [plt.Rectangle((0, 0), 1, 1, color=CCOL[c]) for c in COMP_ORDER]
    comp_leg = fig.legend(hand, [c.replace(" / ", " /\n") if len(c) > 16 else c for c in COMP_ORDER], fontsize=4.8, frameon=False, loc="upper left", ncol=1, handlelength=0.8,
               bbox_to_anchor=(pos.x1 + 0.012, pos.y1 - 0.26), title="Compartment",
               title_fontsize=5, alignment="left")

    out = f"{FIG}/SuppFig_tissue_application"
    # single-panel files (2026-12-10): a, b, c; d with its colour bar, FDR key and compartment legend
    nm.save_panels(fig, {"a": fig.axes[0], "b": fig.axes[1], "c": axc, "d": [axd, cax, fdr_txt, comp_leg]},
                   out + "_panels", "tissue_application_")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)
    with pd.ExcelWriter(out + "_source_data.xlsx") as xw:
        pd.read_csv(f"{R}/B4_top_pair_enrichment.tsv", sep="\t").to_excel(xw, sheet_name="a_b_top_pair_enrichment", index=False)
        b1.to_excel(xw, sheet_name="all_pairs_AUROC", index=False)
        T.to_excel(xw, sheet_name="c_tissues")
        C.to_excel(xw, sheet_name="d_tumour_minus_NT")
        F.to_excel(xw, sheet_name="d_FDR")
    print(out + ".pdf")


if __name__ == "__main__":
    main()
