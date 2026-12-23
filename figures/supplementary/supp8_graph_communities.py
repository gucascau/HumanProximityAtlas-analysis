#!/usr/bin/env python
"""Supplementary Figure - graph-based communities reproduce the NMF neighbourhoods.

 a  Louvain resolution sweep on the k-nearest-neighbour graph (k = 15): agreement with the 20 NMF components (adjusted
    mutual information, adjusted Rand index) against the number of communities; chosen resolution = 20 communities
 b  NMF neighbourhoods (rows) x Louvain communities (columns): fraction of each neighbourhood's proteins per community
 c  t-SNE of the map coloured by the Louvain community compartment
 d  same compartment in NMF and Louvain, by NMF confidence tier
 e  agreement with UniProt (cross-fitted), HPA and OpenCell imaging by NMF tier, NMF versus Louvain; ticks = permuted
    baselines
 f  agreement of the NMF assignment with imaging when the two methods agree or differ, by tier
 g  robustness: adjusted Rand index to NMF and same-compartment fraction across k (10, 15, 25) and 10 seeds

Input: Results/BaitInteractomes/integrated/graph_communities/ (graph_communities.py)
Output: Results/BaitInteractomes/figures/SuppFig_graph_communities.{pdf,png} + _source_data.xlsx + _panels/
Usage: python3 supp_graph_figure.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import importlib.util as _ilu

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
G = f"{IN}/graph_communities"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED = nm.INK, nm.INK2, nm.GREY_D
NAVY, ORANGE, GREY, LIGHT = nm.NAVY[3], "#D55E00", nm.GREY, "#e4e2dc"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
CCOL = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
        "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
        "Nucleolus": "#56B4E9", "Golgi": "#882255", "Endosome / lysosome / vesicle": "#AA4499"}
TIERS = ["High", "Medium", "Low"]
SHORT = {"Membrane-associated, low specificity (channel baits)": "Membrane-assoc., low specificity",
         "Endosome / lysosome / vesicle": "Endosome / lysosome", "Mito. outer membrane": "Mito. outer memb.", "Mito. inner membrane / IMS": "Mito. inner memb."}
SEQ = LinearSegmentedColormap.from_list("seq", ["#ffffff"] + nm.NAVY)


def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.5, length=2, width=0.5)


def main():
    nm.rc()
    sw = pd.read_csv(f"{G}/resolution_sweep.tsv", sep="\t")
    pp = pd.read_csv(f"{G}/per_protein.tsv", sep="\t")
    agr = pd.read_csv(f"{G}/agreement.tsv", sep="\t")
    dis = pd.read_csv(f"{G}/disagreement_by_tier.tsv", sep="\t")
    cons = pd.read_csv(f"{G}/consensus.tsv", sep="\t")
    sk = pd.read_csv(f"{G}/seeds_k.tsv", sep="\t")
    ts = pd.read_csv(f"{IN}/proximity_map/tsne_coordinates.tsv", sep="\t", index_col=0)
    summ = open(f"{G}/summary.txt").read()

    fig = plt.figure(figsize=(180 * nm.MM, 150 * nm.MM))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1], hspace=0.42, left=0.06, right=0.985, top=0.95, bottom=0.07)
    r1 = gs[0].subgridspec(1, 3, wspace=0.95, width_ratios=[0.7, 1.4, 1.1])
    r2 = gs[1].subgridspec(1, 4, wspace=0.6, width_ratios=[0.6, 1.5, 1.0, 0.8])

    # a  resolution sweep
    ax = fig.add_subplot(r1[0])
    s = sw.groupby("communities_ge10")[["AMI_vs_NMF", "ARI_vs_NMF"]].max().reset_index()
    ax.plot(s.communities_ge10, s.AMI_vs_NMF, "-o", color=NAVY, ms=2.5, lw=1, label="AMI")
    ax.plot(s.communities_ge10, s.ARI_vs_NMF, "-o", color=nm.NAVY[1], ms=2.5, lw=1, label="ARI")
    ax.axvline(20, color=ORANGE, lw=0.7, ls="--")
    ax.text(21, 0.03, "20 = NMF k", color=ORANGE, fontsize=5, va="bottom")
    ax.set_xscale("log")
    ax.set_xticks([3, 10, 20, 50, 100])
    ax.set_xticklabels(["3", "10", "20", "50", "100"])
    ax.set_xlabel("Louvain communities (≥ 10 proteins)", fontsize=5.8, color=INK2)
    ax.set_ylabel("Agreement with NMF components", fontsize=5.8, color=INK2)
    ax.set_ylim(0, 0.6)
    ax.legend(fontsize=5, frameon=False, loc="upper left")
    style(ax)
    ax.set_title("a  Resolution sweep", **TL)

    # b  contingency
    ax = fig.add_subplot(r1[1])
    ct = pd.crosstab(pp.nmf_label, pp.louvain_community)
    frac = ct.div(ct.sum(axis=1), axis=0)
    rows = frac.idxmax(axis=1).sort_values().index           # rows ordered by their best community
    best = frac.loc[rows].values.argmax(axis=1)
    cols = list(dict.fromkeys(frac.columns[best]))
    cols += [c for c in frac.columns if c not in cols]
    f2 = frac.loc[rows, cols]
    im = ax.imshow(f2.values, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([SHORT.get(r, r) for r in rows], fontsize=4.6)
    lc = pp.groupby("louvain_community").louvain_compartment.first()
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"L{c + 1}" for c in cols], fontsize=4.4, rotation=90)
    for j, c in enumerate(cols):
        ax.add_patch(plt.Rectangle((j - 0.5, -1.6), 1, 0.8, color=CCOL.get(lc[c], LIGHT), clip_on=False, lw=0))
    ax.set_ylim(len(rows) - 0.5, -1.7)
    ax.tick_params(length=0, colors=INK2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("Louvain community (bar = compartment)", fontsize=5.8, color=INK2)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.ax.tick_params(labelsize=5, length=2, colors=INK2)
    cb.outline.set_visible(False)
    cb.set_label("Fraction of neighbourhood", fontsize=5.5, color=INK2)
    ari = float(summ.split("ARI vs NMF ")[1].split(";")[0])
    ami = float(summ.split("AMI ")[1].split("\n")[0])
    ax.set_title(f"b  NMF neighbourhoods vs Louvain communities (ARI {ari:.2f}, AMI {ami:.2f})", **TL)
    axb, cbb = ax, cb.ax

    # c  t-SNE coloured by Louvain compartment
    ax = fig.add_subplot(r1[2])
    d = pp.set_index("protein").join(ts)
    col = d.louvain_compartment.map(lambda c: CCOL.get(c, LIGHT))
    ax.scatter(d.tSNE1, d.tSNE2, s=0.4, c=col, lw=0, rasterized=True)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_aspect("equal")
    hs = [plt.Line2D([], [], marker="o", ls="", ms=2.5, color=v, label=SHORT.get(k, k).replace(" / ", "/"))
          for k, v in CCOL.items() if k in set(d.louvain_compartment)]
    ax.legend(handles=hs, fontsize=4.6, frameon=False, loc="upper left", bbox_to_anchor=(-0.22, -0.06), ncol=2,
              handletextpad=0.2, labelspacing=0.3, columnspacing=0.6)
    ax.set_title("c  Map coloured by Louvain", **TL)
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.5, 1.0, "t-SNE of the NMF map (Fig. 4a)", transform=ax.transAxes, ha="center", va="bottom",
                fontsize=5, color=MUTED)

    # d  same compartment by tier
    ax = fig.add_subplot(r2[0])
    x = np.arange(3)
    v = dis.set_index("tier").loc[TIERS, "same_compartment"] * 100
    ax.bar(x, v, color=[nm.NAVY[3], nm.NAVY[2], nm.NAVY[1]], width=0.65)
    for xi, vi in zip(x, v):
        ax.text(xi, vi + 1.5, f"{vi:.0f}", ha="center", va="bottom", fontsize=5.2, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels(TIERS, fontsize=5.5)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Same compartment (%)", fontsize=5.8, color=INK2)
    ax.set_xlabel("NMF confidence", fontsize=5.8, color=INK2)
    style(ax)
    ax.set_title("d  Concordance", **TL)

    # e  agreement by tier, three references
    sub = r2[1].subgridspec(1, 3, wspace=0.12)
    refs = ["UniProt (cross-fitted)", "HPA imaging", "OpenCell imaging"]
    order = ["all"] + TIERS
    e_axes = []
    for i, ref in enumerate(refs):
        ax = fig.add_subplot(sub[i])
        a = agr[agr.reference == ref].set_index("tier").loc[order]
        xx = np.arange(len(order))
        for off, mcol, c, bcol in ((-0.15, "NMF", NAVY, "NMF_baseline"), (0.15, "Louvain", ORANGE, "Louvain_baseline")):
            ax.scatter(xx + off, a[mcol] * 100, s=9, color=c, zorder=3, lw=0, label=mcol)
            ax.scatter(xx + off, a[bcol] * 100, s=9, marker="_", color=GREY, zorder=2, lw=0.8)
        for xi, (_, r) in zip(xx, a.iterrows()):
            if r.ci_lo > 0 or r.ci_hi < 0:
                ax.text(xi, max(r.NMF, r.Louvain) * 100 + 3, "*", ha="center", fontsize=6, color=INK2)
        ax.set_xticks(xx)
        ax.set_xticklabels(["All", "High", "Med.", "Low"], fontsize=5, rotation=45)
        ax.set_ylim(20, 100)
        ax.text(0.5, 1.02, ref.replace(" (cross-fitted)", " (cross-fit)").replace(" imaging", ""),
                transform=ax.transAxes, ha="center", va="bottom", fontsize=5.5, color=INK2)
        style(ax)
        if i == 0:
            ax.set_ylabel("Agreement (%)", fontsize=5.8, color=INK2)
            ax.legend(fontsize=5, frameon=False, loc="lower left", handletextpad=0.1)
        else:
            ax.set_yticklabels([])
        e_axes.append(ax)
    e_axes[0].set_title("e  Agreement with references, by NMF tier", **TL)
    e_axes[0].text(-0.05, 1.12, "", transform=e_axes[0].transAxes)

    # f  consensus
    ax = fig.add_subplot(r2[2])
    xx = np.arange(3)
    w = 0.2
    for j, (ref, cons_lab, c, off) in enumerate([("HPA imaging", "methods agree", NAVY, -1.5),
                                                  ("HPA imaging", "methods differ", nm.NAVY[1], -0.5),
                                                  ("OpenCell imaging", "methods agree", "#0b6e4f", 0.5),
                                                  ("OpenCell imaging", "methods differ", "#8fd1b6", 1.5)]):
        q = cons[(cons.reference == ref) & (cons.consensus == cons_lab)].set_index("tier").loc[TIERS]
        ax.bar(xx + off * w, q.NMF * 100, width=w, color=c,
               label=f"{ref.split()[0]}, {cons_lab.replace('methods ', '')}")
        ax.errorbar(xx + off * w, q.NMF * 100, yerr=[(q.NMF - q.NMF_lo) * 100, (q.NMF_hi - q.NMF) * 100],
                    fmt="none", ecolor=INK2, elinewidth=0.5, capsize=0)
    ax.set_xticks(xx)
    ax.set_xticklabels(TIERS, fontsize=5.5)
    ax.set_ylim(0, 100)
    ax.set_ylabel("NMF assignment agrees (%)", fontsize=5.8, color=INK2)
    ax.set_xlabel("NMF confidence", fontsize=5.8, color=INK2)
    ax.legend(fontsize=4.6, frameon=False, loc="lower left", bbox_to_anchor=(0, 0.99), ncol=2, columnspacing=0.6,
              handlelength=1, borderaxespad=0)
    style(ax)
    ax.set_title("f  NMF and Louvain agree", **TL, pad=14)

    # g  robustness
    ax = fig.add_subplot(r2[3])
    ks = [10, 15, 25]
    rng = np.random.default_rng(0)
    for i, k in enumerate(ks):
        q = sk[sk.k == k]
        ax.scatter(i - 0.12 + rng.uniform(-0.05, 0.05, len(q)), q.ARI_vs_NMF, s=5, color=nm.NAVY[1], lw=0,
                   label="ARI to NMF" if i == 0 else None)
        ax.scatter(i + 0.12 + rng.uniform(-0.05, 0.05, len(q)), q.same_compartment_as_NMF, s=5, color=NAVY, lw=0,
                   label="same compartment" if i == 0 else None)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"k = {k}" for k in ks], fontsize=5.2)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Value (10 seeds)", fontsize=5.8, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, loc="upper left", handletextpad=0.1, bbox_to_anchor=(0, 1.08))
    style(ax)
    ax.set_title("g  Robustness", **TL)

    panels = nm.retrofit_letters(fig)
    panels["b"] = [axb, cbb]
    panels["e"] = e_axes
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_graph_communities.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/SuppFig_graph_communities_panels", "graph_")
    with pd.ExcelWriter(f"{FIG}/SuppFig_graph_communities_source_data.xlsx") as xw:
        sw.to_excel(xw, "a_resolution_sweep", index=False)
        f2.to_excel(xw, "b_contingency_fraction")
        d.reset_index()[["protein", "tSNE1", "tSNE2", "louvain_community", "louvain_compartment", "nmf_label",
                         "nmf_compartment", "confidence"]].to_excel(xw, "c_tsne_louvain", index=False)
        dis.to_excel(xw, "d_concordance_by_tier", index=False)
        agr.to_excel(xw, "e_agreement", index=False)
        cons.to_excel(xw, "f_consensus", index=False)
        sk.to_excel(xw, "g_seeds_k", index=False)
    print("saved")


if __name__ == "__main__":
    main()
