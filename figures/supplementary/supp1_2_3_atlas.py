#!/usr/bin/env python3
"""Supplementary Figures 1-3 for the atlas (main Fig. 4), drawn from the analysis tables in the Nature Methods style
of Figs 2-4 (figures/nm_style.py): 183 mm wide, Arial 5-7 pt, bold lowercase letters, no in-panel titles.
Replaces the PNG assembly of ed_atlas_figures.py for these three pages.

SuppFig_atlas_maps         a bait x binding-protein matrix (representative comparison per bait gene; proteins bound by
                             >= 10 baits); bait clusters in the order of Fig. 4d
                           b bait x bait Jaccard similarity of binding-protein sets, same order
                           c bait function classes x the marker binding proteins of Fig. 4d (fraction of baits binding)
SuppFig_atlas_technology   a localization of binding proteins for the 9 baits profiled with two labelling enzymes
                           b log2 fold changes of proteins tested with both enzymes, per bait
SuppFig_atlas_core         a top core binding proteins per bait compartment
                           b-e core, recurrent and context-specific binding proteins for baits with >= 4 comparisons
                           f broadly bound proteins (>= 25% of projects) across comparisons
Calls: adj. P <= 0.05, log2FC > 0.25 and >= 3 intensity methods (ProxLabToolkit default).
Usage: python3 supp_atlas_nm.py      Output: Results/BaitInteractomes/figures/SuppFig_atlas_*.{pdf,png}, *_panels/,
                                             *_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
S = f"{_CODE}"
CRAP = f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/crapome-matrix-v1.txt"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


nm = _load("nm_style", f"{_CODE}/figures/nm_style.py")
mk = _load("cluster_markers", f"{S}/figures/panels/plot_fig1c_cluster_markers.py")      # cluster names and display order (Fig. 4d)
DROP = {"PXD058982"}
MIN_METHODS = 3
BLUE = LinearSegmentedColormap.from_list("b", ["#eeeeec", "#b3cbea", "#5b8fd0", "#184f95"])   # as Fig. 4d
BIN = ListedColormap(["#ffffff", "#184f95"])
STATE = ListedColormap(["#ffffff", "#e8e7e2", "#184f95"])       # not quantified, quantified not called, called
OTHER = "#d3d1c7"
# compartments: Okabe-Ito, as in the Hein 2025 figures
LOC = {"Nucleus": "#0072B2", "Cytoplasm": "#E69F00", "Plasma membrane/junction": "#D55E00",
       "Endoplasmic reticulum": "#009E73", "Mitochondrion": "#CC79A7", "Endosome/lysosome": "#56B4E9",
       "Golgi": "#882255", "Cytoskeleton": "#DDCC77"}
LOC_SHORT = {"Plasma membrane/junction": "Plasma membrane", "Endoplasmic reticulum": "ER",
             "Endosome/lysosome": "Endosome/lysosome"}
FUN_COLS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#882255", "#DDCC77"]
COLL = {"PLStream": nm.NAVY[3], "ProxLabelTest": nm.NAVY[1], "PLStream_curated": "#E69F00", "WT1Proximity": "#D55E00"}
COLL_NAME = {"PLStream": "PLStream", "ProxLabelTest": "ProxLabelTest", "PLStream_curated": "PLStream (curated)",
             "WT1Proximity": "WT1 (this study)"}
FAM = mk_family = _load("baits_by_function", f"{S}/figures/panels/plot_fig1c_baits_by_function.py").FAMILY
FAM_COL = {"Mitochondria": "#CC79A7", "ER": "#009E73", "Endolysosome / plasma membrane": "#D55E00",
           "Cytoskeleton/centrosome": "#DDCC77", "RNA granules / RNA-binding": "#E69F00", "Nucleus": "#0072B2",
           "Mixed / low specificity": OTHER}


def loc_col(v):
    return LOC.get(v, OTHER)


def calls(long):
    return (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)


def cbar(fig, ax, im, label, ticks, x=0.012, frac=0.35):
    bb = ax.get_position()
    cax = fig.add_axes([bb.x1 + x, bb.y1 - bb.height * frac, 0.008, bb.height * frac])
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.set_label(label, fontsize=5.5)
    cb.ax.tick_params(labelsize=5, length=1.5, width=0.4)
    cb.outline.set_visible(False)
    return cax


def strip(ax, colours, orient="v"):
    """One-column (v) or one-row (h) colour strip."""
    arr = np.array([matplotlib.colors.to_rgb(c) for c in colours])
    ax.imshow(arr[:, None, :] if orient == "v" else arr[None, :, :], aspect="auto", interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def keys(ax, items, ncol=1, loc="upper left", anchor=(1.0, 1.0), title=None, marker="s"):
    h = [Line2D([], [], marker=marker, ls="", color=c, markersize=3.5, label=l, markeredgecolor=nm.GREY_D if c in ("#ffffff", "white") else c,
                markeredgewidth=0.4) for l, c in items]
    ax.legend(handles=h, fontsize=5, frameon=False, loc=loc, bbox_to_anchor=anchor, ncol=ncol, handletextpad=0.2,
              borderaxespad=0, labelspacing=0.3, columnspacing=0.8, title=title, title_fontsize=5.5,
              alignment="left")


# --------------------------------------------------------------------------------------------- Supplementary Fig. 1
def maps():
    cl = pd.read_csv(f"{IN}/heatmap/bait_clusters.tsv", sep="\t").set_index("bait_gene")
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    b = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t", usecols=["comparison_id", "bait_gene", "prey"])
    b = b[b.comparison_id.isin(rep.comparison_id) & b.bait_gene.isin(cl.index)]
    m = pd.crosstab(b.bait_gene, b.prey).clip(upper=1).reindex(cl.index, fill_value=0)
    order_cl = [c for c, _ in mk.CLUSTERS]
    names = dict(mk.CLUSTERS)
    baits = []
    for c in order_cl:                                    # within a cluster: average-linkage Jaccard leaf order
        g = cl.index[cl.cluster == c]
        sub = m.loc[g]
        if len(g) > 2 and (sub.sum(axis=1) > 0).all():
            g = g[leaves_list(linkage(pdist(sub.values.astype(bool), "jaccard"), "average"))]
        baits += list(g)
    m = m.loc[baits]
    prot = m.columns[m.sum() >= 10]
    frac = m[prot].groupby(cl.cluster.reindex(baits).values).mean()
    best = frac.idxmax()
    pord = sorted(prot, key=lambda p: (order_cl.index(best[p]), -frac.loc[best[p], p]))
    mat = m[pord]
    X = m.values.astype(bool)
    inter = X.astype(int) @ X.T.astype(int)
    size = X.sum(axis=1)
    jac = inter / np.maximum(size[:, None] + size[None, :] - inter, 1)
    np.fill_diagonal(jac, np.nan)

    hm = pd.read_csv(f"{FIG}/fig1c_cluster_markers_source_data.tsv", sep="\t", index_col=0)
    fn = cl.function_class.reindex(m.index)
    big = fn.value_counts()
    keep = big.index[(big >= 7) & ~big.index.isin(["Other/unclassified", "Not in UniProt"])]
    fn2 = fn.where(fn.isin(keep), "Other / small classes")
    fm = m.reindex(columns=hm.columns, fill_value=0).groupby(fn2).mean()
    nfn = fn2.value_counts()
    fm = fm.loc[[k for k in nfn.index if k != "Other / small classes"] + ["Other / small classes"]]

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 172 * nm.MM))
    top = fig.add_gridspec(1, 2, left=0.08, right=0.8, top=0.966, bottom=0.481, width_ratios=[1.45, 1], wspace=0.28)
    # a
    ga = top[0].subgridspec(1, 2, width_ratios=[0.035, 1], wspace=0.02)
    sa = fig.add_subplot(ga[0])
    ax_a = fig.add_subplot(ga[1])
    fams = cl.cluster.reindex(baits).map(FAM)
    strip(sa, [FAM_COL[f] for f in fams])
    ax_a.imshow(mat.values, aspect="auto", cmap=BIN, interpolation="nearest", rasterized=True)
    bounds = np.cumsum([sum(cl.cluster.reindex(baits) == c) for c in order_cl])[:-1]
    for y in bounds:
        ax_a.axhline(y - 0.5, color=nm.GREY_D, lw=0.3)
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    ax_a.set_xlabel(f"{mat.shape[1]:,} binding proteins (bound by ≥ 10 baits)")
    sa.set_ylabel(f"{mat.shape[0]} bait genes (15 clusters)")
    for sp in ax_a.spines.values():
        sp.set_linewidth(0.4)
    # b
    gb = top[1].subgridspec(1, 2, width_ratios=[0.05, 1], wspace=0.02)
    sb = fig.add_subplot(gb[0])
    ax_b = fig.add_subplot(gb[1])
    strip(sb, [FAM_COL[f] for f in fams])
    im_b = ax_b.imshow(jac, aspect="auto", cmap=BLUE, vmin=0, vmax=0.4, interpolation="nearest", rasterized=True)
    for y in bounds:
        ax_b.axhline(y - 0.5, color="white", lw=0.3)
        ax_b.axvline(y - 0.5, color="white", lw=0.3)
    ax_b.set_xticks([])
    ax_b.set_yticks([])
    ax_b.set_xlabel("Bait genes (same order)")
    for sp in ax_b.spines.values():
        sp.set_linewidth(0.4)
    keys(ax_b, [(k, v) for k, v in FAM_COL.items()], anchor=(1.03, 0.62), title="Bait cluster family")

    # c
    gc = fig.add_gridspec(1, 1, left=0.2, right=0.9, top=0.392, bottom=0.139)
    ax_c = fig.add_subplot(gc[0])
    im_c = ax_c.imshow(fm.values, aspect="auto", cmap=BLUE, vmin=0, vmax=1, interpolation="nearest")
    ax_c.set_yticks(range(len(fm)))
    ax_c.set_yticklabels([f"{i} ({nfn[i]})" for i in fm.index], fontsize=5.5)
    ax_c.set_xticks(range(fm.shape[1]))
    ax_c.set_xticklabels(fm.columns, rotation=90, fontsize=4.6)
    for k in range(5, fm.shape[1], 5):
        ax_c.axvline(k - 0.5, color="white", lw=0.6)
    ax_c.tick_params(length=0, pad=1)
    for sp in ax_c.spines.values():
        sp.set_visible(False)

    fig.canvas.draw()
    cax_b = cbar(fig, ax_b, im_b, "Jaccard index", [0, 0.2, 0.4], frac=0.3)
    cax_c = cbar(fig, ax_c, im_c, "Fraction of\nbaits binding", [0, 0.5, 1], frac=0.6)
    nm.letter(fig, sa, "a", dx=-0.05, dy=0.008)
    nm.letter(fig, sb, "b", dx=-0.02, dy=0.008)
    nm.letter(fig, ax_c, "c", dx=-0.19, dy=0.01)
    save(fig, "SuppFig_atlas_maps", {"a": [sa, ax_a], "b": [sb, ax_b, cax_b], "c": [ax_c, cax_c]})
    with pd.ExcelWriter(f"{FIG}/SuppFig_atlas_maps_source_data.xlsx") as xw:
        cl.reindex(baits).assign(cluster_name=lambda d: d.cluster.map(names)).to_excel(xw, sheet_name="a_b_bait_order")
        mat.T.to_csv(f"{FIG}/SuppFig_atlas_maps_a_matrix.tsv.gz", sep="\t")
        fm.to_excel(xw, sheet_name="c_function_x_markers")
    return dict(baits=len(baits), proteins=mat.shape[1], function_rows=len(fm))


# --------------------------------------------------------------------------------------------- Supplementary Fig. 2
def technology():
    rep = pd.read_csv(f"{IN}/technology_comparison/representative_comparisons.tsv", sep="\t")
    pairs = pd.read_csv(f"{IN}/technology_comparison/technology_pairs_summary.tsv", sep="\t")
    tests = pd.read_csv(f"{IN}/technology_comparison/technology_composition_tests.tsv", sep="\t")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected",
                                "n_methods_hit"])
    long = long[long.comparison_id.isin(rep.comparison_id) & (long.prey != long.bait_gene)]
    long["call"] = calls(long)
    long["loc"] = long.prey.map(ann.location_class)
    pairs = pairs.sort_values("logFC_spearman", ascending=False) if "logFC_spearman" in pairs else pairs
    rep = rep.set_index("comparison_id")

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 120 * nm.MM))
    ga = fig.add_gridspec(1, 1, left=0.2, right=0.42, top=0.9, bottom=0.08)
    gb = fig.add_gridspec(3, 3, left=0.56, right=0.99, top=0.9, bottom=0.08, hspace=0.55, wspace=0.42)
    ax_a = fig.add_subplot(ga[0])
    rows, ylab, y = [], [], 0
    classes = list(LOC)
    for p in pairs.itertuples():
        for side in ("A", "B"):
            tech = getattr(p, f"tech_{side}")
            pxd = getattr(p, f"PXD_{side}")
            cid = rep.index[(rep.bait_gene == p.bait_gene) & (rep.technology == tech) & (rep.PXD_ID == pxd)]
            d = long[long.comparison_id.isin(cid) & long.call]
            comp = d["loc"].where(d["loc"].isin(classes), "Other").value_counts(normalize=True)
            left = 0
            for c in classes + ["Other"]:
                v = comp.get(c, 0)
                ax_a.barh(-y, v, left=left, height=0.8, color=LOC.get(c, OTHER), lw=0)
                left += v
            t = tests[(tests.bait_gene == p.bait_gene) & (tests.kind == "localization") & (tests.BH <= 0.05)]
            if side == "B" and len(t):          # asterisk under the classes whose share differs
                left = 0
                for c in classes + ["Other"]:
                    v = comp.get(c, 0)
                    if c in set(t.cls):
                        ax_a.text(left + v / 2, -y - 0.55, "*", ha="center", va="top", fontsize=6)
                    left += v
            rows.append(dict(bait=p.bait_gene, technology=tech, PXD=pxd, n=len(d), **comp.to_dict()))
            ylab.append((-y, f"{p.bait_gene} {tech} ({len(d)})"))
            y += 1
        y += 0.7
    ax_a.set_yticks([v for v, _ in ylab])
    ax_a.set_yticklabels([t for _, t in ylab], fontsize=5)
    ax_a.set_xlim(0, 1)
    ax_a.set_ylim(-y + 0.5, 0.8)
    ax_a.set_xlabel("Share of binding proteins")
    ax_a.tick_params(axis="y", length=0)
    nm.clean(ax_a)
    keys(ax_a, [(LOC_SHORT.get(k, k), v) for k, v in LOC.items()] + [("Other", OTHER)], loc="lower left",
         anchor=(-0.8, 1.01), ncol=3)

    axes_b, sdat = [], []
    for k, p in enumerate(pairs.itertuples()):
        ax = fig.add_subplot(gb[k // 3, k % 3])
        ca = rep.index[(rep.bait_gene == p.bait_gene) & (rep.technology == p.tech_A) & (rep.PXD_ID == p.PXD_A)]
        cb_ = rep.index[(rep.bait_gene == p.bait_gene) & (rep.technology == p.tech_B) & (rep.PXD_ID == p.PXD_B)]
        da = long[long.comparison_id.isin(ca)].drop_duplicates("prey").set_index("prey")
        db = long[long.comparison_id.isin(cb_)].drop_duplicates("prey").set_index("prey")
        j = da[["max_logFC", "call"]].join(db[["max_logFC", "call"]], lsuffix="_A", rsuffix="_B", how="inner")
        st = np.select([j.call_A & j.call_B, j.call_A, j.call_B], ["both", "A", "B"], "none")
        colmap = {"none": "#d9d8d3", "A": "#E69F00", "B": "#56B4E9", "both": nm.NAVY[3]}
        for s_ in ("none", "A", "B", "both"):
            q = j[st == s_]
            ax.scatter(q.max_logFC_A, q.max_logFC_B, s=1.5 if s_ == "none" else 2.5, color=colmap[s_], lw=0,
                       rasterized=True, zorder=1 if s_ == "none" else 2)
        for f in (ax.axvline, ax.axhline):
            f(0.25, color=nm.GREY_D, lw=0.4, ls=(0, (2, 2)))
        rho = spearmanr(j.max_logFC_A, j.max_logFC_B).statistic
        ax.text(0.03, 0.97, f"{p.bait_gene}{'*' if p.same_study else ''}\nρ = {rho:.2f}", transform=ax.transAxes,
                va="top", fontsize=5.5)
        ax.set_xlabel(f"{p.tech_A} log2FC", fontsize=5.5, labelpad=1)
        ax.set_ylabel(f"{p.tech_B} log2FC", fontsize=5.5, labelpad=1)
        ax.tick_params(labelsize=5)
        nm.clean(ax)
        axes_b.append(ax)
        sdat.append(j.assign(bait=p.bait_gene, status=st).reset_index())
    keys(axes_b[0], [("Called with both", nm.NAVY[3]), ("x-axis enzyme only", "#E69F00"),
                     ("y-axis enzyme only", "#56B4E9"), ("Neither", "#d9d8d3")], loc="lower left",
         anchor=(0, 1.08), ncol=4, marker="o")
    nm.letter(fig, ax_a, "a", dx=-0.19, dy=0.075)
    nm.letter(fig, axes_b[0], "b", dx=-0.055, dy=0.045)
    save(fig, "SuppFig_atlas_technology", {"a": ax_a, "b": axes_b})
    with pd.ExcelWriter(f"{FIG}/SuppFig_atlas_technology_source_data.xlsx") as xw:
        pd.DataFrame(rows).to_excel(xw, sheet_name="a_localization", index=False)
        tests.to_excel(xw, sheet_name="a_tests", index=False)
        pd.concat(sdat).to_excel(xw, sheet_name="b_logFC", index=False)
        pairs.to_excel(xw, sheet_name="pairs", index=False)
    return dict(pairs=len(pairs))


# --------------------------------------------------------------------------------------------- Supplementary Fig. 3
def core():
    hm = pd.read_csv(f"{FIG}/fig_compartment_core_source_data.tsv", sep="\t", index_col=0)
    lst = pd.read_csv(f"{IN}/compartment_core/compartment_core_list.tsv", sep="\t")
    nb = lst.groupby("compartment").agg(n_baits=("n_compartment_baits", "first"), n_core=("protein", "size"))
    sm = pd.read_csv(f"{IN}/bait_comparison_changes/core_periphery_summary.tsv", sep="\t").set_index("bait_gene")
    pp = pd.read_csv(f"{IN}/bait_comparison_changes/core_periphery_proteins.tsv", sep="\t")
    sm = sm.sort_values("n_comparisons", ascending=False)
    bm = pd.read_csv(f"{IN}/shared_binding/heatmap_broad_binding_proteins_matrix.tsv", sep="\t", index_col=0)
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").set_index("comparison_id")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    bind = bm == 2
    bm = bm.loc[bind.any(axis=1), bind.any(axis=0)]
    bind = bm == 2
    ro = leaves_list(linkage(pdist(bind.values, "jaccard"), "average"))
    co = leaves_list(linkage(pdist(bind.values.T, "jaccard"), "average"))
    bm = bm.iloc[ro, co]
    crap = pd.read_csv(CRAP, sep="\t")
    ctrl = (crap.groupby("GENE").NUM_EXPT.max() / (crap.shape[1] - 4)).reindex(bm.index).fillna(0)

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 215 * nm.MM))
    # a
    ga = fig.add_gridspec(1, 1, left=0.2, right=0.92, top=0.975, bottom=0.83)
    ax_a = fig.add_subplot(ga[0])
    im_a = ax_a.imshow(hm.values.astype(float), aspect="auto", cmap=BLUE, vmin=0, vmax=1, interpolation="nearest")
    ax_a.set_yticks(range(len(hm)))
    ax_a.set_yticklabels([f"{LOC_SHORT.get(c, c)} ({nb.loc[c, 'n_baits']}; {nb.loc[c, 'n_core']})" if c in nb.index
                          else c for c in hm.index], fontsize=5.5)
    ax_a.set_xticks(range(hm.shape[1]))
    ax_a.set_xticklabels(hm.columns, rotation=90, fontsize=4.8)
    for k in range(8, hm.shape[1], 8):
        ax_a.axvline(k - 0.5, color="white", lw=0.7)
    ax_a.tick_params(length=0, pad=1)
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    # b-d
    gm = fig.add_gridspec(1, 3, left=0.1, right=0.97, top=0.73, bottom=0.6, wspace=0.55, width_ratios=[1.3, 0.8, 1])
    ax_b = fig.add_subplot(gm[0])
    ccol = {"core": nm.NAVY[3], "recurrent": nm.NAVY[1], "context-specific": OTHER}
    y = np.arange(len(sm))[::-1]
    cnt = pp.groupby(["bait_gene", "cls"]).size().unstack(fill_value=0).reindex(sm.index)
    shr = cnt.div(cnt.sum(axis=1), axis=0)
    left = np.zeros(len(sm))
    for c in ccol:
        ax_b.barh(y, shr[c].values, left=left, color=ccol[c], height=0.68, lw=0, label=c.capitalize())
        left += shr[c].values
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([f"{g} ({sm.loc[g, 'n_comparisons']})" for g in sm.index], fontsize=5.5)
    ax_b.set_xlim(0, 1)
    ax_b.set_xlabel("Share of binding proteins")
    ax_b.legend(fontsize=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, handlelength=0.9,
                handletextpad=0.3, columnspacing=0.8, borderaxespad=0.2)
    nm.clean(ax_b)
    ax_c = fig.add_subplot(gm[1])
    for g in sm.index:
        ax_c.plot([0, 1], [sm.loc[g, "median_logFC_core"], sm.loc[g, "median_logFC_periphery"]], color=nm.GREY,
                  lw=0.6, zorder=1)
        ax_c.scatter([0], [sm.loc[g, "median_logFC_core"]], s=8, color=nm.NAVY[3], lw=0, zorder=2)
        ax_c.scatter([1], [sm.loc[g, "median_logFC_periphery"]], s=8, color=nm.GREY_F, lw=0, zorder=2)
        ax_c.text(-0.08, sm.loc[g, "median_logFC_core"], g, ha="right", va="center", fontsize=5)
    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels(["Core", "Periphery"])
    ax_c.set_xlim(-0.7, 1.3)
    ax_c.set_ylabel("Median log2FC")
    nm.clean(ax_c)
    ax_d = fig.add_subplot(gm[2])
    x = np.arange(len(sm))
    ax_d.bar(x - 0.19, sm.any_support_core * 100, 0.36, color=nm.NAVY[3], lw=0, label="Core")
    ax_d.bar(x + 0.19, sm.any_support_periphery * 100, 0.36, color=nm.GREY, lw=0, label="Periphery")
    for xi, g in zip(x, sm.index):
        if pd.isna(sm.loc[g, "any_support_core"]) or (sm.loc[g, ["any_support_core", "any_support_periphery"]].max() < 0.01):
            ax_d.text(xi, 2, "n/a", ha="center", va="bottom", fontsize=5, color=nm.INK2)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(sm.index, rotation=45, ha="right", rotation_mode="anchor", fontsize=5.5)
    ax_d.set_ylim(0, 100)
    ax_d.set_ylabel("Published support (%)")
    ax_d.legend(fontsize=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handlelength=0.9,
                handletextpad=0.3, borderaxespad=0.2)
    nm.clean(ax_d)
    # e: top core interactors (text)
    ge = fig.add_gridspec(1, 1, left=0.1, right=0.97, top=0.535, bottom=0.45)
    ax_e = fig.add_subplot(ge[0])
    ax_e.axis("off")
    lines = []
    for i, g in enumerate(sm.index):
        cp = pp[(pp.bait_gene == g) & (pp.cls == "core")].sort_values("median_logFC", ascending=False)
        names = ", ".join(f"{r.prey}{'*' if r.independent_support else ''}" for r in cp.head(12).itertuples())
        yy = 1 - i / max(len(sm) - 1, 1)
        ax_e.text(0, yy, f"{g} [{len(cp)}]", fontsize=5.5, fontweight="bold", va="center", transform=ax_e.transAxes)
        ax_e.text(0.1, yy, names, fontsize=5.5, va="center", transform=ax_e.transAxes)
        lines.append(dict(bait=g, n_core=len(cp), top_core=names))
    # f: broadly bound proteins
    gf = fig.add_gridspec(1, 3, left=0.08, right=0.78, top=0.39, bottom=0.02, width_ratios=[0.012, 0.012, 1],
                          wspace=0.01)
    s1 = fig.add_subplot(gf[0])
    s2 = fig.add_subplot(gf[1])
    ax_f = fig.add_subplot(gf[2])
    fun = bm.index.map(ann.function_class).fillna("Other/unclassified")
    fv = pd.Series(fun).value_counts()
    ftop = [f for f in fv.index if f not in ("Other/unclassified", "Not in UniProt")][:8]
    fc = dict(zip(ftop, FUN_COLS))
    strip(s1, [fc.get(f, OTHER) for f in fun])
    greys = plt.get_cmap("Greys")
    strip(s2, [greys(0.15 + 0.8 * v) for v in ctrl.values])
    ax_f.imshow(bm.values, aspect="auto", cmap=STATE, vmin=0, vmax=2, interpolation="nearest", rasterized=True)
    ax_f.set_yticks([])
    ax_f.set_xticks([])
    bl = summ.reindex(bm.columns).bait_gene.map(ann.location_class)
    ax_f.set_xlabel(f"{bm.shape[1]} bait comparisons ({summ.reindex(bm.columns).bait_gene.nunique()} bait genes)")
    s1.set_ylabel(f"{bm.shape[0]} broadly bound proteins")
    s2.set_xlabel("")
    for sp in ax_f.spines.values():
        sp.set_linewidth(0.4)
    bbf = ax_f.get_position()
    sl = fig.add_axes([bbf.x0, bbf.y1 + 0.004, bbf.width, 0.008])
    strip(sl, [loc_col(v) for v in bl], orient="h")
    keys(ax_f, [("Called", "#184f95"), ("Quantified, not called", "#e8e7e2"), ("Not quantified", "#ffffff")],
         anchor=(1.01, 1.0), title="Cell")
    ax_f.add_artist(ax_f.get_legend())
    keys(ax_f, [(k, v) for k, v in fc.items()] + [("Other", OTHER)], anchor=(1.01, 0.82),
         title="Protein function (1st bar)")
    ax_f.add_artist(ax_f.get_legend())
    keys(ax_f, [(LOC_SHORT.get(k, k), v) for k, v in LOC.items()] + [("Other", OTHER)], anchor=(1.01, 0.42),
         title="Bait localization (top bar)")
    ax_f.add_artist(ax_f.get_legend())
    keys(ax_f, [("0", greys(0.15)), ("0.5", greys(0.55)), ("1", greys(0.95))], anchor=(1.01, 0.12),
         title="In HCM controls (2nd bar)")
    fig.canvas.draw()
    cax_a = cbar(fig, ax_a, im_a, "Fraction of\nbaits binding", [0, 0.5, 1], frac=0.9)
    nm.letter(fig, ax_a, "a", dx=-0.19, dy=0.006)
    nm.letter(fig, ax_b, "b", dx=-0.09, dy=0.03)
    nm.letter(fig, ax_c, "c", dx=-0.09, dy=0.03)
    nm.letter(fig, ax_d, "d", dx=-0.06, dy=0.03)
    nm.letter(fig, ax_e, "e", dx=-0.09, dy=0.01)
    nm.letter(fig, s1, "f", dx=-0.06, dy=0.02)
    save(fig, "SuppFig_atlas_core", {"a": [ax_a, cax_a], "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e,
                                     "f": [s1, s2, ax_f, sl]})
    with pd.ExcelWriter(f"{FIG}/SuppFig_atlas_core_source_data.xlsx") as xw:
        hm.to_excel(xw, sheet_name="a_compartment_core")
        sm.to_excel(xw, sheet_name="b_d_core_periphery")
        pd.DataFrame(lines).to_excel(xw, sheet_name="e_top_core", index=False)
        bm.to_excel(xw, sheet_name="f_broad_matrix")
    return dict(core_baits=len(sm), broad_proteins=bm.shape[0], broad_comparisons=bm.shape[1])


def save(fig, name, panels):
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/{name}.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/{name}_panels", f"{name}_")
    plt.close(fig)


if __name__ == "__main__":
    import sys
    todo = sys.argv[1:] or ["maps", "technology", "core"]       # e.g. python3 supp_atlas_nm.py maps
    for k in todo:
        print(k, {"maps": maps, "technology": technology, "core": core}[k]())
