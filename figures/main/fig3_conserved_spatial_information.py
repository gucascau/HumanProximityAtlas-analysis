#!/usr/bin/env python3
"""Main Figure 4 - the Human Proximity Atlas.

 a  Calls are supported: share of bait-protein pairs with published support by fused score, vs tested but
    non-binding pairs; per bait, share of the original authors' reported interactions recovered; support classes of
    the unique bait-protein pairs (network_support/support_summary.tsv) - most pairs are new.
 b  Baits group by neighbourhood: 15 bait clusters x marker binding proteins (fraction of each cluster's baits
    binding; source data from plot_fig1c_cluster_markers.py).
 c  Studies agree on neighbourhoods, not partners: same bait gene in different projects vs different baits in
    different projects - overlap of binding partners (Jaccard) and agreement of the comparison's top proximity-map
    neighbourhood (integration_gain.py); same-bait agreement of log2FC within vs between studies.
 d  Each compartment has a reproducible core: core binding proteins per bait compartment (bound by >= 25 % of the
    compartment's baits from >= 2 projects and enriched vs other compartments; compartment_core_binding.py), split by
    whether the core protein's own UniProt location matches.
Bait coverage (compartments, enzymes) is main Fig. 1a.
PXD058982 excluded throughout. Input: Results/BaitInteractomes/integrated/...
Output: Results/BaitInteractomes/figures/Fig4_main.{pdf,png} + Fig4_main_source_data.xlsx;\n        single panels figures/Fig4_panels/Fig4{a-h}.{pdf,png}
Usage: python3 fig4_main.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

B = _HPA_ROOT
_spec = importlib.util.spec_from_file_location("nm_style", f"{_CODE}/figures/nm_style.py")
nm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nm)
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
DROP = "PXD058982"
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
BLUE, DARK, ORANGE, GREY = "#2a78d6", "#184f95", "#eb6834", "#b4b2a9"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
CMAP = LinearSegmentedColormap.from_list("b", ["#eeeeec", "#b3cbea", "#5b8fd0", "#184f95"])   # panel d: original blue scale (user choice)


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.6, length=2, width=0.5)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)


def hbar(ax, s, title, color=BLUE, xlabel="Bait genes"):
    y = np.arange(len(s))[::-1]
    ax.barh(y, s.values, 0.68, color=color, edgecolor="white", lw=0.5)
    for yi, v in zip(y, s.values):
        ax.text(v + s.max() * 0.02, yi, f"{v}", va="center", fontsize=5, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels(s.index, fontsize=5.4)
    ax.set_xlim(0, s.max() * 1.22)
    ax.set_xlabel(xlabel, fontsize=5.8, color=INK2)
    ax.set_title(title, **TL)
    style(ax, "x")


def data_a():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.PXD_ID != DROP]
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    rep = rep[~rep.comparison_id.str.contains(DROP)]
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    tech = summ.groupby("bait_gene").technology.agg(lambda x: x.mode().iloc[0]).value_counts()
    loc = rep.bait_gene.map(ann.location_class).fillna("Other")
    loc = loc.replace({"Not in UniProt": "Other", "Other/unclassified": "Other", "Secreted": "Other",
                       "Plasma membrane/junction": "Plasma membrane", "Endoplasmic reticulum": "ER",
                       "Endosome/lysosome": "Endo/lysosome"}).value_counts()
    loc = pd.concat([loc.drop("Other"), loc[["Other"]]])
    n = dict(projects=summ.PXD_ID.nunique(), comparisons=summ.comparison_id.nunique(), baits=summ.bait_gene.nunique())
    return loc, tech, n


def data_c():
    a = pd.read_csv(f"{IN}/network_support/binding_proteins_annotated.tsv.gz", sep="\t", usecols=["Fused_Score", "n_sources"])
    val = pd.read_csv(f"{IN}/network_support/validation_vs_tested.tsv", sep="\t").set_index("source")
    a["fs"] = pd.cut(a.Fused_Score, [0, 0.5, 0.8, 0.95, 1.0001], right=False, labels=["<0.5", "0.5–0.8", "0.8–0.95", "≥0.95"])
    g = a.groupby("fs", observed=True).n_sources.apply(lambda x: (x > 0).mean())
    bait = pd.read_csv(f"{IN}/author_comparison/author_comparison_by_bait.tsv", sep="\t")
    bait = bait[bait.PXD != "PXD052745"]
    return g, val.loc["any", "frac_not_binding"], bait.recall.dropna()


def data_d():
    ig = f"{IN}/proximity_map/integration_gain"
    same = pd.read_csv(f"{ig}/cross_study_same_bait.tsv", sep="\t")
    rnd = pd.read_csv(f"{ig}/cross_study_random_pairs.tsv", sep="\t")
    pr = pd.read_csv(f"{IN}/cell_condition_comparison/same_bait_pairs.tsv", sep="\t")
    pr = pr[(pr.bait_gene != "_markers") & ~pr.PXD_A.eq(DROP) & ~pr.PXD_B.eq(DROP)]
    w = pr[pr.category.str.startswith("same study")].groupby("bait_gene").logFC_spearman.median()
    c = pr[pr.category.str.startswith("different study")].groupby("bait_gene").logFC_spearman.median()
    wb = pd.concat([w.rename("within"), c.rename("between")], axis=1).dropna()
    return same, rnd, wb


def data_e():
    core = pd.read_csv(f"{IN}/compartment_core/compartment_core_list.tsv", sep="\t")
    t = core.groupby("compartment").agg(n_core=("protein", "size"), match=("protein_location_matches", "sum"),
                                        n_baits=("n_compartment_baits", "first"))
    return t.sort_values("n_core", ascending=False)


def main():
    g, bg, recall = data_c()
    same, rnd, wb = data_d()
    core = data_e()
    hm = pd.read_csv(f"{FIG}/fig1c_cluster_markers_source_data.tsv", sep="\t", index_col=0)
    sup = pd.read_csv(f"{IN}/network_support/support_summary.tsv", sep="\t").set_index("support_category")
    u = sup.unique_bait_prey_pairs
    tot = int(u[["1 Known physical (non-PL)", "2 Co-complex (CORUM)", "3 Known by proximity labelling",
                 "4 HumanCellMap same raw data only", "5 Novel"]].sum())
    cls = pd.Series({"Known physical\ninteraction": u["1 Known physical (non-PL)"] + u["2 Co-complex (CORUM)"],
                     "Reported by other\nPL studies": u["3 Known by proximity labelling"],
                     "No prior support": u["5 Novel"]})

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 170 * nm.MM))
    gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.75, 1.05], hspace=0.45, left=0.075, right=0.93, top=0.97,
                          bottom=0.06)
    g1 = gs[0].subgridspec(1, 3, width_ratios=[1, 1, 1.25], wspace=0.75)
    g3 = gs[2].subgridspec(1, 5, width_ratios=[0.8, 0.8, 0.9, 0.55, 1.1], wspace=0.7)

    # a  published support by fused score
    ax_a = fig.add_subplot(g1[0])
    x = np.arange(len(g))
    ax_a.bar(x, g.values * 100, 0.66, color=nm.C_TK, lw=0)
    ax_a.axhline(bg * 100, color=nm.GREY_F, ls=(0, (3, 2)), lw=0.6)
    for i, v in enumerate(g.values):
        ax_a.text(i, v * 100 + 1.2, f"{v * 100:.0f}", ha="center", va="bottom", fontsize=5.5, color=nm.INK)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([t.replace("–", "–\n") for t in g.index], fontsize=5.5)
    ax_a.set_xlabel("Fused score")
    ax_a.set_ylabel("Pairs with published support (%)")
    ax_a.set_ylim(0, 60)
    nm.clean(ax_a)

    # b  authors' interactions recovered per bait
    ax_b = fig.add_subplot(g1[1])
    ax_b.hist(recall * 100, bins=np.linspace(0, 100, 11), color=nm.C_TK, edgecolor="white", lw=0.5)
    med = recall.median()
    ax_b.axvline(med * 100, color=nm.INK, lw=0.7, ls=(0, (3, 2)))
    ax_b.text(med * 100 - 2, ax_b.get_ylim()[1], f"Median {med * 100:.0f}%", fontsize=5.5, color=nm.INK, va="top",
              ha="right")
    ax_b.set_xlim(0, 100)
    ax_b.set_xlabel("Authors' interactions recovered (%)")
    ax_b.set_ylabel("Baits")
    nm.clean(ax_b)

    # c  support classes of the unique pairs
    ax_c = fig.add_subplot(g1[2])
    y = np.arange(len(cls))[::-1]
    cols = [nm.NAVY[3], nm.NAVY[2], nm.GREY]
    ax_c.barh(y, cls.values / 1000, 0.62, color=cols, lw=0)
    for yi, v in zip(y, cls.values):
        ax_c.text(v / 1000 + 2, yi, f"{v:,} ({v / tot * 100:.0f}%)", va="center", fontsize=5.5, color=nm.INK)
    ax_c.set_yticks(y)
    ax_c.set_yticklabels(cls.index, fontsize=5.5)
    ax_c.set_xlim(0, 165)
    ax_c.set_ylim(-0.6, len(cls) - 0.4)
    ax_c.set_xlabel("Unique bait–protein pairs (×1,000)")
    nm.clean(ax_c)

    # d  bait clusters x marker binding proteins
    ax_d = fig.add_subplot(gs[1].subgridspec(1, 2, width_ratios=[0.2, 1], wspace=0)[1])
    im = ax_d.imshow(hm.values, aspect="auto", cmap=CMAP, vmin=0, vmax=1, interpolation="nearest")
    ax_d.set_yticks(range(len(hm)))
    ax_d.set_yticklabels(hm.index, fontsize=5.5)
    ax_d.set_xticks(range(hm.shape[1]))
    ax_d.set_xticklabels(hm.columns, fontsize=5, rotation=90)
    for k in range(5, hm.shape[1], 5):
        ax_d.axvline(k - 0.5, color="white", lw=0.8)
    for k in range(1, len(hm)):
        ax_d.axhline(k - 0.5, color="white", lw=0.4)
    ax_d.tick_params(length=0, pad=1.5)
    for sp in ax_d.spines.values():
        sp.set_visible(False)
    bb = ax_d.get_position()
    cax = fig.add_axes([bb.x1 + 0.012, bb.y0 + bb.height * 0.55, 0.009, bb.height * 0.4])
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1])
    cb.set_label("Fraction of cluster's\nbaits binding", fontsize=5.5)
    cb.ax.tick_params(labelsize=5.5, length=2, width=0.5)
    cb.outline.set_visible(False)

    # e  overlap of binding proteins
    ax_e = fig.add_subplot(g3[0])
    bp = ax_e.boxplot([rnd.jaccard.values, same.jaccard.values], positions=[0, 1], widths=0.55, showfliers=False,
                      patch_artist=True, medianprops=dict(color=nm.INK, lw=0.8),
                      whiskerprops=dict(color=nm.GREY_D, lw=0.5), capprops=dict(color=nm.GREY_D, lw=0.5),
                      boxprops=dict(lw=0))
    for patch, c in zip(bp["boxes"], [nm.GREY, nm.NAVY[1]]):
        patch.set_facecolor(c)
    rng = np.random.default_rng(0)
    ax_e.scatter(1 + rng.uniform(-0.15, 0.15, len(same)), same.jaccard, s=3, color=nm.C_TK, lw=0, zorder=3)
    ax_e.set_xticks([0, 1])
    ax_e.set_xticklabels(["Other\nbaits", "Same\nbait"])
    ax_e.set_xlim(-0.5, 1.5)
    ax_e.set_ylabel("Shared binding proteins (Jaccard)")
    nm.clean(ax_e)

    # f  same proximity-map neighbourhood
    ax_f = fig.add_subplot(g3[1])
    v = [rnd.same_neighbourhood.mean() * 100, same.same_neighbourhood.mean() * 100]
    ax_f.bar([0, 1], v, 0.6, color=[nm.GREY, nm.C_TK], lw=0)
    for i, val in enumerate(v):
        ax_f.text(i, val + 1.5, f"{val:.0f}", ha="center", va="bottom", fontsize=5.5, color=nm.INK)
    ax_f.set_xticks([0, 1])
    ax_f.set_xticklabels(["Other\nbaits", "Same\nbait"])
    ax_f.set_xlim(-0.5, 1.5)
    ax_f.set_ylim(0, 75)
    ax_f.set_ylabel("Same neighbourhood (% of pairs)")
    nm.clean(ax_f)

    # g  log2FC agreement within vs between studies
    ax_g = fig.add_subplot(g3[2])
    p = wilcoxon(wb.within, wb.between).pvalue
    for _, r in wb.iterrows():
        ax_g.plot([0, 1], [r["within"], r["between"]], color=nm.GREY, lw=0.5, zorder=1)
    ax_g.scatter(np.zeros(len(wb)), wb.within, s=6, color=nm.C_TK, zorder=2, lw=0)
    ax_g.scatter(np.ones(len(wb)), wb.between, s=6, color=nm.GREY_F, zorder=2, lw=0)
    for x0, val in ((0, wb.within.median()), (1, wb.between.median())):
        ax_g.hlines(val, x0 - 0.2, x0 + 0.2, color=nm.INK, lw=1, zorder=3)
    ym = wb.max().max()
    ax_g.plot([0, 0, 1, 1], [ym + 0.04, ym + 0.07, ym + 0.07, ym + 0.04], color=nm.INK2, lw=0.5)
    ax_g.text(0.5, ym + 0.09, f"P = {p:.0e}".replace("e-0", " × 10$^{-").replace("P = 4", "P = 4") + "}$",
              ha="center", va="bottom", fontsize=5.5, color=nm.INK)
    ax_g.set_xticks([0, 1])
    ax_g.set_xticklabels(["Within\nstudy", "Between\nstudies"])
    ax_g.set_xlim(-0.5, 1.5)
    ax_g.set_ylim(min(-0.1, wb.min().min() - 0.05), ym + 0.2)
    ax_g.set_ylabel("Log2FC agreement (Spearman ρ)")
    nm.clean(ax_g)

    # h  compartment cores
    ax_h = fig.add_subplot(g3[4])
    y = np.arange(len(core))[::-1]
    ax_h.barh(y, core.match, 0.66, color=nm.C_TK, lw=0, label="Bait location")
    ax_h.barh(y, core.n_core - core.match, 0.66, left=core.match, color=nm.NAVY[1], lw=0, label="Other location")
    for yi, (c, r) in zip(y, core.iterrows()):
        ax_h.text(r.n_core + 8, yi, f"{r.n_core}", va="center", fontsize=5.5, color=nm.INK)
    short = {"Endosome/lysosome": "Endo/lysosome", "Plasma membrane": "Plasma membrane",
             "Mitochondrion": "Mitochondria"}
    ax_h.set_yticks(y)
    ax_h.set_yticklabels([f"{short.get(c, c)} ({r.n_baits})" for c, r in core.iterrows()], fontsize=5.5)
    ax_h.set_xlim(0, core.n_core.max() * 1.2)
    ax_h.set_ylim(-0.6, len(core) - 0.4)
    ax_h.set_xlabel("Core binding proteins")
    ax_h.legend(fontsize=5.5, frameon=False, loc="lower right", bbox_to_anchor=(1.06, 0.0), handlelength=0.9, handletextpad=0.4)
    nm.clean(ax_h)

    for ax, ch, dx in ((ax_a, "a", -0.07), (ax_b, "b", -0.06), (ax_c, "c", -0.12), (ax_d, "d", 0.008 - ax_d.get_position().x0),
                       (ax_e, "e", -0.07), (ax_f, "f", -0.06), (ax_g, "g", -0.06), (ax_h, "h", -0.13)):
        nm.letter(fig, ax, ch, dx=dx, dy=0.012)

    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/Fig4_main.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": [ax_d, cax], "e": ax_e, "f": ax_f, "g": ax_g, "h": ax_h},
                   f"{FIG}/Fig4_panels", "Fig4")
    with pd.ExcelWriter(f"{FIG}/Fig4_main_source_data.xlsx") as xw:
        pd.DataFrame({"published_support": g, "not_called_background": bg}).to_excel(xw, sheet_name="a_support")
        recall.to_frame("author_recall").to_excel(xw, sheet_name="b_author_recall")
        sup.to_excel(xw, sheet_name="c_support_classes")
        hm.to_excel(xw, sheet_name="d_cluster_markers")
        same.to_excel(xw, sheet_name="e_f_same_bait_pairs", index=False)
        rnd.describe().to_excel(xw, sheet_name="e_f_random_pairs_summary")
        wb.to_excel(xw, sheet_name="g_within_between")
        core.to_excel(xw, sheet_name="h_compartment_cores")
    print("a:", (g * 100).round(1).to_dict(), round(bg, 3), "| b median", round(med, 3), len(recall))
    print("c:", cls.to_dict(), tot)
    print("e/f:", round(same.jaccard.median(), 3), round(rnd.jaccard.median(), 3),
          round(same.same_neighbourhood.mean(), 3), round(rnd.same_neighbourhood.mean(), 3), len(same),
          same.bait_gene.nunique())
    print("g:", round(wb.within.median(), 2), round(wb.between.median(), 2), len(wb), p)
    print(core.to_string())
    print(f"{FIG}/Fig4_main.pdf/.png")


if __name__ == "__main__":
    main()
