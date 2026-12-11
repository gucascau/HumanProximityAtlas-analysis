#!/usr/bin/env python3
"""Draft data panels for Figure 1 ('An integrated resource of human protein proximity networks') and
Supplementary Fig. G (sensitivity), at journal size (7 pt text, dimensions in mm), one PDF per panel
for assembly with the schematic (1a) and heatmap (1c).

  fig1b_coverage      baits by technology, bait compartment, projects by number of baits
  fig1d_within_vs_between   same bait: gene-level median rho within study vs between studies (paired)
  fig1e_validation    support by fused score (binding vs background) + per-bait recall of authors' hits
  figSG_sensitivity   headline metrics, all projects vs Tier 1
Output: Results/BaitInteractomes/figures/
Usage: python3 plot_figure1_panels.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{B}/Results/BaitInteractomes/figures"
MM = 1 / 25.4
BLUE, ORANGE, AQUA, YELLOW, GREY, LIGHT = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#b4b2a9", "#d3d1c7"
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.titlesize": 7.5, "legend.fontsize": 6.5, "font.family": "DejaVu Sans",
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK2,
                     "pdf.fonttype": 42, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})


def style(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=400, bbox_inches="tight")
    plt.close(fig)


def hbars(ax, s, color, title):
    y = np.arange(len(s))
    ax.barh(y, s.values, 0.7, color=color)
    for i, v in enumerate(s.values):
        ax.text(v + s.max() * 0.02, i, f"{v}", va="center", fontsize=6, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(s.index)
    ax.invert_yaxis()
    ax.set_xlim(0, s.max() * 1.2)
    ax.set_title(title, loc="left", color=INK)
    style(ax, "x")


def fig1b():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.PXD_ID != "PXD058982"]
    rep = pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    proj = pd.read_csv(f"{IN}/tables/project_summary.tsv", sep="\t")
    proj = proj[(proj.comparisons_qc_pass > 0) & (proj.PXD != "PXD058982")]

    tech = summ.groupby("bait_gene").technology.agg(lambda x: x.mode().iloc[0]).value_counts()
    tech.index = tech.index.str.replace("TurboID", "TurboID/miniTurbo")
    loc = rep.bait_gene.map(ann.location_class).fillna("Other/unclassified")
    loc = loc.replace({"Not in UniProt": "Other", "Other/unclassified": "Other", "Secreted": "Other",
                       "Plasma membrane/junction": "Plasma membrane", "Endoplasmic reticulum": "ER",
                       "Endosome/lysosome": "Endo/lysosome"}).value_counts()
    loc = pd.concat([loc.drop("Other"), loc[["Other"]]])
    size = pd.cut(proj.bait_genes_qc_pass, [0, 1, 4, 9, 1000], labels=["1", "2–4", "5–9", "≥10"]).value_counts().sort_index()

    fig, axes = plt.subplots(1, 3, figsize=(150 * MM, 42 * MM), gridspec_kw={"width_ratios": [1, 1.25, 0.9], "wspace": 1.15})
    hbars(axes[0], tech, BLUE, "Bait genes by enzyme")
    hbars(axes[1], loc, BLUE, "Bait genes by compartment")
    hbars(axes[2], size, GREY, "Projects by no. of baits")
    axes[0].set_xlabel("Bait genes")
    axes[1].set_xlabel("Bait genes")
    axes[2].set_xlabel("Projects")
    save(fig, "fig1b_coverage")


def fig1d():
    pr = pd.read_csv(f"{IN}/cell_condition_comparison/same_bait_pairs.tsv", sep="\t")
    pr = pr[(pr.bait_gene != "_markers") & ~pr.PXD_A.eq("PXD058982") & ~pr.PXD_B.eq("PXD058982")]
    w = pr[pr.category.str.startswith("same study")].groupby("bait_gene").logFC_spearman.median()
    c = pr[pr.category.str.startswith("different study")].groupby("bait_gene").logFC_spearman.median()
    both = pd.concat([w.rename("within"), c.rename("between")], axis=1).dropna()
    p = wilcoxon(both.within, both.between).pvalue
    fig, ax = plt.subplots(figsize=(42 * MM, 48 * MM))
    for _, r in both.iterrows():
        ax.plot([0, 1], [r["within"], r["between"]], color=LIGHT, lw=0.8, zorder=1)
    ax.scatter(np.zeros(len(both)), both.within, s=10, color=BLUE, zorder=2, linewidths=0)
    ax.scatter(np.ones(len(both)), both.between, s=10, color=ORANGE, zorder=2, linewidths=0)
    for x, v in ((0, both.within.median()), (1, both.between.median())):
        ax.hlines(v, x - 0.18, x + 0.18, color=INK, lw=1.4, zorder=3)
    ymax = both.max().max()
    ax.plot([0, 0, 1, 1], [ymax + 0.04, ymax + 0.07, ymax + 0.07, ymax + 0.04], color=INK2, lw=0.6)
    ax.text(0.5, ymax + 0.09, f"P = {p:.1g}", ha="center", va="bottom", fontsize=6.5, color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Within study\n(conditions)", "Between\nstudies"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel("Same-bait agreement\n(Spearman ρ of logFC)")
    ax.set_title(f"n = {len(both)} bait genes", loc="left", color=INK2, fontsize=6.5)
    style(ax)
    save(fig, "fig1d_within_vs_between")
    both.to_csv(f"{OUT}/fig1d_source_data.tsv", sep="\t")


def fig1e():
    a = pd.read_csv(f"{IN}/network_support/binding_proteins_annotated.tsv.gz", sep="\t",
                    usecols=["Fused_Score", "n_sources"])
    val = pd.read_csv(f"{IN}/network_support/validation_vs_tested.tsv", sep="\t").set_index("source")
    a["fs"] = pd.cut(a.Fused_Score, [0, 0.5, 0.8, 0.95, 1.0001], right=False,
                     labels=["<0.5", "0.5–\n0.8", "0.8–\n0.95", "≥0.95"])
    g = a.groupby("fs", observed=True).n_sources.apply(lambda x: (x > 0).mean())
    bait = pd.read_csv(f"{IN}/author_comparison/author_comparison_by_bait.tsv", sep="\t")
    bait = bait[bait.PXD != "PXD052745"]

    fig, axes = plt.subplots(1, 2, figsize=(85 * MM, 42 * MM), gridspec_kw={"wspace": 0.6})
    ax = axes[0]
    x = np.arange(len(g))
    ax.bar(x, g.values, 0.62, color=BLUE)
    bg = val.loc["any", "frac_not_binding"]
    ax.axhline(bg, color=GREY, ls="--", lw=0.7)
    ax.text(-0.45, 0.62, f"dashed: tested, not binding ({bg:.0%})", ha="left", va="top", fontsize=6, color=INK2)
    for i, v in enumerate(g.values):
        ax.text(i, v + 0.01, f"{v:.0%}", ha="center", va="bottom", fontsize=6, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(g.index)
    ax.set_xlabel("Fused score")
    ax.set_ylabel("Pairs with published support")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_ylim(0, 0.65)
    style(ax)
    ax = axes[1]
    ax.hist(bait.recall.dropna(), bins=np.linspace(0, 1, 11), color=BLUE, edgecolor="white", linewidth=0.8)
    med = bait.recall.median()
    ax.axvline(med, color=INK, lw=1)
    ax.text(med, ax.get_ylim()[1] * 0.97, f" median {med:.0%}", fontsize=6, color=INK, va="top")
    ax.set_xlabel("Authors' interactions recovered\n(per bait; excl. PXD052745)")
    ax.set_ylabel("Baits")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    style(ax)
    save(fig, "fig1e_validation")


def figSG():
    s = pd.read_csv(f"{IN}/sensitivity/sensitivity_summary.tsv", sep="\t")

    def get(metric):
        r = s[s.metric == metric].iloc[0]
        return r.all_projects, r.tier1_only
    panels = [("Support enrichment\n(MH odds ratio)", [("Any resource", get("odds ratio, per comparison MH (any resource)")),
                                                       ("Independent of PL", get("odds ratio, per comparison MH (independent of PL)"))]),
              ("Same-bait agreement\n(median ρ)", [("Within study", get("median rho within study")),
                                                  ("Between studies", get("median rho across studies"))]),
              ("Reproducible pairs\nwith support", [("Any resource", get("core pairs supported (any)")),
                                                    ("Independent", get("core pairs supported (independent)"))]),
              ("Compartment clusters\n(localization purity)", [("Purity", get("localization purity of clusters"))])]
    fig, axes = plt.subplots(1, 4, figsize=(175 * MM, 40 * MM), gridspec_kw={"wspace": 1.25})
    for ax, (title, rows) in zip(axes, panels):
        y = np.arange(len(rows))
        for i, (lab, (va, vt)) in enumerate(rows):
            ax.plot([va, vt], [i, i], color=LIGHT, lw=2, zorder=1)
            ax.scatter(va, i, s=18, color=GREY, zorder=2, label="All projects" if i == 0 else None)
            ax.scatter(vt, i, s=18, color=BLUE, zorder=3, label="Tier 1 only" if i == 0 else None)
        vals = [v for _, pair in rows for v in pair]
        pad = (max(vals) - min(vals)) * 0.15 or 0.05
        ax.set_xlim(min(vals) - pad, max(vals) + pad)
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows])
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.invert_yaxis()
        ax.set_title(title, loc="left", color=INK)
        style(ax, "x")
    pur_null = s[s.metric.str.startswith("purity expected")].tier1_only.iloc[0]
    axes[3].axvline(pur_null, color=GREY, ls="--", lw=0.7)
    axes[3].text(pur_null, -0.45, " chance", fontsize=6, color=INK2)
    axes[3].set_xlim(0.3, 0.65)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="lower center", ncol=2, fontsize=6.5,
               bbox_to_anchor=(0.5, -0.2))
    ari = s[s.metric.str.startswith("adjusted Rand")].tier1_only.iloc[0]
    axes[3].text(0.3, 0.55, f"ARI vs all = {ari:.2f}", fontsize=6, color=INK2, transform=axes[3].get_yaxis_transform())
    save(fig, "figSG_sensitivity")


def main():
    os.makedirs(OUT, exist_ok=True)
    fig1b()
    fig1d()
    fig1e()
    figSG()
    print("written:", sorted(os.listdir(OUT)))


if __name__ == "__main__":
    main()
