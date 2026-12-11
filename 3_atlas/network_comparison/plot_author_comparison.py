#!/usr/bin/env python3
"""Supplementary figure: uniform reanalysis vs the authors' reported interactions (compare_to_authors.py).

  a  recall of the authors' hits per project (all hits and quantified hits); point size = baits
  b  fate of the authors' hits (recovered / missed / not detected) and binding proteins new in reanalysis
  c  independent support (non-PL physical evidence or CORUM) by status vs tested-not-binding background
  d  independent support of the new calls by fused score, with recovered and background levels
Output: Results/BaitInteractomes/integrated/author_comparison/FigS_author_comparison.{png,pdf}
        + FigS_author_comparison_source_data.xlsx
Usage: python3 plot_author_comparison.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

B = _HPA_ROOT
D = f"{B}/Results/BaitInteractomes/integrated/author_comparison"
BLUE, ORANGE, AQUA, GREY, LIGHT = "#2a78d6", "#eb6834", "#1baf7a", "#b4b2a9", "#d3d1c7"
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"
pct = FuncFormatter(lambda v, _: f"{v * 100:.0f}%")


def style(ax, axis="x"):
    ax.grid(axis=axis, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)


def main():
    proj = pd.read_csv(f"{D}/author_comparison_by_project.tsv", sep="\t", dtype={"pmid": str})
    sup = pd.read_csv(f"{D}/author_comparison_support.tsv", sep="\t")
    pairs = pd.read_csv(f"{D}/author_comparison_pairs.tsv.gz", sep="\t")

    fig = plt.figure(figsize=(15, 10))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], height_ratios=[1, 1], hspace=0.45, wspace=0.35)

    # a: recall per project
    ax = fig.add_subplot(gs[:, 0])
    p = proj.sort_values("recall")
    y = np.arange(len(p))
    ax.hlines(y, p.recall, p.recall_of_quantified, color=GRID, lw=2, zorder=1)
    size = 12 + 2.2 * p.n_baits
    ax.scatter(p.recall, y, s=size, color=BLUE, zorder=3, label="All authors' hits", edgecolors="white", linewidths=0.6)
    ax.scatter(p.recall_of_quantified, y, s=size, facecolors="white", edgecolors=BLUE, linewidths=1.2, zorder=2,
               label="Hits quantified in reanalysis")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.PXD} ({int(r.n_baits)})" for r in p.itertuples()], fontsize=7.5, color=INK2)
    ax.set_xlim(0, 1.02)
    ax.xaxis.set_major_formatter(pct)
    ax.set_xlabel("Authors' hits recovered (recall)", color=INK2, fontsize=9)
    med = pd.read_csv(f"{D}/author_comparison_by_bait.tsv", sep="\t").recall.median()
    ax.axvline(med, color=GREY, ls="--", lw=0.8)
    ax.text(med, len(p) - 0.3, f" median per bait {med:.0%}", fontsize=7, color=INK2, va="bottom")
    for n in (1, 20, 100):
        ax.scatter([], [], s=12 + 2.2 * n, color=LIGHT, label=f"{n} bait{'s' if n > 1 else ''}")
    ax.legend(fontsize=7, frameon=False, loc="lower right", labelspacing=1.1)
    ax.set_ylim(-0.8, len(p) - 0.2 + 0.8)
    style(ax)
    ax.set_title("a  Recall of the authors' interactions per project (n baits)", loc="left", fontsize=11,
                 fontweight="bold", color=INK, pad=10)

    # b: fate of authors' hits + new calls
    ax = fig.add_subplot(gs[0, 1])
    tot = proj[["recovered", "missed", "not_detected", "new_in_reanalysis"]].sum()
    auth = tot[["recovered", "missed", "not_detected"]].sum()
    left = 0
    for k, c, lab in (("recovered", BLUE, "Recovered"), ("missed", AQUA, "Quantified, not called"),
                      ("not_detected", LIGHT, "Not detected in reanalysis")):
        ax.barh(1, tot[k], left=left, color=c, height=0.55, edgecolor="white", linewidth=2,
                label=f"{lab}: {tot[k]:,.0f} ({tot[k] / auth:.0%})")
        left += tot[k]
    ax.text(tot.recovered / 2, 1, f"Recovered\n{tot.recovered / auth:.0%}", ha="center", va="center", fontsize=7.5,
            color="white")
    ax.barh(0, tot.recovered, color=BLUE, height=0.55, edgecolor="white", linewidth=2)
    ax.barh(0, tot.new_in_reanalysis, left=tot.recovered, color=ORANGE, height=0.55, edgecolor="white", linewidth=2)
    ax.text(tot.recovered / 2, 0, f"Also reported\n{tot.recovered:,.0f}", ha="center", va="center", fontsize=7.5,
            color="white")
    ax.text(tot.recovered + tot.new_in_reanalysis / 2, 0, f"New in reanalysis\n{tot.new_in_reanalysis:,.0f} "
            f"({tot.new_in_reanalysis / (tot.recovered + tot.new_in_reanalysis):.0%})", ha="center", va="center",
            fontsize=7.5, color="white")
    ax.barh(0, 0, color=ORANGE, label=f"New in reanalysis: {tot.new_in_reanalysis:,.0f}")
    ax.legend(fontsize=7, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.32), ncol=2)
    ax.set_yticks([1, 0])
    ax.set_yticklabels([f"Authors' hits\n(n={auth:,.0f})", f"Reanalysis binding\n(n={tot.recovered + tot.new_in_reanalysis:,.0f})"],
                       fontsize=8, color=INK2)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
    ax.set_xlabel("Bait–protein pairs", color=INK2, fontsize=9)
    style(ax)
    ax.set_title("b  Authors' interactions vs reanalysis", loc="left", fontsize=11, fontweight="bold", color=INK, pad=38)

    # c: independent support by status
    ax = fig.add_subplot(gs[1, 1])
    lab = {"recovered": "Recovered", "missed (quantified, not called)": "Missed\n(quantified)",
           "not detected in reanalysis": "Not\ndetected", "new in reanalysis": "New in\nreanalysis",
           "tested, not binding (neither)": "Background\n(neither)"}
    col = {"recovered": BLUE, "missed (quantified, not called)": AQUA, "not detected in reanalysis": LIGHT,
           "new in reanalysis": ORANGE, "tested, not binding (neither)": GREY}
    order = ["recovered", "missed (quantified, not called)", "not detected in reanalysis", "new in reanalysis",
             "tested, not binding (neither)"]
    s = sup.set_index("status").loc[order]
    x = np.arange(len(s))
    ax.bar(x, s.independent_support, 0.62, color=[col[k] for k in order])
    for i, (k, r) in enumerate(s.iterrows()):
        t = f"{r.independent_support:.1%}" + (f"\nOR {r.odds_ratio_vs_background:.1f}" if pd.notna(r.odds_ratio_vs_background) else "")
        ax.text(i, r.independent_support + 0.003, t, ha="center", va="bottom", fontsize=7, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab[k]}\nn={int(s.loc[k, 'n_pairs']):,}" for k in order], fontsize=7, color=INK2)
    ax.yaxis.set_major_formatter(pct)
    ax.set_ylim(0, s.independent_support.max() * 1.35)
    ax.set_ylabel("Independent support", color=INK2, fontsize=9)
    style(ax, "y")
    ax.set_title("c  Independent support by status", loc="left", fontsize=11, fontweight="bold", color=INK, pad=10)

    # d: new calls by fused score (inset to the right of c)
    axd = ax.inset_axes([1.18, 0.0, 0.42, 1.0])
    n = pairs[pairs.status == "new in reanalysis"].copy()
    n["fs"] = pd.cut(n.best_Fused, [0, 0.5, 0.8, 0.95, 1.001], right=False, labels=["<0.5", "0.5–0.8", "0.8–0.95", "≥0.95"])
    g = n.groupby("fs", observed=True).agg(n=("prey", "size"), indep=("independent_support", "mean"))
    xd = np.arange(len(g))
    axd.bar(xd, g.indep, 0.6, color=ORANGE)
    for i, r in enumerate(g.itertuples()):
        axd.text(i, r.indep + 0.002, f"{r.indep:.1%}", ha="center", va="bottom", fontsize=7, color=INK)
    axd.axhline(s.loc["recovered", "independent_support"], color=BLUE, ls="--", lw=0.9)
    axd.axhline(s.loc["tested, not binding (neither)", "independent_support"], color=GREY, ls="--", lw=0.9)
    axd.text(len(g) - 0.5, s.loc["recovered", "independent_support"], "recovered", fontsize=7, color=BLUE, va="bottom", ha="right")
    axd.text(len(g) - 0.5, s.loc["tested, not binding (neither)", "independent_support"], "background", fontsize=7,
             color=INK2, va="bottom", ha="right")
    axd.set_xticks(xd)
    axd.set_xticklabels([f"{i}\n{k / 1000:.1f}k" for i, k in zip(g.index, g.n)], fontsize=6.5, color=INK2)
    axd.yaxis.set_major_formatter(pct)
    axd.set_ylim(0, s.independent_support.max() * 1.35)
    axd.set_xlabel("Fused score (n pairs)", color=INK2, fontsize=8)
    style(axd, "y")
    axd.set_title("d  New calls by fused score", loc="left", fontsize=11, fontweight="bold", color=INK, pad=10)

    fig.text(0.01, -0.02, "Authors' interactions: BioGRID 'Proximity Label-MS' records from each project's publication "
             "(25 projects, 20 papers, 388 project x bait combinations). Reanalysis binding: adj. P <= 0.05 and logFC > 0.25 "
             "in any QC-passing comparison of the bait in that project.\nIndependent support: non-proximity-labelling physical "
             "evidence (BioGRID, BioPlex, HuRI, IntAct) or CORUM co-complex membership. Background: proteins quantified but "
             "called by neither the authors nor the reanalysis. OR = odds ratio vs background (Fisher exact, all P < 1e-100).",
             fontsize=7, color=INK2, va="top")
    for ext in ("png", "pdf"):
        fig.savefig(f"{D}/FigS_author_comparison.{ext}", dpi=300, bbox_inches="tight")
    with pd.ExcelWriter(f"{D}/FigS_author_comparison_source_data.xlsx") as xw:
        proj.to_excel(xw, sheet_name="a_b_by_project", index=False)
        sup.to_excel(xw, sheet_name="c_support", index=False)
        g.reset_index().to_excel(xw, sheet_name="d_new_by_fused", index=False)


if __name__ == "__main__":
    main()
