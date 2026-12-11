#!/usr/bin/env python3
"""Extended Data Fig. 3 - further accuracy comparisons on spike-in and real data (two panels from 2026-12-11).

 a     Spike-in ranking: partial ROC AUC (FPR <= 0.1), pooled over the spike-in comparisons.
 b     Same bait in different projects: reproduced calls at matched error (5 false calls per null comparison),
       bootstrap 95% CI over baits.
The former panels (precision vs list length, circularity check, per-comparison ROC AUC, sensitivity by abundance) are
not in the paper; the 8-panel script is in figures/archive/2026-12-11_ED3_reorder/.
Toolkit ranks are in the legend and Source Data (no in-panel titles; Nature Methods style via nm_style.py).
Toolkit = ProxLabToolkit (robust dependence correction); its sensitive setting (q <= 0.10) is shown only where
calls at the default threshold matter (c, g); component scores are not shown.
Input: Results/Benchmark/{benchmark_summary,benchmark_auc,matched_fpr_by_source,spikein_summary,spikein_by_fc,
       reproducibility_summary}.tsv
Output: Results/BaitInteractomes/figures/ED_comparable_accuracy.{pdf,png} + _source_data.xlsx
Usage: python3 ed_comparable_accuracy.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("nm", f"{HERE}/../nm_style.py")
nm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nm)
bf, TK, TKS, UNC = nm.bf, nm.TK, nm.TKS, nm.UNC
DROP = set(nm.HIDE) | {TKS}     # the q <= 0.10 setting is not shown (2026-11-17)
DROP_M = DROP | {TKS}            # ranking-based panels: the sensitive setting ranks exactly like the default
GREYS = ["#dddcd6", "#bdbcb6", "#8a8983"]


def rank_of(ser, better="high", who=TK):
    s = ser.dropna()
    r = s.rank(ascending=(better == "low"), method="min")
    return f"{int(r[who])}/{len(s)}"


# label offsets in points (dx, dy) for the precision scatters; everything else unlabelled (Source Data)
OFF = {"a": {TK: (6, 6), TKS: (6, -6), UNC: (-5, 4), "SAINTexpress-int": (-5, 5), "SAINTexpress-spc": (5, 0),
             "DEP": (5, 0)},
       "b": {TK: (-6, -8), TKS: (6, -6), UNC: (-5, 4), "SAINTexpress-int": (5, 0), "SAINTexpress-spc": (5, 0),
             "DEP": (5, 0)}}


def scatter(ax, df, x, y, ylab, key):
    for m, r in df.iterrows():
        hi = nm.is_tk(m) or m == UNC
        ax.scatter(r[x], r[y] * 100, s=28 if nm.is_tk(m) else 12, color=nm.colour(m), edgecolor="white", lw=0.5,
                   zorder=3 if hi else 2)
    for m, (dx, dy) in OFF[key].items():
        if m in df.index:
            ax.annotate(nm.name(m), (df.loc[m, x], df.loc[m, y] * 100), xytext=(dx, dy), textcoords="offset points",
                        fontsize=5.5 if nm.is_tk(m) else 5, ha="right" if dx < 0 else "left", va="center",
                        color=nm.INK if nm.is_tk(m) else nm.INK2, fontweight="bold" if nm.is_tk(m) else "normal")
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.xaxis.set_minor_formatter(mt.NullFormatter())
    ax.set_xlabel("Median calls per comparison")
    ax.set_ylabel(ylab)
    nm.clean(ax)


def boxes(ax, auc, col, xlabel):
    a = auc[~auc.method.isin(DROP_M)].dropna(subset=[col])
    order = a.groupby("method")[col].median().sort_values(ascending=False).index
    data = [a.loc[a.method == m, col].values for m in order]
    y = np.arange(len(order))[::-1]
    bp = ax.boxplot(data, positions=y, vert=False, widths=0.62, showfliers=False, patch_artist=True,
                    medianprops=dict(color=nm.INK, lw=0.7), whiskerprops=dict(color=nm.GREY_D, lw=0.5),
                    capprops=dict(color=nm.GREY_D, lw=0.5), boxprops=dict(lw=0))
    for patch, m in zip(bp["boxes"], order):
        patch.set_facecolor(nm.colour(m))
    ax.axvline(0.5, color=nm.GREY_D, lw=0.5, ls=(0, (3, 2)))
    ax.set_yticks(y)
    ax.set_yticklabels([nm.name(m) for m in order], fontsize=5.5)
    nm.bold_tk(ax, order)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel(xlabel)
    nm.clean(ax)
    return a.groupby("method")[col].median()


def main():
    bm = pd.read_csv(f"{bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    bm = bm.loc[[m for m in bm.index if m not in DROP]]
    auc = pd.read_csv(f"{bf.BM}/benchmark_auc.tsv", sep="\t")
    src = pd.read_csv(f"{bf.BM}/matched_fpr_by_source.tsv", sep="\t")
    sp = pd.read_csv(f"{bf.BM}/spikein_summary.tsv", sep="\t").set_index("method")
    sp = sp.loc[[m for m in sp.index if m not in DROP_M]]
    fc = pd.read_csv(f"{bf.BM}/spikein_by_fc.tsv", sep="\t")
    rep = pd.read_csv(f"{bf.BM}/reproducibility_summary.tsv", sep="\t").set_index("method")
    rep = rep.loc[[m for m in rep.index if m not in DROP_M]]
    ranks = {}

    # 2026-12-11: the paper uses only these two panels (the former c-h: archive/2026-12-11_ED3_reorder/)
    with plt.rc_context():
        nm.rc()
        fig = plt.figure(figsize=(183 * nm.MM, 68 * nm.MM))
        gs = fig.add_gridspec(1, 2, wspace=0.75, left=0.15, right=0.96, top=0.9, bottom=0.2)

        # a  spike-in ranking: partial ROC AUC
        axa = ax = fig.add_subplot(gs[0, 0])
        nm.hbars(ax, sp.pauc, lambda v: f"{v:.3f}", "Spike-in partial ROC AUC\n(FPR ≤ 0.1)", better="high", xmax=1.2)
        ranks["a_spikein_pauc"] = rank_of(sp.pauc)

        # b  cross-study reproduction with bootstrap CI
        axb = ax = fig.add_subplot(gs[0, 1])
        r5 = rep.reproduced_5.dropna()
        nm.hbars(ax, r5, lambda v: f"{v:.1f}", "Reproduced calls, same bait\nin different projects (95% CI)",
                 better="high", xmax=rep.loc[r5.index, "reproduced_5_hi"].max() * 1.22,
                 err=(rep.reproduced_5_lo, rep.reproduced_5_hi))
        ranks["b_reproduced"] = rank_of(r5)

        for axx, ch, dx in [(axa, "a", -0.12), (axb, "b", -0.12)]:
            nm.letter(fig, axx, ch, dx=dx, dy=0.06)
        for ext in ("pdf", "png"):
            fig.savefig(f"{bf.FIG}/ED_comparable_accuracy.{ext}", dpi=300)
        plt.close(fig)

    with pd.ExcelWriter(f"{bf.FIG}/ED_comparable_accuracy_source_data.xlsx") as xw:
        sp[["pauc", "auc"]].to_excel(xw, sheet_name="a_spikein_ranking")
        rep[["reproduced_5", "reproduced_5_lo", "reproduced_5_hi"]].to_excel(xw, sheet_name="b_reproduction")
        pd.Series(ranks, name="ProxLabToolkit rank").to_excel(xw, sheet_name="toolkit_ranks")
    print("toolkit ranks:", ranks)
    print(f"{bf.FIG}/ED_comparable_accuracy.pdf/.png")


if __name__ == "__main__":
    main()
