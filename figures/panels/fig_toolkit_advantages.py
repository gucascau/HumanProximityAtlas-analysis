#!/usr/bin/env python3
"""Figure: the advantages of ProxLabToolkit, one panel per claim, from the final benchmark tables.

 a  Few false calls: control-vs-control null comparisons (every call is false) - % with >= 1 call (bar) and mean false
    calls (label).
 b  The correlation correction is essential: the same six-test combination without (Fisher, uncorrected) and with the
    correction - mean false calls per null comparison; spike-in ROC AUC printed under each bar (ranking unchanged).
 c  Controlled and sensitive: spike-in sensitivity at each method's default threshold vs % of spike-in splits whose
    false-discovery proportion exceeds 10 %. Upper left = finds planted interactors without frequent error.
 d  Ranks true interactors well: spike-in partial ROC AUC (FPR <= 0.1).
 e  Rarely fails: % of the 695 real bait-vs-control comparisons in which the method calls nothing.
 f  Reproducible top hits: same bait gene in different projects, median Jaccard index of the top-50 ranked preys.
The toolkit's internal component scores (fused score, count branch) are not shown; HGScore and SFINX were not run on
null / spike-in splits and appear only in e and f.
Input: Results/Benchmark/{benchmark_summary,spikein_summary,benchmark_calls}.tsv (benchmark_figure2.py,
       spikein_benchmark.py; toolkit = ProxLabToolkit with the partial_mnar missing-value rule)
Output: Results/BaitInteractomes/figures/fig_toolkit_advantages.{pdf,png} + _source_data.tsv
Usage: python3 fig_toolkit_advantages.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/../../2_benchmark/benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

TK, UNC = "ProxLabToolkit", "Fisher (uncorrected)"
HIDE = bf.FIG_EXCLUDE
C_TK, C_UNC, C_OTHER = "#184f95", "#8fb3e3", "#b4b2a9"
INK, INK2, GRID = bf.INK, bf.INK2, bf.GRIDC
SHORT = {"SAINTexpress-spc": "SAINT-spc", "SAINTexpress-int": "SAINT-int", "Perseus t-test": "Perseus",
         "Fisher (uncorrected)": "Uncorrected combination", "CRAPome FC-A": "CRAPome-A", "CRAPome FC-B": "CRAPome-B"}


def colour(m):
    return C_TK if m == TK else C_UNC if m == UNC else C_OTHER


def style(ax, grid="x"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(bf.MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.6, length=2, width=0.5)
    ax.grid(axis=grid, color=GRID, linewidth=0.4)
    ax.set_axisbelow(True)


def hbars(ax, ser, fmt, xlabel, title, label=None, xmax=None, better="low"):
    """Horizontal bars sorted best-first (top), toolkit highlighted, value labels at bar ends."""
    s = ser.dropna().sort_values(ascending=(better == "low"))
    y = np.arange(len(s))[::-1]
    ax.barh(y, s.values, color=[colour(m) for m in s.index], height=0.68, edgecolor="white", linewidth=0.6)
    lab = label if label is not None else s
    xm = xmax or s.max() * 1.25
    for yi, m in zip(y, s.index):
        ax.text(s[m] + xm * 0.015, yi, fmt(lab[m]), va="center", fontsize=4.8,
                color=INK if m == TK else INK2, fontweight="bold" if m == TK else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT.get(m, m) for m in s.index], fontsize=5.4)
    for t, m in zip(ax.get_yticklabels(), s.index):
        if m == TK:
            t.set_fontweight("bold")
            t.set_color(INK)
    ax.set_xlim(0, xm)
    ax.set_xlabel(xlabel, fontsize=5.8, color=INK2)
    ax.set_title(title, loc="left", fontsize=6.8, color=INK)
    style(ax)


def main():
    bm = pd.read_csv(f"{bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    sp = pd.read_csv(f"{bf.BM}/spikein_summary.tsv", sep="\t").set_index("method")
    calls = pd.read_csv(f"{bf.BM}/benchmark_calls.tsv", sep="\t")
    zero = calls.groupby("method").n_calls.apply(lambda x: (x == 0).mean())
    keep = lambda idx: [m for m in idx if m not in HIDE]
    bm, sp, zero = bm.loc[keep(bm.index)], sp.loc[keep(sp.index)], zero.loc[keep(zero.index)]

    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.95)

    # a  null calibration
    a = bm[["null_frac_any", "null_mean_calls"]].dropna()
    hbars(fig.add_subplot(gs[0, 0]), a.null_frac_any * 100, lambda v: f"{v:.1f}",
          "% of null comparisons with ≥ 1 false call\n(label: mean false calls)", "a  Few false calls",
          label=a.null_mean_calls, xmax=125)

    # b  correction
    ax = fig.add_subplot(gs[0, 1])
    v = [bm.loc[UNC, "null_mean_calls"], bm.loc[TK, "null_mean_calls"]]
    auc = [sp.loc[UNC, "auc"], sp.loc[TK, "auc"]]
    ax.bar([0, 1], v, color=[C_UNC, C_TK], width=0.6, edgecolor="white", linewidth=0.6)
    for i, (val, au) in enumerate(zip(v, auc)):
        ax.text(i, val + max(v) * 0.02, f"{val:.1f}", ha="center", fontsize=5.6, color=INK,
                fontweight="bold" if i == 1 else "normal")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Without\ncorrection\n(AUC {auc[0]:.3f})", f"With\ncorrection\n(AUC {auc[1]:.3f})"], fontsize=5.4)
    ax.set_ylabel("Mean false calls per null comparison", fontsize=5.8, color=INK2)
    ax.set_ylim(0, max(v) * 1.15)
    ax.set_title(f"b  Correlation correction:\n   {v[0] / v[1]:.0f}× fewer false calls", loc="left", fontsize=6.8, color=INK)
    style(ax, grid="y")

    # c  sensitivity vs error control
    ax = fig.add_subplot(gs[0, 2])
    c = sp[["frac_fdp_over_10pct", "sens_default"]].dropna()
    ax.axvspan(0, 20, ymin=0, ymax=1, color="#eef3fb", zorder=0)
    ax.text(1, 0.03, "low error", fontsize=4.8, color=INK2, va="bottom")
    for m, r in c.iterrows():
        ax.scatter(r.frac_fdp_over_10pct * 100, r.sens_default, s=34 if m == TK else 14, color=colour(m),
                   edgecolor="white", linewidth=0.6, zorder=3 if m == TK else 2)
    lab = {TK: (4, 3), "Perseus t-test": (4, -6), "proDA": (4, -2), "SAINTexpress-int": (4, 2), "DEP": (4, 2),
           "MSstats": (4, -2), UNC: (-4, -8), "CompPASS": (-4, 3)}
    for m, (dx, dy) in lab.items():
        if m in c.index:
            ax.annotate(SHORT.get(m, m), (c.loc[m, "frac_fdp_over_10pct"] * 100, c.loc[m, "sens_default"]),
                        xytext=(dx, dy), textcoords="offset points", fontsize=4.9,
                        ha="right" if dx < 0 else "left", color=INK if m == TK else INK2,
                        fontweight="bold" if m == TK else "normal")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 0.9)
    ax.set_xlabel("% of spike-in splits with > 10% false discoveries", fontsize=5.8, color=INK2)
    ax.set_ylabel("Sensitivity at default threshold", fontsize=5.8, color=INK2)
    ax.set_title("c  Controlled and sensitive", loc="left", fontsize=6.8, color=INK)
    style(ax, grid="both")

    # d  ranking quality
    hbars(fig.add_subplot(gs[1, 0]), sp.pauc, lambda v: f"{v:.3f}", "Spike-in partial ROC AUC (FPR ≤ 0.1)",
          "d  Ranks true interactors", xmax=1.12, better="high")

    # e  failures
    hbars(fig.add_subplot(gs[1, 1]), zero * 100, lambda v: f"{v:.1f}", "% of real comparisons with no calls",
          "e  Rarely fails", xmax=32)

    # f  reproducibility
    hbars(fig.add_subplot(gs[1, 2]), bm.median_jaccard_top50.dropna(), lambda v: f"{v:.2f}",
          "Median top-50 overlap (Jaccard),\nsame bait in different studies", "f  Reproducible top hits",
          xmax=0.16, better="high")

    for f in ("pdf", "png"):
        fig.savefig(f"{bf.FIG}/fig_toolkit_advantages.{f}", dpi=300, bbox_inches="tight")
    src = bm[["null_frac_any", "null_mean_calls", "median_jaccard_top50"]].join(
        sp[["sens_default", "frac_fdp_over_10pct", "auc", "pauc"]], how="outer").join(zero.rename("frac_zero_call"))
    src.to_csv(f"{bf.FIG}/fig_toolkit_advantages_source_data.tsv", sep="\t")
    print(f"{bf.FIG}/fig_toolkit_advantages.pdf/.png")


if __name__ == "__main__":
    main()
