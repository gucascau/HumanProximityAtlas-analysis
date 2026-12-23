#!/usr/bin/env python3
"""Main Figure 2 (2026-11-16 restructure) - ProxLabToolkit controls false calls and is as accurate as the leading
methods: the former Fig. 2 (a-e, null splits and spike-ins) and Fig. 3 (f-j, real comparisons) on one page.

 a  benchmark design                      f  accuracy at matched error (localization-consistent; known interactions)
 b  null comparisons with >= 1 false call g  comparisons with no calls
 c  dependence correction                 h  top-50 overlap, same bait in different studies
 d  spike-in sensitivity vs FDR           i  projects in which the method is among the 4 worst
 e  sensitivity by planted effect size    j  independent interactions at matched error
Drawing code: fig2_main.py (a-e) and fig3_main.py (f-j, copied below as functions).
Output: Results/BaitInteractomes/figures/Fig2_main.{pdf,png} + Fig2_main_source_data.xlsx + Fig2_panels/
Usage: python3 fig2_merged.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
NMSTYLE = "--nmstyle" in sys.argv          # new-style pilot (2026-11-17): output to figures_NMstyle/, current untouched


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, f"{HERE}/{file}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f2 = _load("fig2_main_mod", "../panels/fig2_main.py")
f3 = _load("fig3_main_mod", "../panels/fig3_main.py")
nm = f3.nm
bf = nm.bf


def schematic_min(ax):
    """a  benchmark design, drawn sparsely: three arms, one line each for size, ground truth and panels."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.5, 0.95, "Same FragPipe input  ·  ProxLabToolkit and 13 published methods", ha="center", va="top",
            fontsize=6, color=nm.INK)
    n_null, n_spike, n_real, _ = f2.bench_counts()
    arms = [("Null splits", f"{n_null} splits", "no true calls", "b, c"),
            ("Spike-ins", f"{n_spike} splits", "100 planted proteins", "d, e"),
            ("Real comparisons", f"{n_real} comparisons", "reference sets", "f–j")]
    for i, (t, n, truth, pan) in enumerate(arms):
        x = 0.18 + i * 0.32
        ax.plot([x, x], [0.80, 0.72], color=nm.GREY_D, lw=0.6)
        ax.text(x, 0.66, t, ha="center", va="top", fontsize=6.5, fontweight="bold", color=nm.INK)
        ax.text(x, 0.52, n, ha="center", va="top", fontsize=6, color=nm.INK2)
        ax.text(x, 0.40, truth, ha="center", va="top", fontsize=6, color=nm.INK2, fontstyle="italic")
        ax.text(x, 0.26, pan, ha="center", va="top", fontsize=6, color=nm.INK, fontweight="bold")
    ax.plot([0.18, 0.82], [0.80, 0.80], color=nm.GREY_D, lw=0.6)
    ax.plot([0.5, 0.5], [0.87, 0.80], color=nm.GREY_D, lw=0.6)


def panel_b_min(ax, bm):
    """b  % null comparisons with >= 1 false call; value printed for ProxLabToolkit only."""
    a = bm[["null_frac_any", "null_mean_calls"]].dropna().sort_values("null_frac_any")
    y = np.arange(len(a))[::-1]
    ax.barh(y, a.null_frac_any * 100, color=[f2.colour(m) for m in a.index], height=0.68, lw=0)
    for yi, m in zip(y, a.index):
        if m == f2.TK:
            ax.text(a.loc[m, "null_frac_any"] * 100 + 2, yi, f"{a.loc[m, 'null_frac_any'] * 100:.0f}%",
                    va="center", fontsize=5.5, color=nm.INK, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([f2.name(m) for m in a.index], fontsize=5.5)
    nm.bold_tk(ax, a.index)
    ax.set_xlim(0, 105)
    ax.set_ylim(-0.6, len(a) - 0.4)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Null comparisons with a false call (%)")
    nm.clean(ax)
    return a


def panel_d_min(ax, sp):
    """d  sensitivity vs FDR control; labels only for ProxLabToolkit, Uncorrected and the focus methods."""
    c = sp[["frac_fdp_over_10pct", "sens_default"]].dropna()
    ax.axvspan(0, 20, color=f2.C_BAND, zorder=0, lw=0)
    keep = {f2.TK, f2.UNC, "SAINTexpress-int", "DEP", "Perseus t-test", "proDA"}
    for m, r in c.iterrows():
        hi = m == f2.TK
        ax.scatter(r.frac_fdp_over_10pct * 100, r.sens_default, s=28 if hi else 11, color=f2.colour(m),
                   edgecolor="white", linewidth=0.4, zorder=3 if hi else 2)
        if m in keep:
            dx, dy, ha = f2.LABEL_D.get(m, (2.0, 0.0, "left"))
            ax.text(r.frac_fdp_over_10pct * 100 + dx, r.sens_default + dy, f2.name(m), fontsize=5.5 if hi else 5,
                    ha=ha, va="center", color=nm.INK if hi else nm.INK2, fontweight="bold" if hi else "normal")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 0.9)
    ax.set_xlabel("Spike-in splits with FDR > 10% (%)")
    ax.set_ylabel("Sensitivity, default threshold")
    nm.clean(ax)
    return c


def accuracy_panels(axa, ms, drop_m):
    for ax, (col, lab) in zip(axa, [("mean_loc_true", "Localization-consistent calls\nper comparison"),
                                    ("mean_phys_true", "Known physical interactions\nper comparison")]):
        ends = {}
        for m in ms.method.unique():
            if m in drop_m:
                continue
            g = ms[ms.method == m].sort_values("target")
            if m == nm.TK:
                ax.plot(g.target, g[col], color=nm.C_TK, lw=1.6, marker="o", ms=2.6, zorder=4)
            elif m == nm.UNC:
                ax.plot(g.target, g[col], color=nm.C_UNC, lw=0.9, marker="o", ms=1.8, zorder=3)
            elif m in nm.FOCUS:
                ax.plot(g.target, g[col], color=nm.GREY_F, lw=0.8, marker="o", ms=1.8, zorder=2)
            else:
                ax.plot(g.target, g[col], color=nm.GREY, lw=0.5, zorder=1)
            if m in (nm.TK, nm.UNC) or m in nm.FOCUS:
                ends[m] = g[col].iloc[-1]
        ax.set_xscale("log")
        ax.set_xticks([0.5, 1, 2, 5, 10])
        ax.set_xticklabels(["0.5", "1", "2", "5", "10"])
        ax.minorticks_off()
        ax.set_xlim(0.4, 26)
        ax.spines["bottom"].set_bounds(0.4, 11)
        ax.set_xlabel("False calls allowed per null comparison")
        ax.set_ylabel(lab)
        ax.set_ylim(0, None)
        nm.end_labels(ax, ends, 11.5, gap=0.055 * ax.get_ylim()[1], colours={nm.UNC: nm.C_UNC})
        nm.clean(ax)


def main():
    # data, former Fig. 2
    bm2 = pd.read_csv(f"{f2.bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    sp = pd.read_csv(f"{f2.bf.BM}/spikein_summary.tsv", sep="\t").set_index("method")
    fc = pd.read_csv(f"{f2.bf.BM}/spikein_by_fc.tsv", sep="\t")
    drop2 = set(f2.adv.HIDE) | {f2.TKS}            # the q <= 0.10 setting is not shown (2026-11-17)
    bm2 = bm2.loc[[m for m in bm2.index if m not in drop2]]
    sp = sp.loc[[m for m in sp.index if m not in drop2]]
    # data, former Fig. 3
    ms = pd.read_csv(f"{bf.BM}/matched_fpr_summary.tsv", sep="\t")
    bm = pd.read_csv(f"{bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    calls = pd.read_csv(f"{bf.BM}/benchmark_calls.tsv", sep="\t")
    drop = set(nm.HIDE)
    drop_m = drop | {nm.TKS}
    bm = bm.loc[[m for m in bm.index if m not in drop]]
    zero = calls[~calls.method.isin(drop_m)].groupby("method").n_calls.apply(lambda x: (x == 0).mean())
    rob = f3.robustness()
    src = pd.read_csv(f"{bf.BM}/matched_fpr_by_source.tsv", sep="\t")
    ind = src[src.truth == "Independent"].set_index("method").true_per_comparison_at_5
    ind = ind[[m for m in ind.index if m not in drop_m]]
    jac = bm.median_jaccard_top50.dropna()
    jac = jac[[m for m in jac.index if m not in drop_m]]

    VALS = "tk" if NMSTYLE else "all"
    OUT = f"{bf.FIG}_NMstyle" if NMSTYLE else bf.FIG
    os.makedirs(OUT, exist_ok=True)
    with plt.rc_context():
        nm.rc()
        if NMSTYLE:                                  # compact layout (2026-11-17)
            fig = plt.figure(figsize=(183 * nm.MM, 200 * nm.MM))
            gs = fig.add_gridspec(4, 3, height_ratios=[1.05, 1, 1, 1], hspace=0.5, wspace=0.75, left=0.1,
                                  right=0.98, top=0.975, bottom=0.05)
        else:
            fig = plt.figure(figsize=(183 * nm.MM, 236 * nm.MM))
            gs = fig.add_gridspec(4, 3, height_ratios=[1, 1.05, 1, 1.05], hspace=0.55, wspace=0.95, left=0.105,
                                  right=0.975, top=0.965, bottom=0.05)
        axa = fig.add_subplot(gs[0, 0:2])
        f2.schematic(axa)                            # previous design kept for a (user, 2026-11-17)
        axb = fig.add_subplot(gs[0, 2])
        axc, axd, axe = (fig.add_subplot(gs[1, i]) for i in range(3))
        a = panel_b_min(axb, bm2) if NMSTYLE else f2.panel_b(axb, bm2)
        v, auc = f2.panel_c(axc, bm2, sp)
        c = panel_d_min(axd, sp) if NMSTYLE else f2.panel_d(axd, sp)
        f = f2.panel_e(axe, fc, drop2)

        gsf = gs[2, 0:2].subgridspec(1, 2, wspace=0.55)
        axf = [fig.add_subplot(gsf[j]) for j in range(2)]
        accuracy_panels(axf, ms, drop_m)
        axg = fig.add_subplot(gs[2, 2])
        nm.hbars(axg, zero * 100, (lambda x: f"{x:.1f}%") if NMSTYLE else (lambda x: f"{x:.1f}"),
                 "Comparisons with no calls (%)", better="low", xmax=30 if NMSTYLE else 34, values=VALS)
        axh, axi, axj = (fig.add_subplot(gs[3, i]) for i in range(3))
        nm.hbars(axh, jac, lambda x: f"{x:.2f}", "Top-50 overlap, same bait (Jaccard)" if NMSTYLE else
                 "Top-50 overlap (median Jaccard),\nsame bait, different studies", better="high",
                 xmax=0.15 if NMSTYLE else 0.17, values=VALS)
        nm.hbars(axi, rob.bottom4_projects * 100, lambda x: f"{x:.0f}%", "Projects ranked in bottom four (%)"
                 if NMSTYLE else "Projects in which the method is\namong the 4 worst (%)", better="low",
                 xmax=100 if NMSTYLE else 105, values=VALS)
        nm.hbars(axj, ind, lambda x: f"{x:.1f}", "Independent interactions per comparison" if NMSTYLE else
                 "Independent interactions per\ncomparison at matched error", better="high",
                 xmax=6 if NMSTYLE else 6.4, values=VALS)

        for axx, ch, dx in [(axa, "a", -0.075), (axb, "b", -0.15), (axc, "c", -0.075), (axd, "d", -0.075),
                            (axe, "e", -0.075), (axf[0], "f", -0.075), (axg, "g", -0.15), (axh, "h", -0.1),
                            (axi, "i", -0.12), (axj, "j", -0.13)]:
            nm.letter(fig, axx, ch, dx=dx)
        for ext in ("pdf", "png"):
            fig.savefig(f"{OUT}/Fig2_main.{ext}", dpi=300)
        nm.save_panels(fig, {"a": axa, "b": axb, "c": axc, "d": axd, "e": axe, "f": axf, "g": axg, "h": axh,
                             "i": axi, "j": axj}, f"{OUT}/Fig2_panels", "Fig2")
        plt.close(fig)

    with pd.ExcelWriter(f"{OUT}/Fig2_main_source_data.xlsx") as xw:
        a.to_excel(xw, sheet_name="b_null")
        pd.DataFrame({"null_mean_calls": v, "spikein_auc": auc},
                     index=["uncorrected", "corrected"]).to_excel(xw, sheet_name="c_correction")
        c.to_excel(xw, sheet_name="d_tradeoff")
        f[["method", "level", "sens_5", "sens_default"]].to_excel(xw, sheet_name="e_by_fc", index=False)
        ms[~ms.method.isin(drop_m)].to_excel(xw, sheet_name="f_matched_error", index=False)
        (zero * 100).rename("pct_zero_call").to_excel(xw, sheet_name="g_zero_calls")
        bm.median_jaccard_top50.to_excel(xw, sheet_name="h_reproducibility")
        rob.to_excel(xw, sheet_name="i_robustness")
        ind.rename("independent_per_comparison_at_5").to_excel(xw, sheet_name="j_independent_truth")
    print(f"{OUT}/Fig2_main.pdf")


if __name__ == "__main__":
    main()
