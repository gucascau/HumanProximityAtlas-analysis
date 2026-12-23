#!/usr/bin/env python3
"""Main Figure 2 - ProxLabToolkit gives calibrated calls (Nature Methods style: 183 mm wide, Arial 5-7 pt, bold
lowercase 8-pt panel letters, no in-panel titles or notes - those are in the legend -, muted navy ramp + greys).

 a  Benchmark design: the three benchmark arms (null splits, spike-ins, real comparisons) and what each measures.
 b  Few false calls: % of the null comparisons (every call false) with >= 1 call; right column = mean false calls.
 c  Dependence correction: the same six-method combination without / with the correction - mean false calls per null
    comparison; spike-in ROC AUC below each bar (ranking unchanged).
 d  Controlled and sensitive: spike-in sensitivity at each method's default threshold vs % of spike-in splits with
    false-discovery proportion > 10 %; toolkit at q <= 0.05 (default) and q <= 0.10 (sensitive option).
 e  Sensitivity by planted effect size at matched error (5 false calls per null split).
Real comparisons are not used here (they are Fig. 3). Toolkit = robust dependence correction (Rerun_robust).
Input: Results/Benchmark/{benchmark_summary,spikein_summary,spikein_by_fc}.tsv
Output: Results/BaitInteractomes/figures/Fig2_main.{pdf,png} + Fig2_main_source_data.xlsx
Usage: python3 fig2_main.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, f"{HERE}/{file}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


adv = _load("adv", "fig_toolkit_advantages.py")
ed = _load("ed", "../extended_data/ed1_ed2_collection_calibration.py")
bf = adv.bf
TK, UNC, SHORT = adv.TK, adv.UNC, adv.SHORT
TKS = bf.TK_SENS                                                   # toolkit, sensitive setting (q <= 0.10)
NAVY, INK, INK2, MM = ed.NM_NAVY, ed.NM_INK, ed.NM_INK2, ed.MM
C_TK, C_TKS, C_UNC = NAVY[3], NAVY[2], NAVY[1]
C_OTHER, C_FOCUS, C_BAND = "#bdbcb6", "#77766f", "#f1f0ec"
# methods drawn darker and labelled in e (all others thin light grey). The colours and TL are only for the older
# Fig. 3 script (fig3_main.py imports them); this figure draws FOCUS methods in grey.
FOCUS = {"SAINTexpress-int": "#eb6834", "DEP": "#1baf7a", "Perseus t-test": "#e34948", "proDA": "#6250d6"}
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")


def colour(m):
    return {TK: C_TK, TKS: C_TKS, UNC: C_UNC}.get(m, C_OTHER)


def name(m):
    return {TK: "ProxLabToolkit", TKS: "ProxLabToolkit (q ≤ 0.10)", UNC: "Uncorrected"}.get(m, SHORT.get(m, m))


def box(ax, x, y, w, h, fc="white", ec=NAVY[2], lw=0.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.01", fc=fc, ec=ec, lw=lw,
                                clip_on=False))


def bench_counts():
    """Scored null splits, scored spike-ins, real comparisons and projects (ProxLabToolkit rows of the benchmark)."""
    nul = pd.read_csv(f"{bf.BM}/benchmark_null.tsv", sep="\t")
    sp = pd.read_csv(f"{bf.BM}/spikein_summary.tsv", sep="\t").set_index("method")
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    return (nul[nul.method == "ProxLabToolkit"].null.nunique(), int(sp.loc["ProxLabToolkit", "comparisons"]),
            len(real), real.tk_dataset.nunique())


def schematic(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    box(ax, 0.0, 0.83, 1.0, 0.14, fc=NAVY[0], ec=NAVY[2])
    ax.text(0.5, 0.9, "Same input for every method (one FragPipe matrix per comparison)\n"
            "ProxLabToolkit vs 13 published methods, each at its default threshold",
            ha="center", va="center", fontsize=6, color=INK, linespacing=1.3)
    n_null, n_spike, n_real, n_proj = bench_counts()
    arms = [("Null splits", f"{n_null} splits", "controls split into\n'bait' and 'control' groups", "every call is false",
             "false calls (b, c)"),
            ("Spike-ins", f"{n_spike} splits", "100 proteins raised 0.75–3\nlog2FC in pseudo-bait runs", "known truth",
             "FDR and sensitivity (d, e)"),
            ("Real comparisons", f"{n_real} comparisons, {n_proj} projects", "bait vs matched controls", "independent references",
             "localization, interactions,\nreproducibility (f–j)")]
    w, gap = 0.31, 0.035
    for i, (t, n, how, truth, metric) in enumerate(arms):
        x = i * (w + gap)
        box(ax, x, 0.02, w, 0.71)
        ax.add_patch(FancyArrowPatch((x + w / 2, 0.83), (x + w / 2, 0.735), arrowstyle="-|>", mutation_scale=6,
                                     lw=0.5, color=NAVY[2]))
        ax.text(x + w / 2, 0.66, t, ha="center", va="top", fontsize=6.5, fontweight="bold", color=INK)
        ax.text(x + w / 2, 0.56, n, ha="center", va="top", fontsize=5.5, color=NAVY[3])
        ax.text(x + w / 2, 0.39, how, ha="center", va="center", fontsize=5.5, color=INK2, linespacing=1.25)
        ax.text(x + w / 2, 0.23, truth, ha="center", va="center", fontsize=5.5, color=INK, fontstyle="italic")
        ax.text(x + w / 2, 0.1, metric, ha="center", va="center", fontsize=5.5, color=INK2, linespacing=1.2)


def panel_b(ax, bm):
    """b  null calibration"""
    a = bm[["null_frac_any", "null_mean_calls"]].dropna().sort_values("null_frac_any")
    y = np.arange(len(a))[::-1]
    ax.barh(y, a.null_frac_any * 100, color=[colour(m) for m in a.index], height=0.7, lw=0)
    for yi, m in zip(y, a.index):
        hi = m in (TK, TKS)
        ax.text(131, yi, f"{a.loc[m, 'null_mean_calls']:.1f}", va="center", ha="right", fontsize=5.5,
                color=INK if hi else INK2, fontweight="bold" if hi else "normal")
    ax.text(131, len(a) - 0.3, "Mean", ha="right", va="bottom", fontsize=5.5, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([name(m) for m in a.index], fontsize=5.5)
    for t, m in zip(ax.get_yticklabels(), a.index):
        if m in (TK, TKS):
            t.set_fontweight("bold")
    ax.set_xlim(0, 132)
    ax.set_ylim(-0.6, len(a) - 0.1)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Null comparisons with ≥ 1 false call (%)")
    ed.nm_style(ax)
    return a


def panel_c(ax, bm, sp):
    """c  dependence correction"""
    v = [bm.loc[UNC, "null_mean_calls"], bm.loc[TK, "null_mean_calls"]]
    auc = [sp.loc[UNC, "auc"], sp.loc[TK, "auc"]]
    ax.bar([0, 1], v, color=[C_UNC, C_TK], width=0.55, lw=0)
    for i, val in enumerate(v):
        ax.text(i, val + max(v) * 0.02, f"{val:.1f}", ha="center", va="bottom", fontsize=6, color=INK,
                fontweight="bold" if i else "normal")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Uncorrected\nAUC {auc[0]:.3f}", f"Corrected\nAUC {auc[1]:.3f}"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, max(v) * 1.15)
    ax.set_ylabel("Mean false calls per null comparison")
    ed.nm_style(ax)
    return v, auc


def panel_d(ax, sp):
    """d  sensitivity vs error control"""
    c = sp[["frac_fdp_over_10pct", "sens_default"]].dropna()
    ax.axvspan(0, 20, color=C_BAND, zorder=0, lw=0)
    for m, r in c.iterrows():
        hi = m in (TK, TKS)
        ax.scatter(r.frac_fdp_over_10pct * 100, r.sens_default, s=30 if hi else 12, color=colour(m),
                   edgecolor="white", linewidth=0.5, zorder=3 if hi else 2)
    for m, r in c.iterrows():
        if m == "CRAPome FC-B":                       # identical to CRAPome-A: one label
            continue
        hi = m in (TK, TKS)
        dx, dy, ha = LABEL_D.get(m, (2.0, 0.0, "left"))
        ax.text(r.frac_fdp_over_10pct * 100 + dx, r.sens_default + dy,
                "CRAPome-A/B" if m == "CRAPome FC-A" else name(m), fontsize=5.5 if hi else 5,
                ha=ha, va="center", color=INK if hi else INK2, fontweight="bold" if hi else "normal")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 0.9)
    ax.set_xlabel("Spike-in splits with > 10% false discoveries (%)")
    ax.set_ylabel("Sensitivity at default threshold")
    ed.nm_style(ax)
    return c


def panel_e(ax, fc, drop):
    """e  sensitivity by planted fold change at matched error"""
    f = fc[fc.stratum == "log2FC"].copy()
    f["level"] = f.level.astype(float)
    ends = {}
    for m in f.method.unique():
        if m in drop or m in (TK, TKS, UNC):
            continue
        g = f[f.method == m].sort_values("level")
        foc = m in FOCUS
        ax.plot(g.level, g.sens_5, color=C_FOCUS if foc else C_OTHER, lw=0.8 if foc else 0.5,
                marker="o" if foc else None, ms=1.8, zorder=2 if foc else 1)
        if foc:
            ends[m] = g.sens_5.iloc[-1]
    g = f[f.method == TK].sort_values("level")
    ax.plot(g.level, g.sens_5, color=C_TK, lw=1.6, marker="o", ms=2.6, zorder=3)
    ends[TK] = g.sens_5.iloc[-1]
    # direct labels at the right end, spread so they do not overlap
    order = sorted(ends, key=ends.get)
    ys, last = {}, -1
    for m in order:
        ys[m] = max(ends[m], last + 0.055)
        last = ys[m]
    for m in order:
        ax.text(3.2, ys[m], name(m), fontsize=5.5 if m == TK else 5, va="center",
                color=C_TK if m == TK else INK2, fontweight="bold" if m == TK else "normal")
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.68, 6.4)
    ax.set_xticks([0.75, 1, 1.5, 2, 3])
    ax.set_xticklabels(["0.75", "1", "1.5", "2", "3"])
    ax.minorticks_off()
    ax.spines["bottom"].set_bounds(0.68, 3.1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Planted log2 fold change")
    ax.set_ylabel("Sensitivity at matched error")
    ed.nm_style(ax)
    return f


def main():
    bm = pd.read_csv(f"{bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    sp = pd.read_csv(f"{bf.BM}/spikein_summary.tsv", sep="\t").set_index("method")
    fc = pd.read_csv(f"{bf.BM}/spikein_by_fc.tsv", sep="\t")
    drop = adv.HIDE
    bm, sp = bm.loc[[m for m in bm.index if m not in drop]], sp.loc[[m for m in sp.index if m not in drop]]

    with plt.rc_context():
        ed.nm_rc()
        fig = plt.figure(figsize=(183 * MM, 128 * MM))
        gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.45, wspace=0.62, width_ratios=[1, 1, 1],
                              left=0.07, right=0.97, top=0.95, bottom=0.09)
        axa = fig.add_subplot(gs[0, 0:2])
        schematic(axa)

        axb, axc = fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 0])
        axd, axe = fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2])
        a = panel_b(axb, bm)
        v, auc = panel_c(axc, bm, sp)
        c = panel_d(axd, sp)
        f = panel_e(axe, fc, drop)

        for axx, letter, dx in [(axa, "a", -0.045), (axb, "b", -0.17), (axc, "c", -0.065), (axd, "d", -0.065),
                                (axe, "e", -0.065)]:
            ed.nm_letter(fig, axx, letter, dx=dx)

        for ext in ("pdf", "png"):
            fig.savefig(f"{bf.FIG}/Fig2_main.{ext}", dpi=300)
        plt.close(fig)

        # each data panel as its own file (same drawing code, ~1/3 page width)
        os.makedirs(f"{bf.FIG}/Fig2_panels", exist_ok=True)
        for key, size, draw in [("b", (66, 62), lambda ax: panel_b(ax, bm)),
                                ("c", (61, 58), lambda ax: panel_c(ax, bm, sp)),
                                ("d", (61, 58), lambda ax: panel_d(ax, sp)),
                                ("e", (66, 58), lambda ax: panel_e(ax, fc, drop))]:
            fp = plt.figure(figsize=(size[0] * MM, size[1] * MM))
            draw(fp.add_subplot(111))
            for ext in ("pdf", "png"):
                fp.savefig(f"{bf.FIG}/Fig2_panels/Fig2{key}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.02)
            plt.close(fp)
    with pd.ExcelWriter(f"{bf.FIG}/Fig2_main_source_data.xlsx") as xw:
        a.to_excel(xw, sheet_name="b_null")
        pd.DataFrame({"null_mean_calls": v, "spikein_auc": auc},
                     index=["uncorrected", "corrected"]).to_excel(xw, sheet_name="c_correction")
        c.to_excel(xw, sheet_name="d_tradeoff")
        f[["method", "level", "sens_5", "sens_default"]].to_excel(xw, sheet_name="e_by_fc", index=False)
    print(f"{bf.FIG}/Fig2_main.pdf/.png")


# panel d label offsets (x in % points, y in sensitivity, alignment); default = right of the point
LABEL_D = {TKS: (-9.0, 0.055, "left"), "SAINTexpress-int": (1.0, -0.035, "left"), "DEP": (2.0, 0.012, "left"),
           "DEqMS": (2.0, -0.012, "left"), "SAINTexpress-spc": (0.0, -0.035, "center"), "Limma": (2.0, 0.008, "left")}

if __name__ == "__main__":
    main()
