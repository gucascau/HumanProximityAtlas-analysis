#!/usr/bin/env python3
"""Supplementary figure: the real-data benchmark does not depend on the toolkit-based comparison QC.

 a  toolkit-based QC vs method-independent QC from raw intensities (qc_independent.py): comparisons per class.
 b  raw-intensity descriptors of the comparisons removed by the '> 50 % of proteins called' rule vs passing ones:
    bait log2 enrichment and median log2 fold change of shared proteins (global shift).
 c  localization-consistent calls per comparison at the null-matched cut-off (1 false call per null split) for each
    method, on the published set (toolkit QC), the raw-intensity QC set and all comparisons; Kendall tau vs Fig. 3.
 d  ProxLabToolkit paired win rate (comparisons in which it makes more localization-consistent calls) against each
    method, per set.
Inputs: Results/Benchmark/all_comparisons.tsv, qc_sensitivity/{summary,ranks,winrates}.tsv
Output: Results/BaitInteractomes/figures/ED_qc_sensitivity.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = nm.INK, nm.INK2, nm.GREY_D, "#ffffff"
BLUE, ORANGE, GREY = nm.NAVY[3], "#D55E00", nm.GREY
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
SETS = [("toolkit QC (Fig. 3)", "Toolkit QC\n(Fig. 2)"), ("raw QC (method-independent)", "Raw-intensity\nQC"),
        ("all comparisons (no QC)", "All\ncomparisons")]


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.5, length=2, width=0.5)
    if grid:
        pass  # no grid lines (Nature Methods style)
        ax.set_axisbelow(True)


def main():
    nm.rc()
    a = pd.read_csv(f"{BM}/all_comparisons.tsv", sep="\t")
    a = a[~a.comparison_id.str.contains("PXD058982")]   # duplicate deposition, excluded throughout
    s = pd.read_csv(f"{BM}/qc_sensitivity/summary.tsv", sep="\t")
    rk = pd.read_csv(f"{BM}/qc_sensitivity/ranks.tsv", sep="\t")
    w = pd.read_csv(f"{BM}/qc_sensitivity/winrates.tsv", sep="\t")

    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.55, left=0.075, right=0.985, top=0.95, bottom=0.08,
                          width_ratios=[1, 1, 1.25])

    # a  QC agreement
    ax = fig.add_subplot(gs[0, 0])
    tk = ["ok", "bait_not_enriched", "high_frac_DEP", "no_DEPs"]
    tkl = ["passed", "bait not\nenriched", "> 50%\ncalled", "no calls"]
    ct = pd.crosstab(a.qc_toolkit, a.qc_raw).reindex(index=tk).fillna(0)
    x = np.arange(len(tk))
    raw_ok = ct.get("ok", 0)
    raw_fail = ct.sum(axis=1) - raw_ok
    ax.bar(x, raw_ok, 0.62, color=BLUE, lw=0, label="passes raw-intensity QC")
    ax.bar(x, raw_fail, 0.62, bottom=raw_ok, color=GREY, lw=0, label="fails raw-intensity QC")
    for xi, o, f_ in zip(x, raw_ok, raw_fail):
        ax.text(xi, o + f_ + 12, f"{int(o)}/{int(o + f_)}", ha="center", fontsize=5.0, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels(tkl, fontsize=5.0)
    ax.set_ylabel("Comparisons", fontsize=5.4, color=INK2)
    ax.set_xlabel("Toolkit-based QC", fontsize=5.4, color=INK2)
    ax.set_ylim(0, 800)
    ax.legend(fontsize=5.0, frameon=False, loc="upper right")
    ax.set_title("a  Two QC definitions", **TL)
    style(ax)

    # b  raw descriptors
    ax = fig.add_subplot(gs[0, 1])
    grp = [("ok", "passed", BLUE), ("high_frac_DEP", "> 50% called", ORANGE), ("bait_not_enriched", "bait not\nenriched", GREY)]
    data = [a.loc[a.qc_toolkit == g, "raw_bait_lfc"].dropna().clip(-2, 20) for g, _, _ in grp]
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=INK, lw=0.9),
                    whiskerprops=dict(color=MUTED, lw=0.6), capprops=dict(color=MUTED, lw=0.6))
    for b_, (_, _, c) in zip(bp["boxes"], grp):
        b_.set(facecolor=c, alpha=0.6, edgecolor=c)
    ax.axhline(1, color=MUTED, ls="--", lw=0.6)
    ax.set_xticks(range(1, 4))
    ax.set_xticklabels([l for _, l, _ in grp], fontsize=5.0)
    ax.set_ylabel("Bait raw log2 enrichment", fontsize=5.4, color=INK2)
    med = a.groupby("qc_toolkit").raw_median_lfc_shared.median()
    ax.text(0.03, 0.97, "median shift of shared proteins\n" + "; ".join(f"{l.splitlines()[0]} {med[g]:+.2f}"
            for g, l, _ in grp), transform=ax.transAxes, va="top", fontsize=5.0, color=INK2)
    ax.set_ylim(-2, 26)
    ax.set_title("b  Excluded comparisons look normal", **TL)
    style(ax)

    # c  slope chart of mean localization-consistent calls
    ax = fig.add_subplot(gs[0, 2])
    col = "mean_loc_true_1.0"
    piv = s.pivot(index="method", columns="set", values=col)[[k for k, _ in SETS]].dropna()
    piv = piv.sort_values(SETS[0][0], ascending=False)
    for m, r in piv.iterrows():
        c = BLUE if m == "ProxLabToolkit" else GREY
        ax.plot(range(3), r.values, "-o", color=c, ms=2.5, lw=1.3 if m == "ProxLabToolkit" else 0.7,
                zorder=3 if m == "ProxLabToolkit" else 2)
        if r.values[-1] > 15 or m == "ProxLabToolkit":
            ax.text(2.08, r.values[-1], m.replace(" (uncorrected)", " uncorr.").replace("SAINTexpress", "SAINTx"),
                    va="center", fontsize=5.0, color=BLUE if m == "ProxLabToolkit" else INK2)
    taus = rk[rk.metric == col].set_index("set").kendall_tau_vs_fig3
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"{l}\nτ = {taus[k]:.2f}" for k, l in SETS], fontsize=5.0)
    ax.set_xlim(-0.2, 2.9)
    ax.set_ylabel("Localization-consistent calls per\ncomparison (1 null call per split)", fontsize=5.2,
                  color=INK2)
    ax.set_title("c  Method ranking", **TL)
    style(ax)

    # d  win rates
    ax = fig.add_subplot(gs[1, :])
    ww = w[w.metric == "loc_true_1.0"].pivot(index="method", columns="set", values="toolkit_better")
    ww = ww[[k for k, _ in SETS] + ["failed toolkit QC only"]].sort_values(SETS[0][0], ascending=False)
    x = np.arange(len(ww))
    cols = [BLUE, nm.NAVY[2], nm.NAVY[1], ORANGE]
    labs = [l.replace("\n", " ") for _, l in SETS] + ["failed toolkit QC only"]
    for k, (c_, lab) in enumerate(zip(ww.columns, labs)):
        ax.bar(x + (k - 1.5) * 0.2, ww[c_] * 100, 0.19, color=cols[k], lw=0, label=lab)
    ax.axhline(50, color=MUTED, ls="--", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace(" (uncorrected)", "\n(uncorrected)").replace("SAINTexpress-", "SAINTexpress\n")
                        .replace("CRAPome ", "CRAPome\n").replace("Perseus ", "Perseus\n") for m in ww.index],
                       fontsize=5.0)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Comparisons in which ProxLabToolkit makes\nmore localization-consistent calls (%)", fontsize=5.2,
                  color=INK2)
    ax.legend(fontsize=5.0, frameon=False, ncol=4, loc="upper right")
    ax.set_title("d  ProxLabToolkit paired win rate at the null-matched cut-off", **TL)
    style(ax)

    panels = nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_qc_sensitivity.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/ED_qc_sensitivity_panels", "qc_sensitivity_")
    with pd.ExcelWriter(f"{FIG}/ED_qc_sensitivity_source_data.xlsx") as xw:
        a.drop(columns=[c for c in a.columns if c.endswith("_cols") or c.endswith("_dir")]).to_excel(
            xw, sheet_name="a_b_comparisons", index=False)
        s.to_excel(xw, sheet_name="c_summary", index=False)
        rk.to_excel(xw, sheet_name="c_ranks", index=False)
        w.to_excel(xw, sheet_name="d_winrates", index=False)
    print("written ED_qc_sensitivity")


if __name__ == "__main__":
    main()
