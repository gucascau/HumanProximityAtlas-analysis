#!/usr/bin/env python3
"""Main Figure 3 - accuracy and robustness on 695 real bait-vs-control comparisons.

 a  At matched error (each method's cut-off set on the null splits to give the same false calls per null comparison):
    localization-consistent calls and known physical interactions per comparison.
 b  Rarely fails: % of real comparisons in which the method calls nothing at its default threshold.
 c  Reproducible top hits: same bait gene in different projects, median Jaccard of the top-50 ranked preys.
 d  Robustness: within each comparison the 14 methods are ranked by localization-consistent calls at matched error
    (5 false calls per null comparison); per project the mean rank is ranked again. Bar = % of projects in which the
    method is among the 4 worst; label = % of comparisons.
 e  Independent truth: interactions from sources independent of mass spectrometry and proximity labelling (CORUM,
    HuRI, low-throughput BioGRID) recovered per comparison at matched error (5 false calls per null comparison).
The missing-value-rule comparison (rule_change) is drawn in Extended Data Fig. 2f (ed_benchmark_figures.py).
Toolkit = ProxLabToolkit (robust dependence correction; Rerun_robust); component scores not shown.
Nature Methods style (nm_style.py): 183 mm, Arial, panel letters outside, notes in the legend.
Input: Results/Benchmark/{matched_fpr_summary,matched_fpr_real,benchmark_calls,benchmark_summary,spikein_summary,
       reproducibility_summary,real}.tsv; earlier-rule tables in Results/Benchmark/v1_mixed_rule/
Output: Results/BaitInteractomes/figures/Fig3_main.{pdf,png} + Fig3_main_source_data.xlsx;
        Results/Benchmark/robustness_ranks.tsv
Usage: python3 fig3_main.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("nm", f"{HERE}/../nm_style.py")
nm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nm)
bf = nm.bf
TK = nm.TK
OLD = f"{bf.BM}/v1_mixed_rule"
M14 = ["ProxLabToolkit", "Perseus t-test", "SAINTexpress-spc", "SAINTexpress-int", "Fisher (uncorrected)", "proDA",
       "Limma", "ROTS", "DEP", "DEqMS", "MSstats", "CRAPome FC-A", "MiST", "CompPASS"]


def robustness():
    r = pd.read_csv(f"{bf.BM}/matched_fpr_real.tsv", sep="\t")
    r = r[r.method.isin(M14)].copy()
    r["rank"] = r.groupby("comparison_id").loc_true_5.rank(ascending=False, method="average")
    r["PXD"] = r.comparison_id.str.split("|").str[1]
    comp = r.groupby("method")["rank"].apply(lambda x: (x >= 11).mean())
    pr = r.groupby(["PXD", "method"])["rank"].mean().reset_index()
    pr["prank"] = pr.groupby("PXD")["rank"].rank(method="average")
    proj = pr.groupby("method").prank.apply(lambda x: (x >= 11).mean())
    out = pd.DataFrame({"bottom4_comparisons": comp, "bottom4_projects": proj,
                        "median_rank": r.groupby("method")["rank"].median()})
    out.to_csv(f"{bf.BM}/robustness_ranks.tsv", sep="\t")
    return out


def rule_change(new_root=None):
    """Missing-value rule effect: v1_mixed_rule vs new_root (default: current tables). Pass the pre-correction
    tables (Results/Benchmark/pre_brown) to isolate the rule from later statistical changes."""
    new_root = new_root or bf.BM
    rows = []
    def get(path, idx, col, key="method", **kw):
        t = pd.read_csv(path, sep="\t", **kw)
        t = t[t.target == kw.pop("target")] if False else t
        return t
    for lbl, f, col, better, filt in [
            ("Spike-in sensitivity, default threshold", "spikein_summary.tsv", "sens_default", "high", None),
            ("Spike-in sensitivity, matched error", "spikein_summary.tsv", "sens_5", "high", None),
            ("Spike-in FDR, default threshold", "spikein_summary.tsv", "fdr_pooled", "low", None),
            ("False calls per null comparison", "benchmark_summary.tsv", "null_mean_calls", "low", None),
            ("Localization-consistent calls, matched error", "matched_fpr_summary.tsv", "mean_loc_true", "high", 1.0),
            ("Cross-study reproduced calls, matched error", "reproducibility_summary.tsv", "reproduced_1", "high", None)]:
        vals = []
        for root in (OLD, new_root):
            t = pd.read_csv(f"{root}/{f}", sep="\t")
            t = t.rename(columns={t.columns[0]: "method"}) if "method" not in t.columns else t
            if filt is not None:
                t = t[t.target == filt]
            vals.append(float(t.set_index("method").loc[TK, col]))
        old, new = vals
        imp = (new - old) / old if better == "high" else (old - new) / old
        rows.append(dict(measure=lbl, earlier_rule=old, partial_mnar=new, improvement=imp, better=better))
    return pd.DataFrame(rows)


def main():
    ms = pd.read_csv(f"{bf.BM}/matched_fpr_summary.tsv", sep="\t")
    bm = pd.read_csv(f"{bf.BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    calls = pd.read_csv(f"{bf.BM}/benchmark_calls.tsv", sep="\t")
    drop = set(nm.HIDE)
    # at matched error the sensitive setting ranks proteins exactly like the default: shown only at default thresholds
    drop_m = drop | {nm.TKS}
    bm = bm.loc[[m for m in bm.index if m not in drop]]
    zero = calls[~calls.method.isin(drop)].groupby("method").n_calls.apply(lambda x: (x == 0).mean())
    rob = robustness()
    src = pd.read_csv(f"{bf.BM}/matched_fpr_by_source.tsv", sep="\t")
    ind = src[src.truth == "Independent"].set_index("method").true_per_comparison_at_5
    ind = ind[[m for m in ind.index if m not in drop_m]]

    with plt.rc_context():
        nm.rc()
        fig = plt.figure(figsize=(183 * nm.MM, 125 * nm.MM))
        gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=0.95, left=0.105, right=0.975, top=0.93, bottom=0.08)

        # a  accuracy at matched error: localization-consistent calls and known physical interactions
        gsa = gs[0, 0:2].subgridspec(1, 2, wspace=0.55)
        axa = []
        for j_, (col, lab) in enumerate([("mean_loc_true", "Localization-consistent calls\nper comparison"),
                                         ("mean_phys_true", "Known physical interactions\nper comparison")]):
            ax = fig.add_subplot(gsa[j_])
            axa.append(ax)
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

        # b  rarely fails (default thresholds)
        axb = ax = fig.add_subplot(gs[0, 2])
        nm.hbars(ax, zero * 100, lambda v: f"{v:.1f}", "Comparisons with no calls (%)", better="low", xmax=34)

        # c  reproducible top hits
        axc = ax = fig.add_subplot(gs[1, 0])
        jac = bm.median_jaccard_top50.dropna()
        nm.hbars(ax, jac[[m for m in jac.index if m not in drop_m]], lambda v: f"{v:.2f}",
                 "Top-50 overlap (median Jaccard),\nsame bait, different studies", better="high", xmax=0.17)

        # d  rarely among the worst
        axd = ax = fig.add_subplot(gs[1, 1])
        nm.hbars(ax, rob.bottom4_projects * 100, lambda v: f"{v:.0f}%",
                 "Projects in which the method is\namong the 4 worst (%)", better="low", xmax=105)

        # e  independent interactions at matched error
        axe = ax = fig.add_subplot(gs[1, 2])
        nm.hbars(ax, ind, lambda v: f"{v:.1f}", "Independent interactions per\ncomparison at matched error",
                 better="high", xmax=6.4)

        for axx, ch, dx in [(axa[0], "a", -0.075), (axb, "b", -0.15), (axc, "c", -0.1), (axd, "d", -0.12),
                            (axe, "e", -0.13)]:
            nm.letter(fig, axx, ch, dx=dx)
        for ext in ("pdf", "png"):
            fig.savefig(f"{bf.FIG}/Fig3_main.{ext}", dpi=300)
        plt.close(fig)

    with pd.ExcelWriter(f"{bf.FIG}/Fig3_main_source_data.xlsx") as xw:
        ms[~ms.method.isin(drop_m)].to_excel(xw, sheet_name="a_matched_error", index=False)
        (zero * 100).rename("pct_zero_call").to_excel(xw, sheet_name="b_zero_calls")
        bm.median_jaccard_top50.to_excel(xw, sheet_name="c_reproducibility")
        rob.to_excel(xw, sheet_name="d_robustness")
        ind.rename("independent_per_comparison_at_5").to_excel(xw, sheet_name="e_independent_truth")
    print(rob.sort_values("bottom4_projects").round(3).to_string())
    print(f"{bf.FIG}/Fig3_main.pdf/.png")


if __name__ == "__main__":
    main()
