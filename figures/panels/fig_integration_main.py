#!/usr/bin/env python3
"""Extended Data Fig. 9 (2026-11-14): integrating studies improves protein localization (formerly Fig_integration_main;
rerun on the vote-based atlas, Nature Methods style via nm_style.retrofit_letters).

 a  design (Human Cell Map projects excluded from construction; same matrix for every method; references)
 b  agreement above chance vs coverage, NMF and simpler methods on the same matrix (Human Cell Map, HPA); diamonds =
    NMF map at its own confidence tiers
 c  integration-only proteins (no single project binds them with >= 2 baits): integrated vs best-single-project
    prediction, same proteins
 d  adding projects: agreement on the proteins a random subset of projects covers vs the full map on the same proteins
 e  temporal transfer: maps trained on pre-2023 projects, integrated vs best single project, later baits
 f  integration gain on the same proteins: integrated - best single project (paired; 95% bootstrap CI), Human Cell
    Map and HPA; values for NMF and kNN printed
 g  Human Cell Map alone vs the integrated atlas against HPA on shared proteins, at the atlas High+Medium tier, and
    the atlas on proteins the Human Cell Map does not localize (hcm_vs_atlas.py)
'Best single project' (c-f): for each protein, the project in which the most baits bind it (ties: the project with
more baits), chosen from the binding data alone, without any reference labels; the single-project prediction uses only
that project's data (every protein bound by >= 1 of its baits). Paired comparisons use proteins placed by both.
Output: Results/BaitInteractomes/figures/Fig_integration_main.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

import fig_integration_benchmark as fib  # noqa: E402

B, MB, FIG = fib.B, fib.MB, fib.FIG
INK, INK2, MUTED, TL, M, REFS, style = fib.INK, fib.INK2, fib.MUTED, fib.TL, fib.M, fib.REFS, fib.style
HV = f"{B}/Results/BaitInteractomes/integrated/hcm_vs_atlas"
METHS_T = ["nmf", "knn", "kmeans", "project_vote", "bait_vote", "top_bait"]


def main():
    nm.rc()
    cu = pd.read_csv(f"{MB}/q2_curves.tsv", sep="\t")
    cu = cu[cu.setting == "noHCM"]
    ti = pd.read_csv(f"{MB}/q2_nmf_tiers_vs_knn.tsv", sep="\t")
    ti = ti[ti.setting == "noHCM"]
    io = pd.read_csv(f"{MB}/q1_integration_only.tsv", sep="\t")
    sub = pd.read_csv(f"{MB}/q1_subsampling.tsv", sep="\t")
    tm = pd.read_csv(f"{MB}/temporal_methods.tsv", sep="\t")
    q = pd.read_csv(f"{MB}/q1_single_vs_integrated.tsv", sep="\t")
    q = q[q.source.str.contains("paired") & (q.reference != "UniProt")]
    hv = pd.read_csv(f"{HV}/summary.tsv", sep="\t")
    hp = pd.read_csv(f"{HV}/paired.tsv", sep="\t")
    n_prot = pd.read_csv(f"{MB}/predictions_integrated_noHCM.tsv.gz", sep="\t", usecols=["protein"]).protein.nunique()

    fig = plt.figure(figsize=(7.2, 9.4))
    axa = fig.add_axes([0.07, 0.89, 0.915, 0.07])
    log = open(f"{MB}/run_vote.log").read()                     # matrix size from the benchmark run
    mm = re.search(r"noHCM: matrix (\d+) proteins x (\d+) baits from (\d+) projects", log)
    fib.panel_a(axa, (int(mm.group(1)), int(mm.group(2))), int(mm.group(3)))
    gs = fig.add_gridspec(3, 1, hspace=0.55, left=0.075, right=0.985, top=0.84, bottom=0.05,
                          height_ratios=[1, 1.05, 0.95])
    r2 = gs[0].subgridspec(1, 5, wspace=0.55, width_ratios=[1, 1, 0.12, 0.8, 0.8])
    r3 = gs[1].subgridspec(1, 3, wspace=0.62, width_ratios=[1.0, 1.0, 1.1])
    r4 = gs[2].subgridspec(1, 2, wspace=0.3, width_ratios=[1.6, 1])

    # b accuracy-coverage
    for j, (ref, lab) in enumerate(REFS):
        ax = fig.add_subplot(r2[j])
        for meth in ["top_bait", "bait_vote", "kmeans", "project_vote", "knn", "nmf"]:
            d = cu[(cu.method == meth) & (cu.reference == ref)]
            name, col, ls = M[meth]
            ax.plot(d.coverage * 100, d.lift * 100, ls, color=col, lw=1.5 if meth == "nmf" else 1.0, label=name)
        t = ti[ti.reference == ref]
        for r in t[t.tier.isin(["High", "High+Medium"])].itertuples():
            yy = (r.nmf_agreement - r.nmf_baseline) * 100
            ax.plot(r.coverage * 100, yy, "D", color=nm.NAVY[3], ms=4, mec="white", mew=0.6, zorder=5)
            ax.annotate("High" if r.tier == "High" else "High+Med.", (r.coverage * 100, yy), (4, 4),
                        textcoords="offset points", fontsize=5.0, color=nm.NAVY[3])
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 72 if ref == "Human Cell Map" else 52)
        ax.set_xlabel("Coverage (%, most confident first)", fontsize=5.2, color=INK2)
        if j == 0:
            ax.set_ylabel("Agreement above chance\n(percentage points)", fontsize=5.4, color=INK2)
            ax.set_title("b  Same matrix, different methods", **TL)
        ax.text(0.97, 0.97, lab, transform=ax.transAxes, ha="right", va="top", fontsize=5.2, color=INK,
                fontweight="bold")
        style(ax, "both")
        if j == 1:
            h, l_ = ax.get_legend_handles_labels()
    fig.legend(h[::-1], l_[::-1], loc="upper left", bbox_to_anchor=(0.07, 0.6), ncol=6, fontsize=5.0,
               frameon=False, handlelength=1.6, columnspacing=1.0)

    # c integration-only
    meths = ["nmf", "knn", "project_vote", "bait_vote"]
    for j, (ref, lab) in enumerate(REFS):
        ax = fig.add_subplot(r2[3 + j])
        x = np.arange(len(meths))
        for k, (src, off, alpha) in enumerate((("best single project", -0.19, 0.35), ("integrated", 0.19, 1.0))):
            d = io[(io.reference == ref) & (io.source == src)].set_index("method").reindex(meths)
            ax.bar(x + off, d.agreement * 100, 0.36, color=[M[m][1] for m in meths], alpha=alpha, lw=0)
            ax.hlines(d.baseline * 100, x + off - 0.17, x + off + 0.17, color=INK, lw=0.8)
        n = int(io[(io.reference == ref) & (io.source == "integrated")].n_predicted.iloc[0])
        ax.set_xticks(x)
        ax.set_xticklabels(["NMF", "kNN", "proj.\nvote", "bait\nvote"], fontsize=5.0)
        ax.set_ylim(0, 80)
        ax.text(0.03, 0.97, f"{lab}\nn = {n}", transform=ax.transAxes, va="top", fontsize=5.0, color=INK)
        if j == 0:
            ax.set_ylabel("Agreement (%)", fontsize=5.4, color=INK2)
            ax.set_title(f"c  Integration-only proteins ({int(io.n_integration_only.iloc[0]):,})", **TL)
            pass
        style(ax)

    # d adding projects
    ax = fig.add_subplot(r3[0])
    for meth in ["project_vote", "nmf"]:
        g = sub[(sub.method == meth) & (sub.reference == "Human Cell Map")]
        d, sd = g.groupby("n_projects").mean(numeric_only=True), g.groupby("n_projects").std(numeric_only=True)
        name, col, _ = M[meth]
        ax.errorbar(d.index, d.agreement_covered * 100, yerr=sd.agreement_covered.fillna(0) * 100, fmt="-o",
                    color=col, ms=3, lw=1, capsize=1.5, label=f"{name}: subset")
        ax.plot(d.index, d.full_map_on_same * 100, "--", color=col, lw=0.9, label=f"{name}: full map, same proteins")
    d = sub[(sub.method == "nmf") & (sub.reference == "Human Cell Map")].groupby("n_projects").coverage.mean()
    for xv, c in d.items():
        ax.text(xv, 14, f"{c:.0%}", ha="center", fontsize=5.0, color=MUTED)
    ax.set_xscale("log")
    ax.set_xticks(list(d.index))
    ax.set_xticklabels([str(int(v)) for v in d.index])
    ax.minorticks_off()
    ax.set_ylim(10, 88)
    ax.set_xlim(3.5, 100)
    ax.set_xlabel("Projects combined (random subsets)", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agreement with Human Cell Map (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper left", handlelength=1.6)
    ax.set_title("d  Adding projects", **TL)
    style(ax, "both")

    # e temporal transfer
    ax = fig.add_subplot(r3[1])
    y = np.arange(len(METHS_T))[::-1]
    t = tm[tm.coverage == 0.5]
    for yi, meth in zip(y, METHS_T):
        col = M[meth][1]
        for src, dy, mfc in (("best single project", -0.15, "white"), ("integrated", 0.15, col)):
            r = t[(t.method == meth) & (t.source == src)].iloc[0]
            ax.errorbar(r.MH_OR, yi + dy, xerr=[[r.MH_OR - r.lo], [r.hi - r.MH_OR]], fmt="o", color=col, mfc=mfc,
                        ms=3.3, lw=0.8, capsize=1.2)
    ax.axvline(1, color=MUTED, ls="--", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([M[m][0] for m in METHS_T], fontsize=5.0)
    ax.set_xlim(0.9, 3.4)
    ax.set_xlabel("Odds ratio, later baits bind predicted\nproteins (top 50%; 95% CI)", fontsize=5.2, color=INK2)
    ax.text(0.98, 0.03, "open: best single project\nfilled: integrated", transform=ax.transAxes, ha="right",
            fontsize=5.0, color=INK2)
    ax.set_title("e  Temporal transfer", **TL)
    style(ax, "x")

    # f paired integration gain
    ax = fig.add_subplot(r3[2])
    for k, (ref, mk) in enumerate((("Human Cell Map", "o"), ("HPA imaging", "s"))):
        for yi, meth in zip(y, METHS_T):
            r = q[(q.method == meth) & (q.reference == ref)].iloc[0]
            ns = r.lo <= 0 <= r.hi
            ax.errorbar(r.agreement * 100, yi + (0.15 if k == 0 else -0.15),
                        xerr=[[(r.agreement - r.lo) * 100], [(r.hi - r.agreement) * 100]], fmt=mk,
                        color=M[meth][1], ms=3.2, lw=0.8, capsize=1.2, mfc="white" if ns else M[meth][1],
                        label=ref if meth == "nmf" else None)
    for yi, meth in zip(y, METHS_T):
        if meth in ("nmf", "knn"):
            a = q[(q.method == meth) & (q.reference == "Human Cell Map")].iloc[0]
            b = q[(q.method == meth) & (q.reference == "HPA imaging")].iloc[0]
            ax.text(16.5, yi, f"HCM {a.agreement * 100:+.1f}\nHPA {b.agreement * 100:+.1f}", va="center",
                    fontsize=5.0, color=M[meth][1], fontweight="bold")
    ax.axvline(0, color=MUTED, ls="--", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([M[m][0] for m in METHS_T], fontsize=5.0)
    ax.set_xlim(-3, 22)
    ax.set_xlabel("Integrated − best single project\n(agreement, points; same proteins)", fontsize=5.2, color=INK2)
    lg = ax.legend(fontsize=5.0, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.99), ncol=2,
                   handletextpad=0.2)
    for hnd in lg.legend_handles:
        hnd.set_color(INK2)
    ax.set_title("f  Integration gain", loc="left", fontsize=7, color=INK, fontweight="bold", pad=10)
    style(ax, "x")

    # g Human Cell Map alone vs atlas
    ax = fig.add_subplot(r4[0])
    groups = [("shared proteins", ["Human Cell Map", "Integrated atlas", "Integrated atlas without HCM data"],
               "all shared proteins"),
              ("shared, atlas High+Medium", ["Human Cell Map", "Integrated atlas"], "atlas High + Medium"),
              ("atlas only (not localized by HCM)", ["Integrated atlas"], "not in Human Cell Map")]
    cols = {"Human Cell Map": nm.GREY_D, "Integrated atlas": nm.NAVY[3], "Integrated atlas without HCM data": "#7fa7dc"}
    x0, xt, xl = 0, [], []
    for key, preds, lab in groups:
        d = hv[hv.set == key].set_index("predictor")
        for k, pr in enumerate(preds):
            r = d.loc[pr]
            ax.bar(x0 + k * 0.8, r.agreement * 100, 0.72, color=cols[pr], lw=0,
                   label=pr if key == "shared proteins" else None)
            ax.hlines(r.chance * 100, x0 + k * 0.8 - 0.36, x0 + k * 0.8 + 0.36, color=INK, lw=0.8)
            ax.text(x0 + k * 0.8, r.agreement * 100 + 1.2, f"{r.agreement:.0%}", ha="center", fontsize=5.0,
                    color=INK2)
        xt.append(x0 + (len(preds) - 1) * 0.4)
        xl.append(f"{lab}\n(n = {int(d.n.iloc[0]):,})")
        x0 += len(preds) * 0.8 + 0.7
    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=5.0)
    ax.set_ylim(0, 112)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel("Agrees with HPA imaging (%)", fontsize=5.4, color=INK2)
    pa = hp[hp.predictor == "Integrated atlas"].iloc[0]
    ax.text(0.99, 0.89, f"atlas − Human Cell Map, shared proteins: {pa.agreement_diff * 100:+.1f} points\n"
            f"(95% CI {pa.agreement_lo * 100:.1f} to {pa.agreement_hi * 100:.1f}); equal at High + Medium",
            transform=ax.transAxes, ha="right", va="top", fontsize=5.0, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=3)
    ax.set_title("g  Human Cell Map alone vs the integrated atlas (HPA imaging)", **TL)
    style(ax)

    panels = nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_integration.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/ED_integration_panels", "integration_")
    with pd.ExcelWriter(f"{FIG}/ED_integration_source_data.xlsx") as xw:
        cu.to_excel(xw, sheet_name="b_curves", index=False)
        ti.to_excel(xw, sheet_name="b_nmf_tiers", index=False)
        io.to_excel(xw, sheet_name="c_integration_only", index=False)
        sub.to_excel(xw, sheet_name="d_subsampling", index=False)
        tm.to_excel(xw, sheet_name="e_temporal", index=False)
        q.to_excel(xw, sheet_name="f_paired_gain", index=False)
        hv.to_excel(xw, sheet_name="g_hcm_vs_atlas", index=False)
        hp.to_excel(xw, sheet_name="g_paired", index=False)
    print("written Fig_integration_main")


if __name__ == "__main__":
    main()
