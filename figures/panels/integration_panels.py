#!/usr/bin/env python3
"""Integration-benchmark panels as functions (2026-11-16 restructure), from fig_integration_main.py (former Extended
Data Fig. 9). Used by fig4_integration.py (main Fig. 4) and ed_map_confidence.py (Extended Data Fig. 8).
Each function draws on the axes given and returns its source data.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import re

import numpy as np
import pandas as pd
import importlib.util as _ilu

_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

import fig_integration_benchmark as fib  # noqa: E402

B, MB, FIG = fib.B, fib.MB, fib.FIG
INK, INK2, MUTED, TL, M, REFS, style = fib.INK, fib.INK2, fib.MUTED, fib.TL, fib.M, fib.REFS, fib.style
HV = f"{B}/Results/BaitInteractomes/integrated/hcm_vs_atlas"
METHS_T = ["nmf", "knn", "kmeans", "project_vote", "bait_vote", "top_bait"]


def design(ax):
    log = open(f"{MB}/run_vote.log").read()
    mm = re.search(r"noHCM: matrix (\d+) proteins x (\d+) baits from (\d+) projects", log)
    fib.panel_a(ax, (int(mm.group(1)), int(mm.group(2))), int(mm.group(3)))
    for loc in ("left", "center", "right"):
        ax.set_title("", loc=loc)
    return pd.DataFrame(dict(proteins=[int(mm.group(1))], baits=[int(mm.group(2))], projects=[int(mm.group(3))]))


def curves(axes, legend_ax=None, legend_anchor=None):
    """agreement above chance vs coverage, same matrix, NMF and simpler methods (Human Cell Map, HPA)."""
    cu = pd.read_csv(f"{MB}/q2_curves.tsv", sep="\t")
    cu = cu[cu.setting == "noHCM"]
    ti = pd.read_csv(f"{MB}/q2_nmf_tiers_vs_knn.tsv", sep="\t")
    ti = ti[ti.setting == "noHCM"]
    for j, ((ref, lab), ax) in enumerate(zip(REFS, axes)):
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
        ax.text(0.97, 0.97, lab, transform=ax.transAxes, ha="right", va="top", fontsize=5.2, color=INK,
                fontweight="bold")
        style(ax, "both")
    h, l_ = axes[1].get_legend_handles_labels()
    tgt = legend_ax if legend_ax is not None else axes[0]
    tgt.legend(h[::-1], l_[::-1], loc="upper left", bbox_to_anchor=legend_anchor or (0, -0.28), ncol=3,
               fontsize=5.0, frameon=False, handlelength=1.6, columnspacing=1.0)
    return pd.concat([cu.assign(table="curves"), ti.assign(table="nmf_tiers")])


def integration_only(axes):
    io = pd.read_csv(f"{MB}/q1_integration_only.tsv", sep="\t")
    meths = ["nmf", "knn", "project_vote", "bait_vote"]
    for j, ((ref, lab), ax) in enumerate(zip(REFS, axes)):
        x = np.arange(len(meths))
        for src, off, alpha in (("best single project", -0.19, 0.35), ("integrated", 0.19, 1.0)):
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
        style(ax)
    return io


def n_integration_only():
    return int(pd.read_csv(f"{MB}/q1_integration_only.tsv", sep="\t").n_integration_only.iloc[0])


def subsampling(ax):
    sub = pd.read_csv(f"{MB}/q1_subsampling.tsv", sep="\t")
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
    ax.legend(fontsize=4.8, frameon=False, loc="upper left", handlelength=1.6)
    style(ax, "both")
    return sub


def temporal(ax):
    tm = pd.read_csv(f"{MB}/temporal_methods.tsv", sep="\t")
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
    ax.set_xlabel(("Odds ratio (95% CI)" if os.environ.get("NMSTYLE") else "Odds ratio, later baits bind predicted\nproteins (top 50%; 95% CI)"), fontsize=5.2, color=INK2)
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.98, 0.03, "open: best single project\nfilled: integrated", transform=ax.transAxes, ha="right",
                fontsize=5.0, color=INK2)
    style(ax, "x")
    return tm


def gain(ax):
    q = pd.read_csv(f"{MB}/q1_single_vs_integrated.tsv", sep="\t")
    q = q[q.source.str.contains("paired") & (q.reference != "UniProt")]
    y = np.arange(len(METHS_T))[::-1]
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
    ax.set_xlabel("Integration gain (points)" if os.environ.get("NMSTYLE") else
                  "Integrated − best single project\n(agreement, points; same proteins)", fontsize=5.2, color=INK2)
    lg = ax.legend(fontsize=5.0, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.99), ncol=2,
                   handletextpad=0.2)
    for hnd in lg.legend_handles:
        hnd.set_color(INK2)
    style(ax, "x")
    return q


def hcm_vs_atlas(ax):
    hv = pd.read_csv(f"{HV}/summary.tsv", sep="\t")
    hp = pd.read_csv(f"{HV}/paired.tsv", sep="\t")
    groups = [("shared proteins", ["Human Cell Map", "Integrated atlas", "Integrated atlas without HCM data"],
               "all shared"),
              ("shared, atlas High+Medium", ["Human Cell Map", "Integrated atlas"], "atlas High + Medium"),
              ("atlas only (not localized by HCM)", ["Integrated atlas"], "not in Human\nCell Map")]
    cols = {"Human Cell Map": nm.GREY_D, "Integrated atlas": nm.NAVY[3], "Integrated atlas without HCM data": "#7fa7dc"}
    labs = {"Integrated atlas without HCM data": "Atlas without HCM data"}
    x0, xt, xl = 0, [], []
    for key, preds, lab in groups:
        d = hv[hv.set == key].set_index("predictor")
        for k, pr in enumerate(preds):
            r = d.loc[pr]
            ax.bar(x0 + k * 0.8, r.agreement * 100, 0.72, color=cols[pr], lw=0,
                   label=labs.get(pr, pr) if key == "shared proteins" else None)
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
    ax.legend(fontsize=5.0, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.04), ncol=2,
              columnspacing=0.8, handlelength=1.2)
    style(ax)
    return pd.concat([hv.assign(table="summary"), hp.assign(table="paired")])


SM = f"{B}/Results/BaitInteractomes/integrated/size_matched"
SM_COL = {"concentrated": INK, "matched": nm.NAVY[3], "dispersed": nm.NAVY[1]}
SM_LAB = {"concentrated": "few large studies", "matched": "many studies, compartments matched",
          "dispersed": "many studies, unmatched"}


def size_matched(axes, ns=(20, 40, 80, 138)):
    """Size-matched learning curves (size_matched_benchmark.py part B; redrawn 2026-12-10 with the compartment-
    matched draws as the primary contrast). Same bait number; baits as whole large projects (few large studies),
    one per project with bait compartments matched to the few-large draw (matched), or one per project unmatched.
    NMF. Left, proteins placed; right, paired agreement difference (many - few) on the proteins all three place."""
    lo = pd.read_csv(f"{SM}/B_long.tsv", sep="\t")
    lo = lo[(lo.method == "nmf") & lo.N.isin(ns) & (lo.subset == "common")]
    pl = lo.drop_duplicates(["N", "rep", "scheme"])
    ax = axes[0]
    for sch, ls in (("matched", "-o"), ("dispersed", "--o"), ("concentrated", "-o")):
        g = pl[pl.scheme == sch].groupby("N")
        m, s_ = g.n_placed.mean(), g.n_placed.std()
        ax.errorbar(m.index, m / 1000, yerr=s_ / 1000, fmt=ls, color=SM_COL[sch], ms=3, lw=1, capsize=1.5,
                    label=SM_LAB[sch])
    ax.set_xscale("log")
    ax.set_xticks(list(ns))
    ax.set_xticklabels([str(n) for n in ns])
    ax.minorticks_off()
    ax.set_ylim(0, 6.8)
    ax.set_xlabel("Baits in the map", fontsize=5.4, color=INK2)
    ax.set_ylabel("Proteins placed (×1,000)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper left", handlelength=1.8)
    style(ax, "both")
    pa = pd.read_csv(f"{SM}/B_paired.tsv", sep="\t")
    pa = pa[(pa.method == "nmf") & pa.N.isin(ns) & (pa.subset == "common")]
    ax = axes[1]
    x = np.arange(len(ns))
    series = [("Human Cell Map", "matched - concentrated", -0.27, nm.NAVY[3], nm.NAVY[3], "HCM, matched"),
              ("Human Cell Map", "dispersed - concentrated", -0.09, nm.NAVY[3], "white", "HCM, unmatched"),
              ("HPA imaging", "matched - concentrated", 0.09, "#009E73", "#009E73", "HPA, matched"),
              ("HPA imaging", "dispersed - concentrated", 0.27, "#009E73", "white", "HPA, unmatched")]
    for ref, con, dx, col, mfc, lab in series:
        d = pa[(pa.reference == ref) & (pa.contrast == con)].set_index("N").reindex(list(ns))
        ax.errorbar(x + dx, d.mean_diff * 100, yerr=[(d.mean_diff - d.lo) * 100, (d.hi - d.mean_diff) * 100],
                    fmt="o", color=col, mfc=mfc, ms=3.3, lw=0.8, capsize=1.2, label=lab)
    ax.axhline(0, color=MUTED, ls="--", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([str(n) for n in ns])
    ax.set_xlim(-0.5, len(ns) - 0.5)
    ax.set_xlabel("Baits in the map", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agreement difference, many − few\nstudies (percentage points)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="lower right", ncol=2, handlelength=1.0, columnspacing=0.8)
    style(ax, "y")
    return pd.concat([pl.groupby(["N", "scheme"]).n_placed.agg(["mean", "std"]).reset_index()
                      .assign(table="proteins_placed"), pa.assign(table="paired_difference")])
