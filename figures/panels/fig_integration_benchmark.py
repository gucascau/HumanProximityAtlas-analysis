#!/usr/bin/env python3
"""Integration and NMF versus simple methods on the same data (method_benchmark.py outputs).

 a  scheme: Human Cell Map projects excluded; one protein x bait matrix; methods that model co-binding profiles
    (NMF, k-means, kNN) vs methods that vote bait labels (project-balanced vote, pooled bait vote, top bait);
    comparators for integration (single project, project subsets); references (HCM, HPA, later experiments).
 b  chance-corrected accuracy (agreement - permuted baseline) vs coverage (each method's most confident fraction of
    the same proteins), against the Human Cell Map and HPA imaging; diamonds = published NMF map at its own
    confidence tiers (High; High + Medium).
 c  integration-only proteins (no single project binds them with >= 2 baits): agreement of the integrated prediction
    vs the best single project's prediction for the same proteins; dash = permuted baseline.
 d  left: project accumulation - agreement on the proteins a random subset of projects covers (solid) vs the full
    map on the same proteins (dashed), NMF and project-balanced vote, Human Cell Map; coverage in grey numbers.
    right: temporal transfer - Mantel-Haenszel OR of later baits binding proteins predicted for their compartment
    (each method's top 50%), map trained on pre-2023 data, integrated vs best single project.
Output: Results/BaitInteractomes/figures/ED_integration_benchmark.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

B = _HPA_ROOT
MB = f"{B}/Results/BaitInteractomes/integrated/method_benchmark"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = "#222222", "#444444", "#8a8983", "#ffffff"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
M = {"nmf": ("NMF (k = 20)", "#1f3a5f", "-"), "knn": ("k-nearest neighbours", "#009E73", "-"),
     "kmeans": ("k-means", "#8a8983", "-"), "project_vote": ("project-balanced vote", "#D55E00", "-"),
     "bait_vote": ("pooled bait vote", "#E69F00", "--"), "top_bait": ("top bait", "#bdbcb6", "--")}
REFS = [("Human Cell Map", "Human Cell Map"), ("HPA imaging", "HPA imaging")]


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.2, length=2, width=0.5)
    if grid:
        pass  # no grid (Nature Methods style)
        ax.set_axisbelow(True)


def box(ax, x, y, w, h, text, fc, ec, tc=INK, fs=5.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.015", fc=fc, ec=ec, lw=0.7))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=tc, linespacing=1.3)


def arrow(ax, p, q):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, color=INK2, lw=0.7))


def panel_a(ax, cov, n_proj=80):
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    box(ax, 0.0, 0.12, 0.17, 0.76, f"{n_proj} projects\nHuman Cell Map\nprojects excluded\n(PXD015530/31)", "#f3f2ee", MUTED)
    box(ax, 0.215, 0.12, 0.15, 0.76, f"protein × bait\nbinding matrix\n{cov[0]:,} × {cov[1]}", "#dce5ef", "#1f3a5f")
    arrow(ax, (0.17, 0.5), (0.215, 0.5))
    box(ax, 0.415, 0.54, 0.25, 0.40, "Model co-binding profiles\nNMF (k = 20) · k-means · kNN", "#1f3a5f", "#1f3a5f",
        tc="white")
    box(ax, 0.415, 0.02, 0.25, 0.40, "Vote bait labels\nproject-balanced · pooled · top bait", "#fbe3d6", "#D55E00")
    arrow(ax, (0.365, 0.62), (0.415, 0.74))
    arrow(ax, (0.365, 0.38), (0.415, 0.22))
    ax.text(0.54, 1.1, "Q2  same data, different methods", ha="center", va="top", fontsize=5, color=INK2,
            fontweight="bold")
    box(ax, 0.715, 0.54, 0.275, 0.40, "Q1  single project · subsets of\nprojects · all projects integrated",
        "white", INK2)
    box(ax, 0.715, 0.02, 0.275, 0.40, "Evaluate: Human Cell Map (held out)\nHPA imaging (never used)\n"
        "later experiments (temporal hold-out)", "white", INK2, fs=4.8)
    arrow(ax, (0.665, 0.74), (0.715, 0.74))
    arrow(ax, (0.665, 0.22), (0.715, 0.22))
    arrow(ax, (0.852, 0.54), (0.852, 0.42))
    ax.set_title("a  Design", pad=8, **TL)


def main():
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    cu = pd.read_csv(f"{MB}/q2_curves.tsv", sep="\t")
    cu = cu[cu.setting == "noHCM"]
    ti = pd.read_csv(f"{MB}/q2_nmf_tiers_vs_knn.tsv", sep="\t")
    ti = ti[ti.setting == "noHCM"]
    io = pd.read_csv(f"{MB}/q1_integration_only.tsv", sep="\t")
    sub = pd.read_csv(f"{MB}/q1_subsampling.tsv", sep="\t")
    tm = pd.read_csv(f"{MB}/temporal_methods.tsv", sep="\t")
    pr = pd.read_csv(f"{MB}/predictions_integrated_noHCM.tsv.gz", sep="\t", usecols=["protein"])
    n_prot = pr.protein.nunique()

    fig = plt.figure(figsize=(7.2, 6.8))
    gs = fig.add_gridspec(2, 1, hspace=0.62, left=0.07, right=0.985, top=0.77, bottom=0.075)
    panel_a(fig.add_axes([0.07, 0.83, 0.915, 0.13]), (n_prot, 386))
    r2 = gs[0].subgridspec(1, 5, wspace=0.55, width_ratios=[1, 1, 0.12, 0.8, 0.8])
    r3 = gs[1].subgridspec(1, 3, wspace=0.55, width_ratios=[1.0, 1.0, 1.1])

    # b  lift vs coverage
    for j, (ref, lab) in enumerate(REFS):
        ax = fig.add_subplot(r2[j])
        for meth in ["top_bait", "bait_vote", "kmeans", "project_vote", "knn", "nmf"]:
            d = cu[(cu.method == meth) & (cu.reference == ref)]
            name, col, ls = M[meth]
            ax.plot(d.coverage * 100, d.lift * 100, ls, color=col, lw=1.5 if meth == "nmf" else 1.0, label=name)
        t = ti[ti.reference == ref]
        for r in t[t.tier.isin(["High", "High+Medium"])].itertuples():
            ax.plot(r.coverage * 100, (r.nmf_agreement - r.nmf_baseline) * 100, "D", color="#1f3a5f", ms=4,
                    mec="white", mew=0.6, zorder=5)
            ax.annotate("High" if r.tier == "High" else "High+Med.", (r.coverage * 100,
                        (r.nmf_agreement - r.nmf_baseline) * 100), (4, 4), textcoords="offset points",
                        fontsize=4.5, color="#1f3a5f")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 72 if ref == "Human Cell Map" else 52)
        ax.set_xlabel("Coverage (%, most confident first)", fontsize=5.2, color=INK2)
        if j == 0:
            ax.set_ylabel("Agreement above chance\n(percentage points)", fontsize=5.4, color=INK2)
        ax.text(0.97, 0.97, lab, transform=ax.transAxes, ha="right", va="top", fontsize=5.2, color=INK,
                fontweight="bold")
        if j == 0:
            ax.set_title("b  NMF versus simple methods, same data", **TL)
        style(ax, "both")
        if j == 1:
            h, l_ = ax.get_legend_handles_labels()
    fig.legend(h[::-1], l_[::-1], loc="upper left", bbox_to_anchor=(0.07, 0.403), ncol=6, fontsize=4.8, frameon=False,
               handlelength=1.6, columnspacing=1.0)

    # c  integration-only proteins
    meths = ["nmf", "knn", "project_vote", "bait_vote"]
    for j, (ref, lab) in enumerate(REFS):
        ax = fig.add_subplot(r2[3 + j])
        x = np.arange(len(meths))
        for k, (src, off, alpha) in enumerate((("best single project", -0.19, 0.35), ("integrated", 0.19, 1.0))):
            d = io[(io.reference == ref) & (io.source == src)].set_index("method").reindex(meths)
            cols = [M[m][1] for m in meths]
            ax.bar(x + off, d.agreement * 100, 0.36, color=cols, alpha=alpha, lw=0,
                   label="single project" if k == 0 else "integrated")
            ax.hlines(d.baseline * 100, x + off - 0.17, x + off + 0.17, color=INK, lw=0.8)
        n = int(io[(io.reference == ref) & (io.source == "integrated")].n_predicted.iloc[0])
        ax.set_xticks(x)
        ax.set_xticklabels(["NMF", "kNN", "proj.\nvote", "bait\nvote"], fontsize=4.8)
        ax.set_ylim(0, 80)
        ax.text(0.03, 0.97, f"{lab}\nn = {n}", transform=ax.transAxes, va="top", fontsize=4.8, color=INK)
        if j == 0:
            ax.set_ylabel("Agreement (%)", fontsize=5.4, color=INK2)
            ax.set_title(f"c  Integration-only proteins ({int(io.n_integration_only.iloc[0]):,})", **TL)
        if j == 1:
            pass
        if j == 0:
            fig.text(0.985, 0.388, "pale: best single project; solid: integrated; dash: chance",
                     ha="right", va="center", fontsize=4.6, color=INK2)
        style(ax)

    # d  accumulation
    ax = fig.add_subplot(r3[0])
    for meth in ["project_vote", "nmf"]:
        d = sub[(sub.method == meth) & (sub.reference == "Human Cell Map")].groupby("n_projects").mean(numeric_only=True)
        sd = sub[(sub.method == meth) & (sub.reference == "Human Cell Map")].groupby("n_projects").std(numeric_only=True)
        name, col, _ = M[meth]
        ax.errorbar(d.index, d.agreement_covered * 100, yerr=sd.agreement_covered.fillna(0) * 100, fmt="-o",
                    color=col, ms=3, lw=1, capsize=1.5, label=f"{name}, subset")
        ax.plot(d.index, d.full_map_on_same * 100, "--", color=col, lw=0.9, label=f"{name}, full map, same proteins")
    d = sub[(sub.method == "nmf") & (sub.reference == "Human Cell Map")].groupby("n_projects").coverage.mean()
    for xv, c in d.items():
        ax.text(xv, 15, f"{c:.0%}", ha="center", fontsize=4.6, color=MUTED)
    ax.text(0.98, 0.31, "grey: % of reference\nproteins covered", transform=ax.transAxes, ha="right", va="top",
            fontsize=4.4, color=MUTED)
    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 40, 81])
    ax.set_xticklabels(["5", "10", "20", "40", "81"])
    ax.minorticks_off()
    ax.set_ylim(10, 90)
    ax.set_xlim(3.5, 100)
    ax.set_xlabel("Projects combined (random subsets)", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agreement with Human Cell Map (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=4.3, frameon=False, loc="upper left", handlelength=1.6)
    ax.set_title("d  Adding projects", **TL)
    style(ax, "both")

    # d (right)  temporal transfer
    ax = fig.add_subplot(r3[1])
    meths_t = ["nmf", "knn", "kmeans", "project_vote", "bait_vote", "top_bait"]
    y = np.arange(len(meths_t))[::-1]
    t = tm[tm.coverage == 0.5]
    for yi, meth in zip(y, meths_t):
        col = M[meth][1]
        for src, dy, mfc in (("best single project", -0.15, "white"), ("integrated", 0.15, col)):
            r = t[(t.method == meth) & (t.source == src)].iloc[0]
            ax.errorbar(r.MH_OR, yi + dy, xerr=[[r.MH_OR - r.lo], [r.hi - r.MH_OR]], fmt="o", color=col, mfc=mfc,
                        ms=3.3, lw=0.8, capsize=1.2)
    ax.axvline(1, color=MUTED, ls="--", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([M[m][0] for m in meths_t], fontsize=4.9)
    ax.set_xlim(0.9, 3.4)
    ax.set_xlabel("Odds ratio, later baits bind predicted\nproteins (top 50%; 95% CI)", fontsize=5.2, color=INK2)
    ax.text(0.98, 0.03, "open: best single project\nfilled: integrated", transform=ax.transAxes, ha="right",
            fontsize=4.5, color=INK2)
    ax.set_title("Temporal transfer", loc="left", fontsize=6.2, color=INK, fontweight="bold")
    style(ax, "x")

    # d (far right)  paired gain on the same proteins, integrated - single
    q = pd.read_csv(f"{MB}/q1_single_vs_integrated.tsv", sep="\t")
    q = q[q.source.str.contains("paired") & (q.reference != "UniProt")]
    ax = fig.add_subplot(r3[2])
    y = np.arange(len(meths_t))[::-1]
    for k, (ref, mk) in enumerate((("Human Cell Map", "o"), ("HPA imaging", "s"))):
        for yi, meth in zip(y, meths_t):
            r = q[(q.method == meth) & (q.reference == ref)].iloc[0]
            ax.errorbar(r.agreement * 100, yi + (0.15 if k == 0 else -0.15), xerr=[[(r.agreement - r.lo) * 100],
                        [(r.hi - r.agreement) * 100]], fmt=mk, color=M[meth][1], ms=3.2, lw=0.8, capsize=1.2,
                        mfc=M[meth][1] if k == 0 else "white", label=ref if meth == "nmf" else None)
    ax.axvline(0, color=MUTED, ls="--", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([M[m][0] for m in meths_t], fontsize=4.9)
    ax.set_xlabel("Integrated − best single project\n(agreement, points; same proteins)", fontsize=5.2, color=INK2)
    lg = ax.legend(fontsize=4.5, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.99), ncol=2, handletextpad=0.2)
    for hnd in lg.legend_handles:
        hnd.set_color(INK2)
    ax.set_title("Integration gain", loc="left", fontsize=6.2, color=INK, fontweight="bold", pad=10)
    style(ax, "x")

    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_integration_benchmark.{ext}", dpi=300)
    with pd.ExcelWriter(f"{FIG}/ED_integration_benchmark_source_data.xlsx") as xw:
        cu.to_excel(xw, sheet_name="b_curves", index=False)
        ti.to_excel(xw, sheet_name="b_nmf_tiers", index=False)
        io.to_excel(xw, sheet_name="c_integration_only", index=False)
        sub.to_excel(xw, sheet_name="d_subsampling", index=False)
        tm.to_excel(xw, sheet_name="d_temporal", index=False)
        q.to_excel(xw, sheet_name="d_paired_gain", index=False)
    print("written ED_integration_benchmark")


if __name__ == "__main__":
    main()
