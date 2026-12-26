#!/usr/bin/env python3
"""Main Figure 1 - public proximity-labelling data cannot be combined without a calibrated, uniform analysis.

Layout follows the logic of Go et al. 2021 (Human Cell Map) Fig. 1 - coverage, pipeline with QC attrition, and the
rationale the later figures rest on - plus the problem specific to integrating many studies (b).
 a  What the resource covers: cell schematic with bait genes per UniProt compartment (fig4_main.data_a); inset,
    bait genes by labelling enzyme.
 b  The problem - same data, different answers: calls from 15 published scoring methods run at their default
    thresholds on the same 695 real comparisons. Left, each method's calls across all comparisons (EMD example
    marked); right, per comparison the range from fewest to most calls, with the median method
 c  One pipeline from public raw files to the resource, with the attrition and QC criteria at each step; outputs
    tagged with the figure that tests them.
 d  Rationale: calls on one error scale can be stacked across studies; proteins with the same profile across baits
    share a neighbourhood (schematic, illustrative values).
 e  ProxLabToolkit (schematic). The benchmark design is Fig. 2a.
Release-year timeline (public projects by ProteomeXchange announcement year and enzyme) is written separately as
FigED_release_timeline.{pdf,png} for Extended Data.
Inputs: Results/Benchmark/benchmark_calls.tsv; integrated/temporal_holdout/project_dates.tsv;
        integrated/tables/bait_binding_summary.tsv
Output: Results/BaitInteractomes/figures/Fig1_main.{pdf,png} + Fig1_main_source_data.xlsx;
        Fig1b_left.{pdf,png} and Fig1b_right.{pdf,png} (the two panel-b plots as separate files);
        Fig1_panels/Fig1{a..e}.{pdf,png} (each panel cropped from the assembled figure)
Usage: python3 fig1_main.py
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Arc, Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f4 = _load("fig4_main", f"{HERE}/fig3_conserved_spatial_information.py")
B, IN, FIG, DROP = f4.B, f4.IN, f4.FIG, f4.DROP
INK, INK2, MUTED, GRID = f4.INK, f4.INK2, f4.MUTED, f4.GRID
BLUE, DARK, GREY = f4.BLUE, f4.DARK, f4.GREY
TL = f4.TL
style = f4.style
INTERNAL = {"ProxLabToolkit", "ProxLabToolkit fused", "Count branch", "Fisher (uncorrected)"}
SHORT = {"SAINTexpress-spc": "SAINT-spc", "SAINTexpress-int": "SAINT-int", "Perseus t-test": "Perseus",
         "CRAPome FC-A": "CRAPome-A", "CRAPome FC-B": "CRAPome-B"}
EXAMPLE = "EMD|PXD015531|EMD_BioID_vs_controls"
TECH = {"BioID": "BioID", "TurboID": "TurboID / miniTurbo", "miniTurbo": "TurboID / miniTurbo", "APEX": "APEX"}
TECHC = {"BioID": "#2a78d6", "TurboID / miniTurbo": "#eb6834", "APEX": "#eda100"}
# compartment colours for the cell schematic (outline, fill)
CC = {"Nucleus": ("#2a78d6", "#e3ecf8"), "Mitochondrion": ("#eb6834", "#fbe1d5"), "ER": ("#1baf7a", "#dcf2e9"),
      "Golgi": ("#d55181", "#f8dfe8"), "Endo/lysosome": ("#6250d6", "#e5e1f8"), "Peroxisome": ("#c98500", "#fbecc8"),
      "Plasma membrane": ("#52514e", "#fbfaf7"), "Cytoskeleton": ("#8a8983", None), "Cytoplasm": ("#8a8983", None)}
STUDY = ["#2a78d6", "#eb6834", "#1baf7a"]
DOT, BAND, MID = "#b9b8b2", "#e4e3de", "#a3a29c"   # Fig. 1b: grey dots / full range / interquartile band


def box(ax, x, y, w, h, text, fc="#f4f3ef", ec="#a3a29c", fs=5.0, bold=False, color=INK, lw=0.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.015", fc=fc, ec=ec, lw=lw))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=color,
            fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, color="#6f6e69", lw=0.6, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=lw, color=color,
                                 connectionstyle=f"arc3,rad={rad}"))


# ---------------------------------------------------------------------------------------------------- data
def data_years():
    dates = pd.read_csv(f"{IN}/temporal_holdout/project_dates.tsv", sep="\t")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.PXD_ID != DROP]
    tech = summ.groupby("PXD_ID").technology.agg(lambda x: x.mode().iloc[0])
    d = dates.assign(year=pd.to_datetime(dates.announce_date, errors="coerce").dt.year)
    d = d[d.dataset.isin(tech.index)].dropna(subset=["year"])
    d["tech"] = d.dataset.map(tech).map(lambda t: TECH.get(t, "other"))
    return d[["dataset", "year", "tech"]]


def data_calls():
    c = pd.read_csv(f"{B}/Results/Benchmark/benchmark_calls.tsv", sep="\t")
    c = c[~c.method.isin(INTERNAL) & (c.method != "ProxLabToolkit (q 0.10)")]   # sensitive setting, not a method
    return c.pivot_table(index="comparison_id", columns="method", values="n_calls")


# ---------------------------------------------------------------------------------------------------- a
def panel_cell(ax, loc, tech):
    ax.set_xlim(-0.3, 1.62)
    ax.set_ylim(-0.2, 1)
    ax.set_aspect("equal")
    ax.set_anchor("N")
    ax.axis("off")
    import sys as _s, os as _o; _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), ".."))
    from atlas_counts import atlas_counts
    A = atlas_counts()
    ax.set_title(f"a  {A['bait_genes']} baits across the cell", **TL)
    cx, cy = 0.62, 0.5
    ax.add_patch(Ellipse((cx, cy), 0.86, 0.80, fc=CC["Plasma membrane"][1], ec=CC["Plasma membrane"][0], lw=1.6))
    # cytoskeleton: filaments from a centrosome
    cs = (0.78, 0.64)
    rng = np.random.default_rng(3)
    for ang in np.linspace(0, 2 * np.pi, 15, endpoint=False):
        r = rng.uniform(0.2, 0.33)
        ax.plot([cs[0], cs[0] + r * np.cos(ang)], [cs[1], cs[1] + 0.9 * r * np.sin(ang)], color="#cfcdc6", lw=0.45,
                zorder=1)
    ax.add_patch(Circle(cs, 0.012, fc=CC["Cytoskeleton"][0], ec="none", zorder=3))
    # ER around the nucleus
    nx, ny = 0.5, 0.48
    for k, r in enumerate((0.215, 0.245, 0.275)):
        ax.add_patch(Arc((nx, ny), 2 * r, 1.85 * r, theta1=95 + 12 * k, theta2=265 - 8 * k, color=CC["ER"][0], lw=0.9,
                         zorder=2))
    # nucleus + nucleolus
    ax.add_patch(Ellipse((nx, ny), 0.34, 0.32, fc=CC["Nucleus"][1], ec=CC["Nucleus"][0], lw=1.0, zorder=3))
    ax.add_patch(Circle((nx - 0.03, ny + 0.03), 0.045, fc="#b3cbea", ec="none", zorder=4))
    # Golgi stack
    for k in range(4):
        ax.add_patch(Arc((0.74, 0.47), 0.14 - 0.022 * k, 0.11 - 0.016 * k, theta1=200, theta2=340,
                         color=CC["Golgi"][0], lw=1.2, zorder=3))
    # mitochondria
    for (x, y, a) in ((0.87, 0.34, 25), (0.66, 0.2, -10), (0.9, 0.56, 80), (0.45, 0.17, 15)):
        ax.add_patch(Ellipse((x, y), 0.12, 0.05, angle=a, fc=CC["Mitochondrion"][1], ec=CC["Mitochondrion"][0],
                             lw=0.9, zorder=3))
    # endolysosomes and peroxisomes
    for (x, y, r) in ((0.79, 0.24, 0.025), (0.92, 0.44, 0.02), (0.72, 0.78, 0.022)):
        ax.add_patch(Circle((x, y), r, fc=CC["Endo/lysosome"][1], ec=CC["Endo/lysosome"][0], lw=0.8, zorder=3))
    for (x, y) in ((0.6, 0.79), (0.88, 0.71)):
        ax.add_patch(Circle((x, y), 0.014, fc=CC["Peroxisome"][1], ec=CC["Peroxisome"][0], lw=0.8, zorder=3))
    # labels: (compartment, anchor point on the drawing, text position)
    lab = [("Nucleus", (0.43, 0.42), (-0.28, 0.5)), ("ER", (0.3, 0.6), (-0.28, 0.74)),
           ("Cytoplasm", (0.5, 0.75), (-0.05, 0.97)), ("Peroxisome", (0.6, 0.79), (0.62, 0.97)),
           ("Cytoskeleton", (0.85, 0.79), (1.07, 0.92)), ("Mitochondrion", (0.9, 0.56), (1.07, 0.72)),
           ("Golgi", (0.79, 0.45), (1.07, 0.52)), ("Endo/lysosome", (0.79, 0.24), (1.07, 0.32)),
           ("Plasma membrane", (0.72, 0.115), (0.8, -0.02)), ("Other", None, (-0.28, 0.26))]
    for name, anchor, (tx, ty) in lab:
        n = int(loc.get(name, 0))
        col = CC.get(name, (INK2, None))[0]
        ha = "left"
        ax.text(tx, ty, f"{n}", ha=ha, va="center", fontsize=6.4, fontweight="bold", color=col)
        ax.annotate(name if name != "Other" else "other /\nmultiple", (tx, ty),
                    xytext=(3.9 * len(str(n)) + 1.5, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=5.2, color=INK2, linespacing=1.0)
        if anchor is not None:
            ex = tx - 0.008 if tx > anchor[0] else tx + 0.052 * len(str(n)) + 0.04 * len(name) + 0.04
            ax.plot([anchor[0], ex], [anchor[1], ty], color=MUTED, lw=0.35, zorder=5)
    # enzyme inset: one stacked bar
    ia = ax.inset_axes([0.0, 0.0, 0.5, 0.03])
    left = 0
    for name, col in (("BioID", "#2a78d6"), ("TurboID", "#eb6834"), ("APEX", "#eda100"), ("miniTurbo", "#f0a07c")):
        v = int(tech.get(name, 0))
        ia.barh(0, v, left=left, color=col, edgecolor="white", lw=0.4, height=1)
        left += v
    ia.set_xlim(0, left)
    ia.axis("off")
    ia.text(0, 1.6, f"enzyme: BioID {int(tech.get('BioID', 0))} · TurboID {int(tech.get('TurboID', 0))} · "
                    f"APEX {int(tech.get('APEX', 0))} · miniTurbo {int(tech.get('miniTurbo', 0))}",
            transform=ia.transAxes, fontsize=4.7, color=INK2, va="bottom")


# ---------------------------------------------------------------------------------------------------- b
def _lg(v):
    return np.log10(np.asarray(v, dtype=float) + 1)


TK = [0, 10, 100, 1000]


def panel_b_left(axl, p, title="b  Same data, different answers"):
    """Each method's calls across all real comparisons (rows = methods, ordered by median calls), EMD example marked."""
    ex = p.loc[EXAMPLE]
    order = p.median().sort_values().index
    y = np.arange(len(order))
    rng = np.random.default_rng(0)
    for yi, m in zip(y, order):
        v = _lg(p[m].dropna().values)
        axl.scatter(v, yi + rng.uniform(-0.3, 0.3, len(v)), s=0.5, color=DOT, lw=0, alpha=0.55, zorder=1)
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        axl.plot([q1, q3], [yi, yi], color=INK, lw=2.0, solid_capstyle="butt", zorder=2)
        axl.scatter(md, yi, s=5, color="white", edgecolor=INK, lw=0.5, zorder=3)
        axl.scatter(_lg(ex[m]), yi, marker="D", s=8, color="#eb6834", lw=0, zorder=4)
    axl.set_yticks(y)
    axl.set_yticklabels([SHORT.get(m, m) for m in order], fontsize=4.9)
    axl.set_ylim(-0.7, len(order) - 0.3)
    axl.set_xticks(_lg(TK))
    axl.set_xticklabels(["0", "10", "100", "1,000"])
    axl.set_xlim(-0.12, _lg(p.max().max()) + 0.1)
    axl.set_xlabel(f"Calls per comparison (all {len(p)})", fontsize=5.8, color=INK2)
    if title:
        axl.set_title(title, **TL)
    style(axl, "x")


def panel_b_right(axr, p):
    """Per comparison, the range of calls across the methods, sorted by the median; returns the summary statistics."""
    lo, hi, med = p.min(1), p.max(1), p.median(1)
    q = pd.DataFrame(dict(lo=_lg(lo), hi=_lg(hi), md=_lg(med), q1=_lg(p.quantile(0.25, axis=1)),
                          q3=_lg(p.quantile(0.75, axis=1)))).sort_values("md")
    x = np.arange(len(q))
    axr.vlines(x, q.lo, q.hi, color=BAND, lw=0.55, zorder=1)
    axr.vlines(x, q.q1, q.q3, color=MID, lw=0.55, zorder=2)
    axr.plot(x, q.md, color=INK, lw=1.0, zorder=3)
    axr.set_yticks(_lg(TK))
    axr.set_yticklabels(["0", "10", "100", "1,000"])
    axr.set_ylim(-0.12, _lg(p.max().max()) + 0.1)
    axr.set_xlim(-5, len(q) + 5)
    axr.set_xticks([])
    axr.set_xlabel(f"{len(q)} real comparisons, sorted by median", fontsize=5.8, color=INK2)
    axr.set_ylabel("Calls per comparison", fontsize=5.8, color=INK2)
    style(axr, "y")
    return dict(median_fold=((hi + 1) / (lo + 1)).median(), frac_0_vs_50=((lo == 0) & (hi >= 50)).mean())


def panel_b(axl, axr, p):
    panel_b_left(axl, p)
    return panel_b_right(axr, p)


FS_KEY = 4.6


def key_left(ax, top, heading="left"):
    if heading:
        ax.text(0, top, heading, fontsize=FS_KEY, color=INK, fontweight="bold", va="top")
    y0 = top - 0.07
    ax.scatter([0.04, 0.09, 0.14], [y0 - 0.005, y0 + 0.005, y0 - 0.01], s=0.8, color=DOT, lw=0)
    ax.text(0.22, y0, "one comparison", fontsize=FS_KEY, color=INK2, va="center")
    ax.plot([0.02, 0.16], [y0 - 0.06, y0 - 0.06], color=INK, lw=2.0, solid_capstyle="butt")
    ax.scatter(0.09, y0 - 0.06, s=5, color="white", edgecolor=INK, lw=0.5, zorder=3)
    ax.text(0.22, y0 - 0.06, "interquartile\nrange, median", fontsize=FS_KEY, color=INK2, va="center", linespacing=1.1)
    ax.scatter(0.09, y0 - 0.13, marker="D", s=8, color="#eb6834", lw=0)
    ax.text(0.22, y0 - 0.13, "EMD (BioID,\nHuman Cell Map)", fontsize=FS_KEY, color=INK2, va="center", linespacing=1.1)


def key_right(ax, top, stats, n_methods, heading="right"):
    if heading:
        ax.text(0, top, heading, fontsize=FS_KEY, color=INK, fontweight="bold", va="top")
    y0 = top - 0.07
    for yy, col, txt in ((y0, BAND, f"fewest → most\nof {n_methods} methods"), (y0 - 0.08, MID, "middle half\nof methods")):
        ax.add_patch(Rectangle((0.02, yy - 0.02), 0.14, 0.04, fc=col, ec="none"))
        ax.text(0.22, yy, txt, fontsize=FS_KEY, color=INK2, va="center", linespacing=1.1)
    ax.plot([0.02, 0.16], [y0 - 0.15, y0 - 0.15], color=INK, lw=1.0)
    ax.text(0.22, y0 - 0.15, "median method", fontsize=FS_KEY, color=INK2, va="center")
    ax.text(0, y0 - 0.25, f"median {stats['median_fold']:.0f}-fold\nspread per\ncomparison;\n"
            f"in {100 * stats['frac_0_vs_50']:.0f}%, one\nmethod calls 0,\nanother ≥ 50",
            fontsize=FS_KEY, color=INK2, va="top", linespacing=1.25)


def panel_b_key(ax, stats, n_methods):
    """Keys for both panel-b plots, outside the plots on the right."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    key_left(ax, 0.97)
    key_right(ax, 0.68, stats, n_methods)


def save_b_panels(p):
    """Each panel-b plot as its own file, key on the right: Fig1b_left / Fig1b_right .{pdf,png}."""
    for name in ("left", "right"):
        fig = plt.figure(figsize=(3.0, 2.45))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.5], wspace=0.08, left=0.19 if name == "left" else 0.16,
                              right=0.97, top=0.95, bottom=0.15)
        ax, kx = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
        kx.set_xlim(0, 1)
        kx.set_ylim(0, 1)
        kx.axis("off")
        if name == "left":
            panel_b_left(ax, p, title=None)
            key_left(kx, 0.97, heading=None)
        else:
            stats = panel_b_right(ax, p)
            key_right(kx, 0.97, stats, p.shape[1], heading=None)
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/Fig1b_{name}.{ext}", dpi=300)
        plt.close(fig)


# ---------------------------------------------------------------------------------------------------- c
def panel_c(ax, n):
    ax.set_xlim(-0.006, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("c  One pipeline from public raw files to a resource", **TL)
    # atlas outputs from the tables, so the funnel cannot go stale (2026-11-15)
    n_pairs = len(pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t", usecols=["bait_gene"]))
    n_map = len(pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t", usecols=[0]))
    steps = [("237", "datasets", "human PL datasets\non ProteomeXchange\n(PRIDE, MassIVE)"),
             ("223", "projects", "searched uniformly\nFragPipe 22, LFQ-MBR\n(8,582 runs)"),
             (f"{n['projects']}", "projects", f"{n['projects'] - 1} public + this study\n{n['comparisons']} comparisons,"
                                              f"\n{n['baits']} baits")]
    loss = ["DIA or FAIMS (10),\nsearch failed (4)",
            "no usable bait/control design (115)\nno comparison passes QC (24)\nduplicate deposition (1)\n"
            "QC: bait enriched; enrichment\nspecific (< 50% of proteins called)"]
    w, h, gap, y0 = 0.15, 0.62, 0.11, 0.3
    for i, (num, unit, txt) in enumerate(steps):
        x = i * (w + gap)
        hl = i == 2
        ax.add_patch(FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0.004,rounding_size=0.02",
                                    fc="#dbe7f7" if hl else "#f4f3ef", ec=DARK if hl else "#a3a29c", lw=0.6))
        ax.text(x + w / 2, y0 + h - 0.06, num, ha="center", va="top", fontsize=9, fontweight="bold",
                color=DARK if hl else INK)
        ax.text(x + w / 2, y0 + h - 0.27, unit, ha="center", va="top", fontsize=4.6, color=MUTED)
        ax.text(x + w / 2, y0 + 0.15, txt, ha="center", va="center", fontsize=4.6, color=INK2, linespacing=1.2)
        if i < 2:
            arrow(ax, x + w + 0.003, y0 + h / 2, x + w + gap - 0.003, y0 + h / 2)
            ax.text(x + w + gap / 2, y0 - 0.04, loss[i], ha="center", va="top", fontsize=4.2, color=MUTED,
                    linespacing=1.15)
    outs = [("Benchmark vs 15 published methods:\nnull · spike-in · real", "Fig. 2"),
            (f"Atlas: {n_pairs:,}\nbait–protein pairs", "Fig. 3"),
            (f"Proximity map: {n_map:,} proteins,\n20 neighbourhoods", "Fig. 4"),
            ("Web portal + R package", "Fig. 6")]
    x0, ow, oh = 3 * (w + gap) - 0.035, 0.19, 0.19
    ys = [0.86, 0.63, 0.4, 0.17]
    xs = 2 * (w + gap) + w
    for (txt, tag), yy in zip(outs, ys):
        box(ax, x0, yy - oh / 2, ow, oh, txt, fc="#ffffff", ec=DARK, fs=4.6)
        ax.text(x0 + ow + 0.008, yy, tag, ha="left", va="center", fontsize=5, color=DARK, fontweight="bold")
        arrow(ax, xs + 0.003, y0 + h / 2, x0 - 0.002, yy, lw=0.5)


# ---------------------------------------------------------------------------------------------------- d
def panel_d(ax):
    ax.set_xlim(-0.01, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("d  Why calibration makes integration possible", **TL)
    # three studies with their own controls
    for i, (s, col) in enumerate(zip("ABC", STUDY)):
        y = 0.7 - i * 0.27
        box(ax, 0.0, y, 0.19, 0.2, "", fc="#ffffff", ec=col)
        ax.text(0.095, y + 0.15, f"Study {s}", ha="center", fontsize=5.2, color=col, fontweight="bold")
        ax.text(0.095, y + 0.065, "baits vs own\ncontrols", ha="center", va="center", fontsize=4.5, color=INK2)
    ax.text(0.095, 0.03, "different labs, cells,\nenzymes, instruments", ha="center", va="center", fontsize=4.4,
            color=MUTED)
    # toolkit step
    box(ax, 0.245, 0.38, 0.17, 0.3, "ProxLabToolkit\n\nsame false-call\nrate in every\nstudy", fc="#dbe7f7",
        ec=DARK, fs=4.6, color=DARK)
    for i in range(3):
        arrow(ax, 0.19, 0.8 - i * 0.27, 0.245, 0.53, lw=0.5)
    arrow(ax, 0.415, 0.53, 0.465, 0.53)
    # stacked bait x protein matrix (illustrative)
    rng = np.random.default_rng(7)
    nb, npr = 9, 12
    grpA = {0, 3, 4, 6}
    m = np.zeros((npr, nb))
    for r in range(npr):
        bound = grpA if r < 6 else set(range(nb)) - grpA
        for c in range(nb):
            m[r, c] = (c in bound and rng.random() < 0.85) or (c not in bound and rng.random() < 0.08)
    x0, y0, cw, chh = 0.49, 0.14, 0.026, 0.055
    for c in range(nb):
        ax.add_patch(Rectangle((x0 + c * cw, y0 + npr * chh + 0.012), cw * 0.92, 0.035, fc=STUDY[c // 3], ec="none"))
        for r in range(npr):
            ax.add_patch(Rectangle((x0 + c * cw, y0 + (npr - 1 - r) * chh), cw * 0.92, chh * 0.88,
                                   fc="#184f95" if m[r, c] else "#eeeeec", ec="none"))
    for r, col in ((0, "#d55181"), (6, "#1baf7a")):
        ax.add_patch(Rectangle((x0 - 0.018, y0 + (npr - 6 - r) * chh), 0.01, 6 * chh - 0.004, fc=col, ec="none"))
    ax.text(x0 + nb * cw / 2, y0 + npr * chh + 0.07, "baits (coloured by study)", ha="center", fontsize=4.5,
            color=INK2)
    ax.text(x0 - 0.03, y0 + npr * chh / 2, "proteins", rotation=90, ha="right", va="center", fontsize=4.5, color=INK2)
    ax.text(x0 + nb * cw / 2, y0 - 0.05, "one bait × protein matrix", ha="center", va="top", fontsize=4.5,
            color=INK2)
    arrow(ax, x0 + nb * cw + 0.015, 0.47, 0.8, 0.47)
    # neighbourhoods
    for (cx, cy, col) in ((0.88, 0.66, "#d55181"), (0.88, 0.3, "#1baf7a")):
        ax.add_patch(Circle((cx, cy), 0.085, fc=col, alpha=0.12, ec=col, lw=0.6))
        pts = rng.normal(0, 0.03, (6, 2))
        ax.scatter(cx + pts[:, 0], cy + pts[:, 1] * 1.3, s=4, color=col, lw=0, zorder=3)
    ax.text(0.88, 0.5, "shared profile\n= shared\nneighbourhood", ha="center", va="center", fontsize=4.5, color=INK2)
    ax.text(0.88, 0.1, "NMF map (Fig. 4)", ha="center", va="center", fontsize=4.5, color=DARK, fontweight="bold")


# ---------------------------------------------------------------------------------------------------- e
def panel_e(ax):
    ax.set_xlim(-0.01, 1.02)
    ax.set_ylim(-0.02, 1)
    ax.axis("off")
    ax.set_title("e  ProxLabToolkit", **TL)
    box(ax, 0.0, 0.62, 0.42, 0.26, "FragPipe output\nMaxLFQ · MSstats features ·\nspectral counts", fs=4.6)
    box(ax, 0.0, 0.25, 0.42, 0.27, "6 intensity tests\nLimma · ROTS · DEP\nproDA · DEqMS · MSstats\n"
                                   "(detection-limit-aware\nimputation)", fs=4.5)
    box(ax, 0.0, 0.0, 0.42, 0.16, "spectral-count model", fs=4.6)
    box(ax, 0.55, 0.3, 0.33, 0.24, "correlation-\ncorrected\nconsensus P", fc="#dbe7f7", ec=DARK, bold=True,
        color=DARK, fs=4.8)
    box(ax, 0.55, 0.62, 0.45, 0.26, "calls (adj. P ≤ 0.05,\nlog2FC > 0.25, ≥ 3 tests)\n+ fused score,\nevidence class",
        fc="#dbe7f7", ec=DARK, fs=4.6)
    arrow(ax, 0.21, 0.62, 0.21, 0.52)
    arrow(ax, 0.42, 0.385, 0.55, 0.42)
    arrow(ax, 0.715, 0.54, 0.715, 0.62)
    ax.plot([0.42, 0.95], [0.08, 0.08], color="#6f6e69", lw=0.6)
    arrow(ax, 0.95, 0.08, 0.95, 0.62)


# ---------------------------------------------------------------------------------------------------- ED timeline
def timeline(d):
    years = np.arange(int(d.year.min()), int(d.year.max()) + 1)
    fig, ax = plt.subplots(figsize=(2.6, 2.0))
    bottom = np.zeros(len(years))
    for lab in ("BioID", "TurboID / miniTurbo", "APEX"):
        v = d[d.tech == lab].groupby("year").size().reindex(years, fill_value=0).values
        ax.bar(years, v, bottom=bottom, width=0.72, color=TECHC[lab], edgecolor="white", lw=0.5, label=lab)
        bottom += v
    ax.yaxis.set_major_locator(mt.MaxNLocator(integer=True))
    ax.set_xticks(years[::2])
    ax.set_xticklabels([f"'{str(y)[2:]}" for y in years[::2]])
    ax.set_ylabel("Projects per year", fontsize=5.8, color=INK2)
    ax.set_xlabel("ProteomeXchange release (2026 to date)", fontsize=5.8, color=INK2)
    ax.text(0.02, 0.97, f"{int((d.year >= 2023).sum())} of {len(d)} public projects\nreleased since 2023",
            transform=ax.transAxes, fontsize=5, color=INK2, va="top")
    ax.legend(fontsize=4.8, frameon=False, loc="upper left", bbox_to_anchor=(0, 0.8), handlelength=0.9)
    ax.set_title("Atlas projects by release year", **TL)
    style(ax)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/FigED_release_timeline.{ext}", dpi=300)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "Arial", "mathtext.fontset": "custom",
                         "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
    years = data_years()
    p = data_calls()
    loc, tech, n = f4.data_a()
    timeline(years)

    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.12, 0.5, 0.95], hspace=0.33, left=0.07, right=0.975, top=0.965,
                          bottom=0.04)
    r1 = gs[0].subgridspec(1, 4, width_ratios=[1.3, 0.7, 0.72, 0.4], wspace=0.62)
    ax_a = fig.add_subplot(r1[0])
    panel_cell(ax_a, loc, tech)
    ax_bl, ax_br, ax_bk = fig.add_subplot(r1[1]), fig.add_subplot(r1[2]), fig.add_subplot(r1[3])
    stats = panel_b(ax_bl, ax_br, p)
    panel_b_key(ax_bk, stats, p.shape[1])
    save_b_panels(p)
    ax_c = fig.add_subplot(gs[1])
    panel_c(ax_c, n)
    r3 = gs[2].subgridspec(1, 2, width_ratios=[1.6, 1.0], wspace=0.12)
    ax_d, ax_e = fig.add_subplot(r3[0]), fig.add_subplot(r3[1])
    panel_d(ax_d)
    panel_e(ax_e)

    # Nature Methods style as Figs 2-6: in-panel titles 'a  ...' become bold letters outside the plots (the titles'
    # content is in the legend)
    f4.nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/Fig1_main.{ext}", dpi=300)
    # single panels, cropped from the same rendering (as for Figs 2-6): Fig1_panels/Fig1{a..e}.{pdf,png}
    f4.nm.save_panels(fig, {"a": ax_a, "b": [ax_bl, ax_br, ax_bk], "c": ax_c, "d": ax_d, "e": ax_e},
                      f"{FIG}/Fig1_panels", "Fig1")
    with pd.ExcelWriter(f"{FIG}/Fig1_main_source_data.xlsx") as xw:
        loc.to_frame("bait_genes").to_excel(xw, sheet_name="a_compartment")
        tech.to_frame("bait_genes").to_excel(xw, sheet_name="a_enzyme")
        p.to_excel(xw, sheet_name="b_calls_per_method")
        pd.Series(stats).to_frame("value").to_excel(xw, sheet_name="b_summary")
        pd.Series(n).to_frame("value").to_excel(xw, sheet_name="c_counts")
        years.to_excel(xw, sheet_name="ED_projects_by_year", index=False)
    print(f"{FIG}/Fig1_main.png", stats, n)


if __name__ == "__main__":
    main()
