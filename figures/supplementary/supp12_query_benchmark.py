#!/usr/bin/env python3
"""Supplementary Fig. (atlas query) - projecting new experiments into the atlas: project hold-out benchmark.

 a  the query: input tiers -> atlas map -> outputs; the hold-out design
 b  placement accuracy (top compartment of the NNLS bait placement among the bait's UniProt / HPA compartments) for
    the held-out comparisons, by scoring pipeline: all baits, baits absent from the remaining data (new), HPA; 95%
    bootstrap CI over comparisons; grey ticks = chance (predictions permuted across comparisons)
 c  downsampled ProxLabToolkit calls (random subsets, 3 draws): placement accuracy and share of the 10 most similar
    baits that are known interactors, vs number of calls; open symbols = all calls of the same comparisons
 d  the 10 most similar atlas baits (bait itself excluded): known non-proximity interactors of the held-out bait and
    shared UniProt compartment, vs all atlas baits (ProxLabToolkit; dots = other pipelines)
 e  baits already in the atlas: rank of their own atlas profile among all atlas baits (ECDF; partner overlap and
    neighbourhood-profile similarity)
 f  candidate ranking: change in average precision from score alone to score + atlas context, for partners called
    for the same bait gene in other projects and for known non-proximity interactors; mean and 95% bootstrap CI
Inputs: integrated/atlas_query/benchmark/{per_query,ranking}.tsv (atlas_query_benchmark.py)
Output: Results/BaitInteractomes/figures/SuppFig_query_benchmark.{pdf,png} + _panels/ + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util as _ilu
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated/atlas_query/benchmark"
FIG = f"{B}/Results/BaitInteractomes/figures" + ("_NMstyle" if os.environ.get("NMSTYLE") else "")
STEM = "SuppFig_query_benchmark"
INK, INK2, GREY, GREY_D, BAND = nm.INK, nm.INK2, nm.GREY, nm.GREY_D, nm.BAND
NAVY = nm.NAVY
ORANGE = "#D55E00"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")          # converted to letters by retrofit_letters
TK = "ProxLabToolkit default"
INPUTS = [TK, "ProxLabToolkit (matched)", "SAINTexpress-int (matched)", "SAINTexpress-spc (matched)",
          "Limma (matched)", "proDA (matched)"]
LABEL = {TK: "ProxLabToolkit (default)", "ProxLabToolkit (matched)": "ProxLabToolkit*",
         "SAINTexpress-int (matched)": "SAINTexpress-int*", "SAINTexpress-spc (matched)": "SAINTexpress-spc*",
         "Limma (matched)": "limma*", "proDA (matched)": "proDA*"}
RNG = np.random.default_rng(3)
N_BOOT, N_PERM = 1000, 300


def boot_ci(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if not len(x):
        return np.nan, np.nan
    m = [RNG.choice(x, len(x)).mean() for _ in range(N_BOOT)]
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def chance(pred, sets, mask=None):
    pred, sets = np.asarray(pred, object), list(sets)
    mask = np.ones(len(pred), bool) if mask is None else np.asarray(mask)
    out = []
    for _ in range(N_PERM):
        pp = RNG.permutation(pred)
        out.append(np.mean([p in s for p, s, k in zip(pp, sets, mask) if k]))
    return float(np.mean(out))


def style(ax, grid="x"):
    nm.clean(ax)
    if grid:
        ax.grid(axis=grid, color=BAND, lw=0.6, zorder=0)
        ax.set_axisbelow(True)


def box(ax, x, y, w, h, text, fc, ec=None, fs=5.5, bold=False, color=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.012", fc=fc, ec=ec or fc,
                                lw=0.6, transform=ax.transAxes))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=color or INK,
            fontweight="bold" if bold else "normal", transform=ax.transAxes, linespacing=1.15)


def arrow(ax, p, q):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, lw=0.6, color=GREY_D,
                                 transform=ax.transAxes, shrinkA=0, shrinkB=0))


def panel_a(ax):
    import sys as _s, os as _o; _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), ".."))
    from atlas_counts import atlas_counts
    A = atlas_counts()
    ax.axis("off")
    ax.set_title("a  Projecting a new experiment into the atlas", **TL)
    ax.text(0.15, 0.95, "Input (any pipeline)", ha="center", fontsize=5.5, fontweight="bold", color=INK, transform=ax.transAxes)
    ax.text(0.835, 0.95, "Output", ha="center", fontsize=5.5, fontweight="bold", color=INK, transform=ax.transAxes)
    ys, h = [0.66, 0.43, 0.20], 0.18
    for y, t in zip(ys, ["Called proteins", "+ score\n(log2FC, SaintScore ...)", "+ all tested proteins\n(own background)"]):
        box(ax, 0.0, y, 0.30, h, t, NAVY[0], fs=5.0)
    box(ax, 0.38, 0.38, 0.25, 0.30, f"Atlas map\n20 neighbourhoods\n{A['map_proteins']:,} proteins\n{A['map_baits']} bait genes", NAVY[3], fs=5.0,
        color="white")
    for y in ys:
        arrow(ax, (0.305, y + h / 2), (0.375, 0.53))
    oy, oh = [0.72, 0.51, 0.30, 0.09], 0.16
    for y, t in zip(oy, ["Bait placement", "Enriched neighbourhoods", "Most similar atlas baits", "Hits in atlas context"]):
        box(ax, 0.70, y, 0.30, oh, t, BAND, fs=5.0)
        arrow(ax, (0.635, 0.53), (0.695, y + oh / 2))
    ax.text(0.505, 0.24, "web browser (no upload)\nor command line", ha="center", va="center", fontsize=4.8, color=INK2,
            transform=ax.transAxes, style="italic")
    ax.text(0.0, -0.04, f"Benchmark: each of {A['projects']} projects held out in turn, the map refitted without it, and its "
            f"{A['comparisons']} comparisons projected", fontsize=5.0, color=INK, transform=ax.transAxes)


def panel_b(ax, main):
    ax.set_title("b  Placement of held-out baits", **TL)
    rows, src = [], []
    for inp in INPUTS:
        g = main[main.input == inp]
        for key, col, mask_new in (("UniProt, all baits", "uniprot", False), ("UniProt, new baits", "uniprot", True),
                                   ("HPA, all baits", "hpa", False)):
            x = g.dropna(subset=[f"correct_{col}"])
            sets = [set(s.split(";")) for s in x[f"bait_{col}"]]
            mask = ~x.known_bait.values if mask_new else None
            v = x[f"correct_{col}"].astype(float).values
            v = v[mask] if mask is not None else v
            lo, hi = boot_ci(v)
            ch = chance(x.placement.values, sets, mask)
            rows.append((inp, key, v.mean(), lo, hi, ch, len(v)))
    d = pd.DataFrame(rows, columns=["input", "measure", "accuracy", "ci_low", "ci_high", "chance", "n"])
    cols = {"UniProt, all baits": NAVY[3], "UniProt, new baits": NAVY[2], "HPA, all baits": NAVY[1]}
    h = 0.26
    for i, inp in enumerate(INPUTS):
        for j, (msr, c) in enumerate(cols.items()):
            r = d[(d.input == inp) & (d.measure == msr)].iloc[0]
            y = i + (j - 1) * h
            ax.barh(y, r.accuracy, height=h * 0.92, color=c, zorder=2, label=msr if i == 0 else None)
            ax.plot([r.ci_low, r.ci_high], [y, y], color=INK, lw=0.5, zorder=3)
            ax.plot([r.chance, r.chance], [y - h * 0.46, y + h * 0.46], color=GREY_D, lw=1.1, zorder=4,
                    label="chance" if (i == 0 and j == 0) else None)
    ax.set_yticks(range(len(INPUTS)))
    ax.set_yticklabels([LABEL[i] for i in INPUTS])
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("Placement matches the bait's annotated compartment")
    style(ax)
    ax.legend(ncol=2, **{**nm.KEY, "bbox_to_anchor": (0, 1.0)})
    ax.text(1.0, -0.20, "* cut-off matched to 5 false calls per null comparison", ha="right", fontsize=5,
            color=INK2, transform=ax.transAxes)
    return d


def panel_c(ax1, ax2, per, main):
    ds = per[per.input == "ProxLabToolkit default (downsampled)"]
    full = main[main.input == TK].set_index("comparison_id")
    rows = []
    for n, g in ds.groupby("n_calls_drawn"):
        cm = g.groupby("comparison_id")[["correct_uniprot", "nearest_known_frac"]].mean()
        f = full.loc[cm.index]
        for met in ("correct_uniprot", "nearest_known_frac"):
            v = cm[met].dropna()
            lo, hi = boot_ci(v)
            rows.append((int(n), met, v.mean(), lo, hi, f[met].astype(float).mean(), len(v)))
    d = pd.DataFrame(rows, columns=["n_calls", "metric", "mean", "ci_low", "ci_high", "all_calls_same_comparisons", "n"])
    for ax, met, ttl, ch, yl in ((ax1, "correct_uniprot", "c  Placement from few calls", 0.38, "Placement accuracy (UniProt)"),
                                 (ax2, "nearest_known_frac", "", 0.039, "10 most similar baits:\nknown interactors")):
        x = d[d.metric == met]
        ax.errorbar(x.n_calls, x["mean"], yerr=[x["mean"] - x.ci_low, x.ci_high - x["mean"]], color=NAVY[3], lw=0.9,
                    marker="o", ms=2.6, capsize=1.2, elinewidth=0.5, zorder=3, label="random subset of calls")
        ax.scatter(x.n_calls, x.all_calls_same_comparisons, facecolor="white", edgecolor=NAVY[2], s=9, lw=0.6,
                   zorder=4, label="all calls, same comparisons")
        ax.axhline(ch, color=GREY_D, lw=0.7, ls="--", zorder=1)
        ax.text(205, ch, "chance", fontsize=5, color=GREY_D, va="bottom", ha="right")
        ax.set_xscale("log")
        ax.set_xticks([10, 20, 50, 100, 200])
        ax.set_xticklabels(["10", "20", "50", "100", "200"])
        ax.minorticks_off()
        ax.set_xlabel("Calls used")
        ax.set_ylabel(yl)
        style(ax, grid="y")
        if ttl:
            ax.set_title(ttl, **TL)
    ax1.set_ylim(0.3, 0.85)
    ax2.set_ylim(0, 0.15)
    ax1.legend(**{**nm.KEY, "bbox_to_anchor": (0, 1.0)}, ncol=1)
    ax1.axvline(20, color=ORANGE, lw=0.6, ls=":", zorder=1)
    ax1.text(21, 0.32, "warning below 20", fontsize=4.8, color=ORANGE)
    return d


def panel_d(ax, main):
    ax.set_title("d  The most similar atlas baits", **TL)
    rows = []
    for met, lab in (("known", "Known interactor\nof the bait"), ("samecomp", "Shares the bait's\nUniProt compartment")):
        for inp in INPUTS:
            x = main[main.input == inp].dropna(subset=[f"nearest_{met}_frac"])
            lo, hi = boot_ci(x[f"nearest_{met}_frac"])
            rows.append((lab, inp, x[f"nearest_{met}_frac"].mean(), lo, hi, x[f"nearest_{met}_chance"].mean(), len(x)))
    d = pd.DataFrame(rows, columns=["measure", "input", "top10", "ci_low", "ci_high", "all_atlas_baits", "n"])
    for i, lab in enumerate(d.measure.unique()):
        t = d[(d.measure == lab) & (d.input == TK)].iloc[0]
        ax.bar(i - 0.18, t.top10, width=0.34, color=NAVY[3], zorder=2, label="10 most similar" if i == 0 else None)
        ax.plot([i - 0.18] * 2, [t.ci_low, t.ci_high], color=INK, lw=0.5, zorder=3)
        ax.bar(i + 0.18, t.all_atlas_baits, width=0.34, color=GREY, zorder=2, label="all atlas baits" if i == 0 else None)
        o = d[(d.measure == lab) & (d.input != TK)]
        ax.scatter(np.full(len(o), i - 0.18) + np.linspace(-0.09, 0.09, len(o)), o.top10, s=5, color=NAVY[1],
                   edgecolor=INK2, lw=0.3, zorder=4, label="other pipelines" if i == 0 else None)
        ax.text(i - 0.18, t.ci_high + 0.02, f"{t.top10:.0%}", ha="center", fontsize=5, color=INK)
        ax.text(i + 0.18, t.all_atlas_baits + 0.02, f"{t.all_atlas_baits:.0%}", ha="center", fontsize=5, color=INK2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(d.measure.unique())
    ax.set_ylabel("Share of baits")
    ax.set_ylim(0, 1)
    style(ax, grid="y")
    ax.legend(ncol=3, **{**nm.KEY, "bbox_to_anchor": (0, 1.0)})
    return d


def panel_e(ax, main):
    ax.set_title("e  Baits already in the atlas find themselves", **TL)
    g = main[(main.input == TK) & main.known_bait]
    nb = int(g.n_atlas_baits.median())
    rows = []
    for k, lab, c in (("overlap", "partner overlap", NAVY[3]), ("cosine", "neighbourhood profile", NAVY[1])):
        v = np.sort(g[f"self_rank_{k}"].dropna().values)
        y = np.arange(1, len(v) + 1) / len(v)
        ax.step(v, y, where="post", color=c, lw=1.0, label=f"{lab} (median rank {np.median(v):.0f})")
        rows += [(lab, r) for r in v]
    rr = np.arange(1, nb + 1)
    ax.plot(rr, rr / nb, color=GREY_D, lw=0.7, ls="--", label="random")
    ax.set_xscale("log")
    ax.set_xlim(1, nb)
    ax.set_ylim(0, 1)
    ax.set_xlabel(f"Rank of the bait's own atlas profile (of {nb})")
    ax.set_ylabel(f"Cumulative share of comparisons\n(n = {len(g)})")
    style(ax, grid="y")
    ax.legend(**{**nm.KEY, "loc": "upper left", "bbox_to_anchor": (0.0, 0.99)})
    return pd.DataFrame(rows, columns=["measure", "self_rank"])


def panel_f(ax, rk):
    ax.set_title("f  Atlas context and candidate ranking", **TL)
    labs = [("called for the bait elsewhere", "Called for the same bait\nin another project"),
            ("non-proximity interaction", "Known non-proximity\ninteractor")]
    rows = []
    for li, (lab, txt) in enumerate(labs):
        for j, inp in enumerate(INPUTS):
            g = rk[(rk.input == inp) & (rk.label == lab)]
            dlt = (g.AP_C_atlas - g.AP_A_score).values
            lo, hi = boot_ci(dlt)
            p = wilcoxon(g.AP_C_atlas, g.AP_A_score).pvalue if len(g) > 5 else np.nan
            rows.append((txt.replace("\n", " "), inp, dlt.mean(), lo, hi, p, len(g), g.AP_A_score.mean(), g.AP_C_atlas.mean()))
            y = li * (len(INPUTS) + 2.4) + j
            c = NAVY[3] if dlt.mean() > 0 else ORANGE
            ax.plot([lo, hi], [y, y], color=c, lw=0.8, zorder=2)
            ax.scatter(dlt.mean(), y, s=14 if inp == TK else 8, color=c, zorder=3, edgecolor="white", lw=0.3)
        ax.text(-0.138, li * (len(INPUTS) + 2.4) - 1.7, txt.replace("\n", " "), fontsize=5.5, fontweight="bold", color=INK)
    d = pd.DataFrame(rows, columns=["label", "input", "mean_delta_AP", "ci_low", "ci_high", "wilcoxon_P", "n_comparisons",
                                    "AP_score", "AP_score_plus_context"])
    yt = [li * (len(INPUTS) + 2.4) + j for li in range(2) for j in range(len(INPUTS))]
    ax.set_yticks(yt)
    ax.set_yticklabels([LABEL[i] for _ in range(2) for i in INPUTS], fontsize=5.3)
    for t, inp in zip(ax.get_yticklabels(), [i for _ in range(2) for i in INPUTS]):
        if inp == TK:
            t.set_fontweight("bold")
    ax.invert_yaxis()
    ax.axvline(0, color=INK2, lw=0.6)
    ax.set_xlim(-0.14, 0.10)
    ax.set_xticks([-0.10, -0.05, 0, 0.05, 0.10])
    ax.set_xlabel("Change in average precision\n(score + atlas context − score alone)")
    style(ax)
    for li, (lab, txt) in enumerate(labs):
        r = d[(d.input == TK) & (d.label == txt.replace("\n", " "))].iloc[0]
        mant, ex = f"{r.wilcoxon_P:.0e}".split("e")
        ax.text(0.10, li * (len(INPUTS) + 2.4) - 0.9, f"ProxLabToolkit: AP {r.AP_score:.2f} → {r.AP_score_plus_context:.2f}, "
                f"P = {mant} × 10$^{{{int(ex)}}}$, n = {r.n_comparisons}", fontsize=4.8, color=INK2, ha="right", va="center")
    return d


def main():
    nm.rc()
    per = pd.read_csv(f"{IN}/per_query.tsv", sep="\t")
    rk = pd.read_csv(f"{IN}/ranking.tsv", sep="\t")
    main_q = per[per.input != "ProxLabToolkit default (downsampled)"].copy()
    fig = plt.figure(figsize=(180 * nm.MM, 200 * nm.MM))
    gs = fig.add_gridspec(3, 1, left=0.06, right=0.98, top=0.95, bottom=0.07, hspace=0.55, height_ratios=[1.0, 1, 1.05])
    g0 = gs[0].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.48)
    g1 = gs[1].subgridspec(1, 2, wspace=0.30)
    g2 = gs[2].subgridspec(1, 2, wspace=0.48)
    ax_a, ax_b = fig.add_subplot(g0[0]), fig.add_subplot(g0[1])
    gc = g1[0].subgridspec(1, 2, wspace=0.55)
    ax_c1, ax_c2 = fig.add_subplot(gc[0]), fig.add_subplot(gc[1])
    ax_d = fig.add_subplot(g1[1])
    ax_e, ax_f = fig.add_subplot(g2[0]), fig.add_subplot(g2[1])
    panel_a(ax_a)
    db = panel_b(ax_b, main_q)
    dc = panel_c(ax_c1, ax_c2, per, main_q)
    dd = panel_d(ax_d, main_q)
    de = panel_e(ax_e, main_q)
    df = panel_f(ax_f, rk)
    os.makedirs(FIG, exist_ok=True)
    panels = nm.retrofit_letters(fig)
    if "c" in panels:
        panels["c"] = [ax_c1, ax_c2]
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/{STEM}.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/{STEM}_panels", "query_benchmark_")
    with pd.ExcelWriter(f"{FIG}/{STEM}_source_data.xlsx") as xw:
        db.to_excel(xw, sheet_name="b_placement", index=False)
        dc.to_excel(xw, sheet_name="c_downsampling", index=False)
        dd.to_excel(xw, sheet_name="d_similar_baits", index=False)
        de.to_excel(xw, sheet_name="e_self_rank", index=False)
        df.to_excel(xw, sheet_name="f_ranking", index=False)
        main_q.to_excel(xw, sheet_name="per_comparison", index=False)
    print(db.round(3).to_string(index=False))
    print(dd.round(3).to_string(index=False))
    print(df.round(4).to_string(index=False))
    print(f"wrote {FIG}/{STEM}.pdf")


if __name__ == "__main__":
    main()
