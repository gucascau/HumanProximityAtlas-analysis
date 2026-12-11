#!/usr/bin/env python3
"""Extended Data figure - prospective (temporal hold-out) and imaging validation of the proximity map.

 a  Comparisons by public release year; training (before 2023) vs test (2023 on + new WT1 data).
 b  Test 1: Mantel-Haenszel odds ratio that a protein is bound by a later bait whose UniProt compartment matches the
    protein's training-map prediction (95% bootstrap CI over comparisons), by prediction subset.
 c  Test 2: compartment of baits never profiled before 2023, predicted from their bound proteins, vs UniProt and HPA;
    grey = permuted baseline (97.5th percentile whisker).
 d  Test 3: per test comparison, fraction of co-bound protein pairs sharing a training-map component vs pairs of
    quantified proteins.
 e  Summary of the split and the gap-filling vs contradicting result. (Agreement with HPA imaging is shown in
    ED_atlas_validation c, from hpa_concordance.py.)
Inputs: temporal_holdout.py outputs.
Output: Results/BaitInteractomes/figures/ED_prospective_validation.{pdf,png}
Usage: python3 ed_prospective_validation.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

I = _HPA_ROOT + "/Results/BaitInteractomes/integrated"
TH, HP = f"{I}/temporal_holdout", f"{I}/hpa_concordance"
FIG = _HPA_ROOT + "/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
BLUE, LBLUE, ORANGE, GREY = "#184f95", "#7fa7dc", "#eb6834", "#b4b2a9"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.6, length=2, width=0.5)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)


def main():
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 6, hspace=0.6, wspace=2.2)

    # a timeline
    import sys, os  # noqa: E401
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from temporal_holdout import split, CUTOFF
    s = split()
    s["year"] = np.where(s.PXD_ID.eq("WT1Proximity"), 2026, pd.to_datetime(s.announce_date).dt.year)
    ax = fig.add_subplot(gs[0, 0:2])
    yrs = np.arange(int(s.year.min()), 2027)
    tr = s[s.set == "train"].year.value_counts().reindex(yrs, fill_value=0)
    te = s[s.set == "test"].year.value_counts().reindex(yrs, fill_value=0)
    ax.bar(yrs, tr, 0.75, color=BLUE, label=f"training (n={int(tr.sum())})")
    ax.bar(yrs, te, 0.75, bottom=tr, color=ORANGE, label=f"test (n={int(te.sum())})")
    ax.axvline(int(CUTOFF[:4]) - 0.5, color=MUTED, lw=0.6, ls="--")
    ax.set_xticks(yrs[::2])
    ax.set_xticklabels([str(y)[2:] for y in yrs[::2]], fontsize=5.2)
    ax.set_xlabel("Public release year ('YY)", fontsize=5.8, color=INK2)
    ax.set_ylabel("Comparisons", fontsize=5.8, color=INK2)
    ax.set_ylim(0, tr.max() * 1.35)
    ax.legend(fontsize=5, frameon=False, loc="upper left", ncol=2, columnspacing=0.8, handlelength=1)
    ax.set_title("a  Temporal split", **TL)
    style(ax)

    # b forest
    t1 = pd.read_csv(f"{TH}/test1_colabelling.tsv", sep="\t").set_index("subset")
    sel = [("all predictions", "All"), ("High/Medium predictions", "High/Medium"),
           ("supported (UniProt or HCM), High/Medium", "  known (UniProt/HCM)"),
           ("new: no UniProt location, High/Medium", "  no UniProt location"),
           ("new: contradicts UniProt, High/Medium", "  contradicts UniProt"),
           ("new baits only", "New baits only")]
    ax = fig.add_subplot(gs[0, 2:4])
    for i, (k, lab) in enumerate(sel):
        r = t1.loc[k]
        y = len(sel) - 1 - i
        col = GREY if "contradicts" in k else BLUE
        ax.plot([r.OR_lo, r.OR_hi], [y, y], color=col, lw=1)
        ax.plot(r.MH_odds_ratio, y, "o", ms=3.5, color=col, mec="white", mew=0.5)
        ax.text(3.05, y, f"{r.MH_odds_ratio:.2f}", fontsize=5, va="center", color=INK2)
    ax.axvline(1, color=MUTED, lw=0.6, ls="--")
    ax.set_yticks(range(len(sel)))
    ax.set_yticklabels([lab for _, lab in sel][::-1], fontsize=5.2)
    ax.set_xscale("log")
    ax.set_xlim(0.7, 3.4)
    ax.set_xticks([0.75, 1, 1.5, 2, 3])
    ax.set_xticklabels(["0.75", "1", "1.5", "2", "3"])
    ax.set_xlabel("Odds ratio, bound by matched bait", fontsize=5.8, color=INK2)
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_title("b  Later experiments", **TL)
    style(ax, "x")

    # c bait placement
    t2 = pd.read_csv(f"{TH}/test2_bait_placement.tsv", sep="\t")
    ax = fig.add_subplot(gs[0, 4:6])
    x = np.arange(len(t2))
    ax.bar(x - 0.18, 100 * t2.accuracy, 0.34, color=BLUE, label="map")
    ax.bar(x + 0.18, 100 * t2.permuted_baseline, 0.34, color=GREY, label="permuted")
    ax.errorbar(x + 0.18, 100 * t2.permuted_baseline, yerr=[np.zeros(len(t2)), 100 * (t2.perm_hi - t2.permuted_baseline)],
                fmt="none", color="#6f6e69", lw=0.6, capsize=1.5)
    for xi, r in zip(x, t2.itertuples()):
        ax.text(xi - 0.18, 100 * r.accuracy + 2, f"{100 * r.accuracy:.0f}%", ha="center", fontsize=5, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r.reference}\n({r.n_baits} baits)" for r in t2.itertuples()], fontsize=5.2)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Bait compartment correct (%)", fontsize=5.8, color=INK2)
    ax.legend(fontsize=5, frameon=False, loc="upper right", ncol=2)
    ax.set_title("c  Placing new baits", **TL)
    style(ax)

    # d coherence
    t3 = pd.read_csv(f"{TH}/test3_coherence.tsv", sep="\t")
    ax = fig.add_subplot(gs[1, 0:2])
    ax.scatter(t3.same_component_quantified, t3.same_component_bound, s=6,
               color=BLUE, lw=0, alpha=0.7)
    lim = max(t3.same_component_quantified.max(), t3.same_component_bound.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=MUTED, lw=0.6, ls="--")
    ax.set_xlim(0, 0.2)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Same component, quantified pairs", fontsize=5.8, color=INK2)
    ax.set_ylabel("Same component, co-bound pairs", fontsize=5.8, color=INK2)
    ax.text(0.97, 0.88, f"{(t3.same_component_bound > t3.same_component_quantified).mean():.0%} above diagonal\n"
            f"median ratio {(t3.same_component_bound / t3.same_component_quantified).median():.2f}",
            transform=ax.transAxes, ha="right", fontsize=5, color=INK2)
    ax.set_title("d  Co-bound share components", **TL)
    style(ax, "both")

    # e text summary of the split
    ax = fig.add_subplot(gs[1, 2:5])
    ax.axis("off")
    n_tr, n_te = int((s.set == "train").sum()), int((s.set == "test").sum())
    lines = [("Training map", f"{n_tr} comparisons, {s[s.set == 'train'].PXD_ID.nunique()} projects"),
             ("Test data", f"{n_te} comparisons, {s[s.set == 'test'].PXD_ID.nunique()} projects"),
             ("New baits in test", f"{int(t2.n_baits.max())} placed; 79 never profiled before"),
             ("Gap-filling predictions", f"OR {t1.loc['new: no UniProt location, High/Medium', 'MH_odds_ratio']:.2f} "
                                         "(replicate)"),
             ("Contradicting UniProt", f"OR {t1.loc['new: contradicts UniProt, High/Medium', 'MH_odds_ratio']:.2f} "
                                       "(do not replicate)")]
    ax.set_title("e  Summary", **TL)
    for i, (k, v) in enumerate(lines):
        ax.text(0.0, 0.88 - i * 0.18, k, fontsize=5.6, fontweight="bold", color=INK, transform=ax.transAxes)
        ax.text(0.0, 0.80 - i * 0.18, v, fontsize=5.4, color=INK2, transform=ax.transAxes)

    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_prospective_validation.{ext}", dpi=300, bbox_inches="tight")
    print(f"{FIG}/ED_prospective_validation.png")


if __name__ == "__main__":
    main()
