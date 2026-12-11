#!/usr/bin/env python3
"""Core vs periphery of baits profiled in many comparisons.

Core interactor of a bait: binding (adj. P <= 0.05, logFC > 0.25) in >= CORE of the bait's comparisons in
which the protein was quantified, and quantified in >= MIN_Q of those comparisons. Comparisons with
< MIN_CALLS binding proteins (failed labelling) are not counted. Periphery: recurrent (binding in >= 2
comparisons, not core) or context-specific (binding in 1 comparison). Baits with < MIN_COMP usable
comparisons are not shown (with 3 comparisons, e.g. PPP3CA, 'core' only means 'found three times'). Background carboxylases removed;
PXD058982 (re-deposit of PXD013527) left out.
Properties per class: median of each protein's median logFC; published support of the bait-protein pair
(any resource; independent of PL = non-PL physical or CORUM; network_support/pair_support.tsv.gz); share of
all 515 bait genes binding the protein (shared_binding/protein_sharing.tsv).
Figure (Results/BaitInteractomes/figures/fig_core_periphery.{pdf,png}):
  a composition of each bait's binding proteins (core / recurrent / context-specific)
  b median logFC of core vs periphery binding proteins, per bait (paired)
  c published support, core vs periphery, per bait
  d core interactors (top by logFC) per bait
Tables: integrated/bait_comparison_changes/core_periphery_{proteins,summary}.tsv
Usage: python3 plot_core_periphery.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
BAITS = ["VHL", "TARDBP", "TPMT", "TERF2IP", "LMNA", "EXD2", "PPP3CA"]
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
CORE, MIN_Q, MIN_CALLS, MIN_COMP = 0.8, 0.5, 10, 4   # baits need >= MIN_COMP usable comparisons
MM = 1 / 25.4
COL = {"core": "#184f95", "recurrent": "#86b6ef", "context-specific": "#d3d1c7"}
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"


def style(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def main():
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans", "axes.edgecolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6})
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.bait_gene.isin(BAITS) & ~summ.PXD_ID.isin(DROP)].set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene) & ~long.prey.isin(BACKGROUND)]
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    calls = long.groupby("comparison_id").bind.sum()
    long = long[long.comparison_id.map(calls) >= MIN_CALLS]
    sup = pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t",
                      usecols=["bait_gene", "prey", "n_sources", "support_category"])
    sup = sup.drop_duplicates(["bait_gene", "prey"]).set_index(["bait_gene", "prey"])
    share = pd.read_csv(f"{IN}/shared_binding/protein_sharing.tsv", sep="\t", index_col=0).n_baits_binding / 515

    rows = []
    for bait in BAITS:
        d = long[long.bait_gene == bait]
        n_comp = d.comparison_id.nunique()
        g = d.groupby("prey").agg(n_quant=("comparison_id", "nunique"), n_bind=("bind", "sum"),
                                  median_logFC=("max_logFC", lambda x: x[d.loc[x.index, "bind"]].median()))
        g = g[g.n_bind > 0]
        g["frac_bound_where_quantified"] = g.n_bind / g.n_quant
        g["cls"] = np.where((g.frac_bound_where_quantified >= CORE) & (g.n_quant >= MIN_Q * n_comp) & (g.n_bind >= 2),
                            "core", np.where(g.n_bind >= 2, "recurrent", "context-specific"))
        g["bait_gene"], g["n_comparisons"] = bait, n_comp
        s = sup.reindex(pd.MultiIndex.from_arrays([[bait] * len(g), g.index]))
        g["any_support"] = (s.n_sources.fillna(0) > 0).values
        g["independent_support"] = s.support_category.fillna("5").str.startswith(("1", "2")).values
        g["share_of_baits_binding"] = g.index.map(share)
        rows.append(g.reset_index())
    p = pd.concat(rows, ignore_index=True)
    p = p[p.n_comparisons >= MIN_COMP]
    p.to_csv(f"{IN}/bait_comparison_changes/core_periphery_proteins.tsv", sep="\t", index=False)
    p["periphery"] = np.where(p.cls == "core", "core", "periphery")
    s = p.groupby(["bait_gene", "periphery"]).agg(n=("prey", "size"), median_logFC=("median_logFC", "median"),
                                                  any_support=("any_support", "mean"),
                                                  independent_support=("independent_support", "mean"),
                                                  share_of_baits=("share_of_baits_binding", "median")).unstack()
    comp = p.groupby("bait_gene").n_comparisons.first()
    s.columns = [f"{a}_{b}" for a, b in s.columns]
    s.insert(0, "n_comparisons", comp)
    s.to_csv(f"{IN}/bait_comparison_changes/core_periphery_summary.tsv", sep="\t")
    pool = p.groupby("periphery").agg(n=("prey", "size"), median_logFC=("median_logFC", "median"),
                                      any_support=("any_support", "mean"), independent=("independent_support", "mean"),
                                      share_of_baits=("share_of_baits_binding", "median"))
    print("comparisons used (>= %d calls):" % MIN_CALLS, comp.to_dict())
    print(pool.round(3).to_string())
    with pd.option_context("display.width", 220):
        print(s.round(2).to_string())

    # figure
    order = [b for b in BAITS if b in set(p.bait_gene)]
    s = s.loc[order]
    fig = plt.figure(figsize=(180 * MM, 118 * MM))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 0.9, 1.1], height_ratios=[1, 0.95], hspace=0.75, wspace=0.75)

    ax = fig.add_subplot(gs[0, 0])                              # a composition
    comp_cls = p.groupby(["bait_gene", "cls"]).size().unstack(fill_value=0).reindex(order)
    frac = comp_cls.div(comp_cls.sum(axis=1), axis=0)
    left = np.zeros(len(order))
    for c in ["core", "recurrent", "context-specific"]:
        ax.barh(range(len(order)), frac[c], left=left, color=COL[c], height=0.7, edgecolor="white", linewidth=0.6,
                label=c)
        left += frac[c].values
    for i, bait in enumerate(order):
        ax.text(1.03, i, f"{int(comp_cls.loc[bait, 'core'])}/{int(comp_cls.loc[bait].sum())}", va="center",
                fontsize=5.5, color=INK2, transform=ax.get_yaxis_transform())
    ax.text(1.03, -0.85, "core/all", fontsize=5.5, color=INK2, transform=ax.get_yaxis_transform())
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{b} ({comp[b]})" for b in order])
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_xlabel("Share of binding proteins")
    ax.legend(frameon=False, fontsize=5.5, loc="upper left", bbox_to_anchor=(-0.05, -0.32), ncol=3, handlelength=1,
              columnspacing=0.8)
    style(ax, "x")
    ax.set_title("a  Core is a small part\n    (n comparisons)", loc="left", fontweight="bold", color=INK, fontsize=7)

    ax = fig.add_subplot(gs[0, 1])                              # b paired logFC
    ys = s.median_logFC_core.sort_values()
    lab_y, last = {}, -np.inf
    gap = (ys.max() - ys.min()) * 0.07 + 0.02
    for bait, v in ys.items():                                  # spread labels so they do not overlap
        last = max(v, last + gap)
        lab_y[bait] = last
    for i, bait in enumerate(order):
        a, b = s.loc[bait, "median_logFC_core"], s.loc[bait, "median_logFC_periphery"]
        ax.plot([0, 1], [a, b], color="#d3d1c7", lw=0.8, zorder=1)
        ax.text(-0.08, lab_y[bait], bait, ha="right", va="center", fontsize=5.3, color=INK2)
    ax.scatter(np.zeros(len(order)), s.median_logFC_core, s=14, color=COL["core"], zorder=2, linewidths=0)
    ax.scatter(np.ones(len(order)), s.median_logFC_periphery, s=14, color="#b4b2a9", zorder=2, linewidths=0)
    n_up = int((s.median_logFC_core > s.median_logFC_periphery).sum())
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["core", "periphery"])
    ax.set_xlim(-0.75, 1.35)
    ax.set_ylabel("Median logFC")
    ax.text(0.5, 1.0, f"core higher in {n_up}/{len(order)} baits", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=5.5, color=INK2)
    style(ax)
    ax.set_title("b  Core is enriched\n    most strongly", loc="left", fontweight="bold", color=INK, fontsize=7, pad=12)

    ax = fig.add_subplot(gs[0, 2])                              # c support per bait
    x = np.arange(len(order))
    w = 0.38
    ax.bar(x - w / 2, s.any_support_core, w, color=COL["core"], label="core")
    ax.bar(x + w / 2, s.any_support_periphery, w, color="#b4b2a9", label="periphery")
    nodata = (s.any_support_core < 0.01) & (s.any_support_periphery < 0.01)   # essentially unstudied bait
    for i in np.where(nodata)[0]:
        ax.text(i, 0.02, "little\npublished\ndata", ha="center", va="bottom", fontsize=4.8, color=INK2)
    has = ~nodata
    n_sup = int((s.any_support_core[has] > s.any_support_periphery[has]).sum())
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=45, ha="right")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_ylabel("Published support")
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, fontsize=5.5, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1)
    ax.text(1.0, 1.0, f"core higher in {n_sup}/{int(has.sum())}\nbaits with published data", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.5, color=INK2)
    style(ax)
    ax.set_title("c  Core is known", loc="left", fontweight="bold", color=INK, fontsize=7, pad=14)

    ax = fig.add_subplot(gs[1, :])                              # d core lists
    ax.set_axis_off()
    ax.set_title("d  Core interactors (top 12 by logFC; number of core proteins in brackets)", loc="left",
                 fontweight="bold", color=INK, fontsize=7)
    y = 0.97
    for bait in order:
        c = p[(p.bait_gene == bait) & (p.cls == "core")].sort_values("median_logFC", ascending=False)
        names = [f"{r.prey}*" if r.independent_support else r.prey for r in c.head(12).itertuples()]
        ax.text(0.0, y, f"{bait} [{len(c)}]", fontsize=6.5, fontweight="bold", color=INK, transform=ax.transAxes, va="top")
        ax.text(0.14, y, ", ".join(names) if names else "-", fontsize=6.2, color=INK2, transform=ax.transAxes, va="top")
        y -= 0.15
    ax.text(0.0, y - 0.02, "* independent published support (non-PL physical interaction or CORUM). Core: binding in >= 80% "
            "of the bait's comparisons where quantified (and quantified in >= 50%); comparisons with < 10 binding proteins "
            "excluded; baits with >= 4 usable comparisons.", fontsize=5.4, color=INK2, transform=ax.transAxes, va="top")
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_core_periphery.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
