#!/usr/bin/env python3
"""Does the spatial result depend on the scoring method? (scoring_atlas_benchmark.py outputs)

 a  coverage: proteins mapped and High + Medium assignments of atlases built from each method's calls at the same
    null-call burden (5 and 1 false calls per null comparison), atlas without the Human Cell Map projects.
 b  agreement above chance (lift) on the proteins common to all maps at that burden, Human Cell Map and HPA, with
    the paired difference from ProxLabToolkit (95% bootstrap CI) labelled.
Output: Results/BaitInteractomes/figures/Fig_scoring_swap.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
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
SB = f"{B}/Results/BaitInteractomes/integrated/scoring_atlas_benchmark"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = nm.INK, nm.INK2, nm.GREY_D, "#ffffff"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
METH = [("ProxLabToolkit", "ProxLabToolkit", nm.NAVY[3]), ("proDA", "proDA", nm.NAVY[2]),
        ("Limma", "Limma", nm.NAVY[1]), ("SAINTexpress-int", "SAINTx\nint.", "#D55E00"),
        ("SAINTexpress-spc", "SAINTx\nspc", "#f2a57c")]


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
    info = pd.read_csv(f"{SB}/maps.tsv", sep="\t")
    ev = pd.read_csv(f"{SB}/evaluation.tsv", sep="\t")
    pdiff = pd.read_csv(f"{SB}/paired_lift_vs_toolkit.tsv", sep="\t")
    thr = pd.read_csv(f"{B}/Results/Benchmark/matched_fpr_thresholds.tsv", sep="\t")
    spk = pd.read_csv(f"{B}/Results/Benchmark/spikein_summary.tsv", sep="\t").set_index("method")
    sc = pd.read_csv(f"{SB}/scores_long.tsv.gz", sep="\t")
    T = 5.0
    info = info[(info.setting == "noHCM") & np.isclose(info.target.fillna(-1), T)].set_index("method")
    ev = ev[(ev.setting == "noHCM") & (ev.subset == "common proteins") & np.isclose(ev.comparison_target, T)]
    pdiff = pdiff[(pdiff.setting == "noHCM") & (pdiff.coverage == 1.0) & np.isclose(pdiff.target, T)]
    names = [m for m, _, _ in METH]
    cols = [c for _, _, c in METH]
    labs = ["ProxLabToolkit", "proDA", "Limma", "SAINTx int.", "SAINTx spc"]
    cut = thr[np.isclose(thr.target, T)].set_index("method").cutoff
    distinct = {m: sc.loc[(sc[m].fillna(0) >= cut[m]) & (sc[m].fillna(0) > 0), "prey"].nunique() for m in names}

    fig = plt.figure(figsize=(7.2, 5.6))
    G2 = fig.add_gridspec(2, 1, hspace=0.75, left=0.075, right=0.99, top=0.93, bottom=0.2)
    gs = G2[0].subgridspec(1, 5, wspace=0.55)
    x = np.arange(len(METH))

    def bars(ax, vals, fmt, ylab, ylim, title=None):
        ax.bar(x, vals, 0.62, color=cols, lw=0)
        for xi, v in zip(x, vals):
            ax.text(xi, v + ylim * 0.015, fmt(v), ha="center", fontsize=5.0, color=INK2)
        ax.set_xticks(x)
        ax.set_xticklabels(labs, fontsize=5.0, rotation=40, ha="right", rotation_mode="anchor")
        ax.set_ylim(0, ylim)
        ax.set_ylabel(ylab, fontsize=5.2, color=INK2)
        if title:
            ax.set_title(title, **TL)
        style(ax)

    # a  detection breadth
    ax = fig.add_subplot(gs[0])
    bars(ax, [distinct[m] for m in names], lambda v: f"{v / 1000:.2f}k", "Distinct proteins called\n(690 comparisons)",
         9000, "a  Detection")
    ax = fig.add_subplot(gs[1])
    bars(ax, [spk.loc[m, "sens_5"] * 100 for m in names], lambda v: f"{v:.0f}%", "Spike-in recall (%)", 50)
    # b  coverage
    ax = fig.add_subplot(gs[2])
    bars(ax, info.reindex(names).proteins_mapped.values, lambda v: f"{v / 1000:.1f}k", "Proteins in the map", 6200,
         "b  Map coverage")
    ax.scatter(x, info.reindex(names).high_medium.values, marker="_", s=60, color=INK, lw=1.2, zorder=3)
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.02, 0.98, "dash: High + Medium", transform=ax.transAxes, va="top", fontsize=5.0, color=INK2)
    # c  accuracy on common proteins
    for j, ref in enumerate(["Human Cell Map", "HPA imaging"]):
        ax = fig.add_subplot(gs[3 + j])
        d = ev[ev.reference == ref].set_index("method").reindex(names)
        bars(ax, d.lift.values * 100, lambda v: "", "Agreement above chance\n(points)" if j == 0 else "",
             60 if j == 0 else 45, "c  Accuracy, same proteins" if j == 0 else None)
        for xi, m in zip(x, names):
            if m == "ProxLabToolkit":
                ax.text(xi, d.loc[m, "lift"] * 100 + 1, f"{d.loc[m, 'lift'] * 100:.0f}", ha="center", fontsize=5.0,
                        color=INK2)
                continue
            r = pdiff[(pdiff.reference == ref) & (pdiff.method == m)].iloc[0]
            sig = (r.lo > 0) or (r.hi < 0)
            v = round(r["diff"] * 100)
            ax.text(xi, d.loc[m, "lift"] * 100 + 1, f"{v:+d}" if v else "0", ha="center", fontsize=5.0,
                    color=INK if sig else MUTED, fontweight="bold" if sig else "normal")
        ax.text(0.03, 0.98, f"{ref}\nn = {int(d.n.iloc[0]):,}", transform=ax.transAxes, va="top", fontsize=5.0,
                color=INK)

    # d,e  atlas with / without the comparisons removed by the > 50% rule (atlas_qc_variant.py)
    AQ = f"{B}/Results/BaitInteractomes/integrated/atlas_qc_variant"
    am = pd.read_csv(f"{AQ}/maps.tsv", sep="\t")
    ae = pd.read_csv(f"{AQ}/evaluation.tsv", sep="\t")
    _all = am[am.setting == "all"].set_index("variant").comparisons
    n_added = int(_all["+ high_frac"] - _all["current"])  # comparisons restored by dropping the > 50% rule
    VAR = [("current", "Published set", nm.NAVY[3]), ("+ high_frac", f"+ {n_added} comparisons\n(> 50% called)", "#D55E00"),
           ("raw QC", "Raw-intensity\nQC set", "#f2a57c")]
    g2 = G2[1].subgridspec(1, 4, wspace=0.6, width_ratios=[1, 1, 1.3, 1.3])
    for j, (col, ylab, ttl) in enumerate((("proteins_mapped", "Proteins in the map", "d  Atlas test: coverage"),
                                          ("high", "High-confidence proteins", None))):
        ax = fig.add_subplot(g2[j])
        dm = am[am.setting == "noHCM"].set_index("variant").reindex([v for v, _, _ in VAR])
        xv = np.arange(len(VAR))
        ax.bar(xv, dm[col], 0.6, color=[c for _, _, c in VAR], lw=0)
        for xi, vv in zip(xv, dm[col]):
            ax.text(xi, vv * 1.01, f"{int(vv):,}", ha="center", va="bottom", fontsize=5.0, color=INK2)
        ax.set_xticks(xv)
        ax.set_xticklabels([l for _, l, _ in VAR], fontsize=5.0, rotation=30, ha="right", rotation_mode="anchor")
        ax.set_ylabel(ylab, fontsize=5.2, color=INK2)
        ax.set_ylim(0, dm[col].max() * 1.2)
        if ttl:
            ax.set_title(ttl, **TL)
        style(ax)
    for j, ref in enumerate(["Human Cell Map", "HPA imaging"]):
        ax = fig.add_subplot(g2[2 + j])
        de = ae[(ae.setting == "noHCM") & (ae.reference == ref)]
        subs = [("proteins in the current map", "proteins already\nin the map"), ("proteins gained", "proteins\ngained")]
        xv = np.arange(len(subs))
        for k, (v, lab, c) in enumerate(VAR):
            vals = [de[(de.variant == v) & (de.subset == sname)].lift.mean() * 100 for sname, _ in subs]
            ax.bar(xv + (k - 1) * 0.26, vals, 0.25, color=c, lw=0, label=lab.replace("\n", " "))
        ax.set_xticks(xv)
        ax.set_xticklabels([l for _, l in subs], fontsize=5.0)
        ax.set_ylim(0, 50)
        ax.set_ylabel("Agreement above chance (points)" if j == 0 else "", fontsize=5.2, color=INK2)
        ax.text(0.97, 0.97, ref, transform=ax.transAxes, ha="right", va="top", fontsize=5.0, color=INK)
        if j == 0:
            ax.set_title("e  Atlas test: accuracy", **TL)
        else:
            ax.legend(fontsize=5.0, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.9))
        style(ax)

    # notes moved to the figure legend (Nature Methods style)
    panels = nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_scoring_robustness.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/ED_scoring_robustness_panels", "scoring_robustness_")
    with pd.ExcelWriter(f"{FIG}/ED_scoring_robustness_source_data.xlsx") as xw:
        am.to_excel(xw, sheet_name="d_atlas_variants", index=False)
        ae.to_excel(xw, sheet_name="e_atlas_variant_eval", index=False)
        pd.DataFrame(dict(method=names, distinct_proteins_called=[distinct[m] for m in names],
                          spikein_recall_matched5=[spk.loc[m, "sens_5"] for m in names])).to_excel(
            xw, sheet_name="a_detection", index=False)
        info.reset_index().to_excel(xw, sheet_name="b_maps", index=False)
        ev.to_excel(xw, sheet_name="c_common_proteins", index=False)
        pdiff.to_excel(xw, sheet_name="c_paired_vs_toolkit", index=False)
    print("written Fig_scoring_swap", distinct)


if __name__ == "__main__":
    main()
