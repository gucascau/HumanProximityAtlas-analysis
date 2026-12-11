#!/usr/bin/env python3
"""Supplementary Fig. 9 - independent validation of the atlas and map (supports main Fig. 6).

Temporal hold-out (temporal_holdout.py; map rebuilt from comparisons public before 2023-01-01, tested on later ones)
 a  atlas projects by ProteomeXchange announcement year: training (before the cut-off) and test (after).
 b  later baits label proteins predicted for their compartment: Mantel-Haenszel odds ratio (95% CI) of being bound when
    the protein's predicted compartment matches the bait's, by type of prediction.
 c  baits never profiled before, by predicted compartment: filled = compartment in UniProt (overall accuracy: Fig. 5c).
 d  proteins co-bound by a later bait share a training-map neighbourhood more often than proteins only quantified.
Human Protein Atlas imaging (hpa_concordance.py; never used to build or name the map)
 e  agreement by confidence tier for all proteins, proteins not in the Human Cell Map, and those also lacking a UniProt
    location (95% Wilson CI; dash = permuted baseline; n above).
 f  agreement by NMF score bin, observed vs permuted.
STRING v12 (string_comparison.py)
 g  share of called vs tested-not-called pairs with each STRING evidence channel >= 400 (odds ratio above).
 h  STRING combined score of called pairs (all calls and fused score >= 0.95).
 i  STRING links (combined >= 700; co-expression >= 400) whose two proteins share a map neighbourhood vs permuted.
Output: Results/BaitInteractomes/figures/SuppFig_validation.{pdf,png} + _source_data.xlsx
Usage: python3 supp_validation_figure.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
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
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = nm.INK, nm.INK2, nm.GREY_D, "#ffffff"
BLUE, DARK, ORANGE, GREEN, GREY, LIGHT = nm.NAVY[2], nm.NAVY[3], "#D55E00", "#009E73", nm.GREY, "#e4e2dc"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
CUT = 2023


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
    th = f"{IN}/temporal_holdout"
    dates = pd.read_csv(f"{th}/project_dates.tsv", sep="\t")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    t1 = pd.read_csv(f"{th}/test1_colabelling.tsv", sep="\t").set_index("subset")
    t2 = pd.read_csv(f"{th}/test2_bait_placement.tsv", sep="\t").set_index("reference")
    t3 = pd.read_csv(f"{th}/test3_coherence.tsv", sep="\t")
    hc = pd.read_csv(f"{IN}/hpa_concordance/by_confidence.tsv", sep="\t")
    hs = pd.read_csv(f"{IN}/hpa_concordance/by_score.tsv", sep="\t")
    oc = pd.read_csv(f"{IN}/opencell_validation/by_confidence.tsv", sep="\t")
    ocv = pd.read_csv(f"{IN}/opencell_validation/coverage_vs_HPA.tsv", sep="\t")
    ch = pd.read_csv(f"{IN}/string_comparison/support_by_channel.tsv", sep="\t").set_index("channel")
    nov = pd.read_csv(f"{IN}/string_comparison/novelty.tsv", sep="\t", index_col=0)
    na = pd.read_csv(f"{IN}/string_comparison/neighbourhood_agreement.tsv", sep="\t").set_index("links")

    fig = plt.figure(figsize=(7.2, 8.8))
    gs = fig.add_gridspec(3, 1, hspace=0.62, left=0.075, right=0.985, top=0.965, bottom=0.1,
                          height_ratios=[1, 1, 1])
    r1 = gs[0].subgridspec(1, 4, wspace=0.75, width_ratios=[0.95, 1.25, 1.2, 0.85])
    r2 = gs[1].subgridspec(1, 4, wspace=0.62, width_ratios=[1.2, 0.85, 1.2, 0.75])
    r3 = gs[2].subgridspec(1, 3, wspace=0.8, width_ratios=[1.05, 0.95, 0.8])

    # a  timeline
    ax = fig.add_subplot(r1[0])
    pub = set(summ.PXD_ID) - {"WT1Proximity"}
    d = dates[dates.dataset.isin(pub)].assign(year=pd.to_datetime(dates.announce_date, errors="coerce").dt.year)
    d = d.dropna(subset=["year"])
    yrs = np.arange(int(d.year.min()), int(d.year.max()) + 1)
    v = d.groupby("year").size().reindex(yrs, fill_value=0)
    ax.bar(yrs, v.values, 0.72, color=[DARK if y < CUT else ORANGE for y in yrs], lw=0)
    ax.axvline(CUT - 0.5, color=INK2, ls="--", lw=0.6)
    ytop = v.max() * 1.4
    ax.text(CUT - 0.8, ytop, f"training\n{int((d.year < CUT).sum())} projects", ha="right", va="top",
            fontsize=5.0, color=DARK)
    ax.text(CUT - 0.2, ytop, f"test\n{int((d.year >= CUT).sum())} projects", ha="left", va="top",
            fontsize=5.0, color=ORANGE)
    ax.set_ylim(0, v.max() * 1.45)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_xticks(yrs[::3])
    ax.set_xlabel("ProteomeXchange release year", fontsize=5.4, color=INK2)
    ax.set_ylabel("Projects", fontsize=5.4, color=INK2)
    ax.set_title("a  Temporal hold-out", **TL)
    style(ax)

    # b  co-labelling odds ratios
    ax = fig.add_subplot(r1[1])
    rows = [("High/Medium predictions", "high/medium, all"), ("supported (UniProt or HCM), High/Medium", "supported"),
            ("new: no UniProt location, High/Medium", "no UniProt location"),
            ("new: contradicts UniProt, High/Medium", "contradicts UniProt"), ("new baits only", "new baits only")]
    y = np.arange(len(rows))[::-1]
    for yi, (k, lab) in zip(y, rows):
        r = t1.loc[k]
        col = ORANGE if "contradicts" in k else DARK
        ax.errorbar(r.MH_odds_ratio, yi, xerr=[[r.MH_odds_ratio - r.OR_lo], [r.OR_hi - r.MH_odds_ratio]], fmt="o",
                    color=col, ms=3.5, lw=0.8, capsize=1.5)
        ax.text(1.02, yi, f"{r.MH_odds_ratio:.2f}", transform=ax.get_yaxis_transform(), va="center", clip_on=False, fontsize=5.0, color=INK2)
    ax.axvline(1, color=MUTED, lw=0.6, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([lab for _, lab in rows], fontsize=5.0)
    ax.set_xlim(0.8, 3.0)
    ax.set_xlabel(("Odds ratio (95% CI)" if os.environ.get("NMSTYLE") else "Odds ratio, bound if compartment matches\n(Mantel–Haenszel, 95% CI)"), fontsize=5.2, color=INK2)
    ax.set_title("b  Later baits label predictions", **TL)
    style(ax, "x")

    # c  bait placement by compartment (the overall accuracy is in main Fig. 5c)
    ax = fig.add_subplot(r1[2])
    import layered_panels as lp  # noqa: E402
    c_detail = lp.holdout_new_baits(ax)
    ax.set_title("c  New baits by compartment", **TL)

    # d  coherence
    ax = fig.add_subplot(r1[3])
    q = t3.dropna(subset=["same_component_bound", "same_component_quantified"])
    ax.scatter(q.same_component_quantified * 100, q.same_component_bound * 100, s=5, color=BLUE, alpha=0.6, lw=0)
    mx = q.same_component_quantified.quantile(0.99) * 100 * 1.15
    my = q.same_component_bound.max() * 100 * 1.25
    ax.plot([0, mx], [0, mx], color=MUTED, lw=0.6, ls="--")
    frac = (q.same_component_bound > q.same_component_quantified).mean()
    ratio = (q.same_component_bound / q.same_component_quantified).median()   # median per-comparison ratio
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.03, 0.97, f"{frac:.0%} of {len(q)} comparisons\nabove the line;\nmedian ratio {ratio:.2f}", transform=ax.transAxes,
                va="top", fontsize=5.0, color=INK2)
    ax.set_xlim(0, mx)
    ax.set_ylim(0, my)
    ax.set_xlabel("Quantified pairs sharing a\nneighbourhood (%)", fontsize=5.2, color=INK2)
    ax.set_ylabel("Co-bound pairs sharing a\nneighbourhood (%)", fontsize=5.2, color=INK2)
    ax.set_title("d  Coherence", **TL)
    style(ax, "both")

    # e  HPA by tier
    ax = fig.add_subplot(r2[0])
    rel = "Enhanced/Supported/Approved"
    groups = [("all", "all proteins", DARK), ("not in HCM", "not in Human Cell Map", nm.NAVY[2]),
              ("not in HCM, no UniProt location", "not in HCM, no UniProt location", GREY)]
    tiers = ["High", "Medium", "Low"]
    for j, (g, lab, col) in enumerate(groups):
        dd = hc[(hc.hpa_reliability == rel) & (hc.group == g)].set_index("confidence").reindex(tiers)
        xx = np.arange(3) + (j - 1) * 0.24
        ax.errorbar(xx, dd.agreement * 100, yerr=[(dd.agreement - dd.lo) * 100, (dd.hi - dd.agreement) * 100],
                    fmt="o", color=col, ms=3.5, lw=0.8, capsize=1.5, label=lab)
        ax.plot(xx, dd.baseline * 100, "_", ms=8, mew=1.2, color=col, alpha=0.6)
        for xi, r in zip(xx, dd.itertuples()):
            if pd.notna(r.n):
                ax.text(xi, r.hi * 100 + 2, f"{int(r.n)}", ha="center", fontsize=4.3, color=INK2, rotation=90, va="bottom")
    ax.set_xticks(range(3))
    ax.set_xticklabels(tiers, fontsize=5.4)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Confidence tier", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agrees with HPA imaging (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, loc="lower left", handletextpad=0.2, borderaxespad=0.1)
    ax.set_title("e  HPA imaging by confidence", **TL)
    style(ax)

    # f  HPA by score
    ax = fig.add_subplot(r2[1])
    for g, lab, col in groups[:2]:
        dd = hs[(hs.hpa_reliability == rel) & (hs.group == g)]
        x = np.arange(len(dd))
        ax.fill_between(x, dd.lo * 100, dd.hi * 100, color=col, alpha=0.15, lw=0)
        ax.plot(x, dd.agreement * 100, "-o", color=col, ms=2.8, lw=1, label=f"{lab}, observed")
        ax.plot(x, dd.baseline * 100, "--", color=col, lw=0.9, alpha=0.7, label=f"{lab}, permuted")
    labs = list(hs[(hs.hpa_reliability == rel) & (hs.group == "all")].score_bin)
    ax.set_xticks(range(len(labs)))
    ax.set_xticklabels(labs, fontsize=4.8, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 100)
    ax.set_xlabel("NMF component share (score)", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agrees with HPA imaging (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, loc="lower left", ncol=1, handlelength=1.4, borderaxespad=0.1)
    ax.set_title("f  HPA imaging by score", **TL)
    style(ax)

    # g  OpenCell by tier, scored as HPA in e (all grades; baseline permuted within tier and group)
    ax = fig.add_subplot(r2[2])
    ogroups = [("all", "all proteins", DARK), ("not in HCM", "not in Human Cell Map", nm.NAVY[2]),
               ("new assignments", "new assignments", ORANGE)]
    for j, (g, lab, col) in enumerate(ogroups):
        dd = oc[(oc.opencell_grades == "all grades") & (oc.group == g)].set_index("confidence").reindex(tiers)
        xx = np.arange(3) + (j - 1) * 0.24
        ax.errorbar(xx, dd.agreement * 100, yerr=[(dd.agreement - dd.lo) * 100, (dd.hi - dd.agreement) * 100],
                    fmt="o", color=col, ms=3.5, lw=0.8, capsize=1.5, label=lab)
        ax.plot(xx, dd.baseline * 100, "_", ms=8, mew=1.2, color=col, alpha=0.6)
        for xi, r in zip(xx, dd.itertuples()):
            if pd.notna(r.n):
                ax.text(xi, r.hi * 100 + 2, f"{int(r.n)}", ha="center", fontsize=4.3, color=INK2, rotation=90, va="bottom")
    ax.set_xticks(range(3))
    ax.set_xticklabels(tiers, fontsize=5.4)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Confidence tier", fontsize=5.4, color=INK2)
    ax.set_ylabel("Agrees with OpenCell imaging (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, loc="lower left", handletextpad=0.2, borderaxespad=0.1)
    ax.set_title("g  OpenCell imaging by confidence", **TL)
    style(ax)

    # h  coverage of High/Medium sets by OpenCell and HPA
    ax = fig.add_subplot(r2[3])
    cv = ocv.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(cv))
    ax.barh(y + 0.2, 100 * cv.HPA / cv.in_atlas, 0.36, color=GREY, lw=0, label="HPA")
    ax.barh(y - 0.2, 100 * cv.OpenCell / cv.in_atlas, 0.36, color=DARK, lw=0, label="OpenCell")
    for yi, r in zip(y, cv.itertuples()):
        ax.text(100 * r.OpenCell / r.in_atlas + 2, yi - 0.2, f"{r.OpenCell}", va="center", fontsize=4.8, color=INK2)
        ax.text(100 * r.HPA / r.in_atlas + 2, yi + 0.2, f"{r.HPA}", va="center", fontsize=4.8, color=INK2)
    ax.set_yticks(y)
    short = {"High/Medium": "All", "new assignments": "New", "no UniProt location": "No UniProt\nlocation",
             "differs from UniProt": "Differs from\nUniProt"}
    ax.set_yticklabels([f"{short[r.set.strip()]}\n({r.in_atlas:,})" for r in cv.itertuples()], fontsize=4.8)
    ax.set_xlim(0, 115)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Imaged (%)", fontsize=5.4, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, loc="lower right", borderaxespad=0.1)
    ax.set_title("h  Imaging coverage", **TL)
    style(ax, grid="x")

    # g  STRING channels
    ax = fig.add_subplot(r3[0])
    chans = [("experimental", "experiments"), ("database", "databases"), ("coexpression", "co-expression"),
             ("textmining", "text mining"), ("combined_score", "combined")]
    x = np.arange(len(chans))
    ax.bar(x - 0.18, [ch.loc[c, "called_pct"] for c, _ in chans], 0.34, color=DARK, label="called", lw=0)
    ax.bar(x + 0.18, [ch.loc[c, "tested_pct"] for c, _ in chans], 0.34, color=GREY, label="tested, not called", lw=0)
    for xi, (c, _) in zip(x, chans):
        ax.text(xi, ch.loc[c, "called_pct"] + 0.3, f"{ch.loc[c, 'odds_ratio']:.1f}×", ha="center", fontsize=5.0,
                color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([l for _, l in chans], fontsize=5.0, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_ylabel("Pairs with STRING score ≥ 400 (%)", fontsize=5.2, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper left")
    ax.set_title("i  STRING support", **TL)
    style(ax)

    # h  novelty
    ax = fig.add_subplot(r3[1])
    cols = [("none", "none", LIGHT), ("low (<400)", "low", nm.NAVY[1]), ("medium (400–699)", "medium", nm.NAVY[2]),
            ("high (≥700)", "high", DARK)]
    rows_ = list(nov.index)
    for i, rname in enumerate(rows_):
        left = 0
        for k, lab, col in cols:
            val = nov.loc[rname, k]
            ax.barh(len(rows_) - 1 - i, val, left=left, height=0.55, color=col, lw=0, label=lab if i == 0 else None)
            if val > 8:
                ax.text(left + val / 2, len(rows_) - 1 - i, f"{val:.0f}", ha="center", va="center", fontsize=5.0,
                        color="white" if col == DARK or col == nm.NAVY[2] else INK)
            left += val
    ax.set_yticks(range(len(rows_)))
    ax.set_yticklabels([r.replace("Fused_Score", "fused score") for r in rows_[::-1]], fontsize=5.0)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Called pairs (%)", fontsize=5.2, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper center", bbox_to_anchor=(0.4, -0.22), ncol=4,
              title="STRING combined score", title_fontsize=5.0, handlelength=0.8, columnspacing=0.6)
    ax.set_title("j  Novelty", **TL)
    style(ax, "x")

    # i  neighbourhood agreement
    ax = fig.add_subplot(r3[2])
    lk = list(na.index)
    x = np.arange(len(lk))
    ax.bar(x - 0.18, na.same_neighbourhood_pct, 0.34, color=DARK, label="observed", lw=0)
    ax.bar(x + 0.18, na.permuted_pct, 0.34, color=GREY, label="permuted", lw=0)
    for xi, r in zip(x, na.itertuples()):
        ax.text(xi - 0.18, r.same_neighbourhood_pct + 0.6, f"{r.fold:.1f}×", ha="center", fontsize=5.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(["STRING\n≥ 700", "co-expr.\n≥ 400"], fontsize=5.0)
    ax.set_ylabel("Links within one map\nneighbourhood (%)", fontsize=5.2, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper right")
    ax.set_ylim(0, na.same_neighbourhood_pct.max() * 1.35)
    ax.set_title("k  STRING in the map", **TL)
    style(ax)

    panels = nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_validation.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/SuppFig_validation_panels", "validation_")
    with pd.ExcelWriter(f"{FIG}/SuppFig_validation_source_data.xlsx") as xw:
        d.to_excel(xw, sheet_name="a_projects_by_year", index=False)
        t1.to_excel(xw, sheet_name="b_colabelling")
        t2.to_excel(xw, sheet_name="c_bait_placement")
        c_detail.to_excel(xw, sheet_name="c_by_compartment", index=False)
        t3.to_excel(xw, sheet_name="d_coherence", index=False)
        hc.to_excel(xw, sheet_name="e_hpa_by_confidence", index=False)
        hs.to_excel(xw, sheet_name="f_hpa_by_score", index=False)
        oc.to_excel(xw, sheet_name="g_opencell_by_confidence", index=False)
        ocv.to_excel(xw, sheet_name="h_imaging_coverage", index=False)
        cand = pd.read_csv(f"{IN}/opencell_validation/imaging_candidates.tsv", sep="\t", index_col=0)
        cand = cand[~cand.index.str.match(r"^KRT\d")]
        cand.to_excel(xw, sheet_name="h_new_assignments_imaging")
        ch.to_excel(xw, sheet_name="i_string_channels")
        nov.to_excel(xw, sheet_name="j_string_novelty")
        na.to_excel(xw, sheet_name="k_string_neighbourhoods")
    print(dict(train=int((d.year < CUT).sum()), test=int((d.year >= CUT).sum()), coherence_frac=round(frac, 3),
               coherence_ratio=round(ratio, 2)))


if __name__ == "__main__":
    main()
