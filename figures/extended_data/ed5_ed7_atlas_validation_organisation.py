#!/usr/bin/env python3
"""Extended Data figures for the atlas (main Fig. 4), drawn from the analysis tables (not assembled from panel PNGs).

ED_atlas_validation (Extended Data Fig. 4; Nature Methods style via figures/nm_style.py) - the reanalysis agrees with prior knowledge
 a  per project with author-reported interactions in BioGRID: share of the authors' interactions recovered (dot size =
    baits); open circle = share among those quantified in the reanalysis.
 b  all author-reported pairs by fate in the reanalysis (recovered / quantified, not called / not detected) and all
    reanalysis binding pairs of the same baits (also reported / new).
 c  independent support (non-PL physical interaction or CORUM) by status, vs tested pairs bound by neither.
 d  per reference resource: share of binding vs tested-not-binding pairs supported (log scale); label = odds ratio.
 e  share of binding pairs with published support by confidence tier and by the number of projects detecting the
    pair (any resource / independent of PL).
ED_atlas_organisation (Extended Data Fig. 5) - organisation and context
 a  bait function (UniProt keywords) within each bait-cluster family (number of baits; row-normalised colour).
 b  same bait gene, two comparisons: logFC agreement (Spearman) by context.
 c  similarity of two comparisons at three levels (proteins, complexes, compartments): same bait within / between
    studies vs different baits with the same localization.
 d  why a binding protein of one comparison is missing from another of the same bait: not quantified, sub-threshold,
    or quantified but not enriched.
 e  same bait profiled with two labelling enzymes: partner overlap (Jaccard) and logFC agreement per bait.
 f  robustness: key results with all projects vs Tier 1 projects only (sensitivity_analysis.py).
Usage: python3 ed_atlas_main.py [integrated-dir]   (default Results/BaitInteractomes/integrated)
Output: Results/BaitInteractomes/figures/ED_atlas_validation.{pdf,png}, ED_atlas_organisation.{pdf,png}
        + *_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

B = _HPA_ROOT
IN = sys.argv[1] if len(sys.argv) > 1 else f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
_spec = importlib.util.spec_from_file_location("nm_style", f"{_CODE}/figures/nm_style.py")
nm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nm)
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
# Nature Methods palette (nm_style): navy ramp for the atlas, greys for references and backgrounds
BLUE, DARK, ORANGE, GREEN, GREY, LIGHT = nm.NAVY[3], nm.NAVY[3], nm.NAVY[2], nm.NAVY[1], "#bdbcb6", "#dedcd6"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
CMAP = LinearSegmentedColormap.from_list("navy", ["#f1f0ec", "#dce5ef", "#9db3cc", "#4f6d8f", "#1f3a5f"])
LET = []


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(labelsize=5.5, length=2, width=0.5)


OFF = {"validation": {"a": -0.1, "b": -0.1, "d": -0.12, "c": -0.08},   # dx from the axes' left edge
       "organisation": {"a": -0.17, "b": -0.08, "c": -0.08, "d": -0.15, "e": -0.15, "f": -0.17}}


def put_letters(fig, which):
    """Panel letters; returns {letter: axes} for the single-panel files."""
    for ax, ch in LET:
        nm.letter(fig, ax, ch, dx=OFF[which].get(ch, -0.07), dy=0.02)
    panels = {ch: ax for ax, ch in LET}
    LET.clear()
    return panels


def lab(ax, x, y, s, **kw):
    ax.text(x, y, s, fontsize=kw.pop("fontsize", 4.8), color=kw.pop("color", INK2), **kw)


# ------------------------------------------------------------------------------------------------ ED validation
def ed_validation():
    proj = pd.read_csv(f"{IN}/author_comparison/author_comparison_by_project.tsv", sep="\t")
    sup = pd.read_csv(f"{IN}/author_comparison/author_comparison_support.tsv", sep="\t")
    ns = pd.read_excel(f"{IN}/network_support/FigS_network_support_source_data.xlsx", sheet_name=None)

    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=0.75, left=0.11, right=0.98, top=0.95, bottom=0.13,
                          width_ratios=[1.15, 1, 1.15])

    ax = fig.add_subplot(gs[0, 0])
    p = proj.sort_values("recall")
    y = np.arange(len(p))
    ax.hlines(y, p.recall * 100, p.recall_of_quantified * 100, color=LIGHT, lw=0.8)
    ax.scatter(p.recall * 100, y, s=6 + 0.6 * p.n_baits, color=BLUE, lw=0, zorder=3, label="all authors' hits")
    ax.scatter(p.recall_of_quantified * 100, y, s=6 + 0.6 * p.n_baits, facecolor="white", edgecolor=BLUE, lw=0.6,
               zorder=3, label="hits quantified in reanalysis")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.PXD} ({r.n_baits})" for r in p.itertuples()], fontsize=5)
    tot = proj[["author_hits", "recovered"]].sum()
    ax.axvline(100 * tot.recovered / tot.author_hits, color=MUTED, ls="--", lw=0.5)
    ax.set_xlim(0, 102)
    ax.set_xlabel("Authors' interactions recovered (%)", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="lower right", handletextpad=0.2)
    LET.append((ax, "a"))
    style(ax, "x")

    ax = fig.add_subplot(gs[0, 1:])
    s_ = proj[["recovered", "missed", "not_detected", "new_in_reanalysis"]].sum()
    rows = [("Authors' hits", [("recovered", s_.recovered, BLUE), ("quantified, not called", s_.missed, GREEN),
                               ("not detected in reanalysis", s_.not_detected, LIGHT)]),
            ("Reanalysis\nbinding pairs", [("also reported", s_.recovered, BLUE),
                                           ("new in reanalysis", s_.new_in_reanalysis, ORANGE)])]
    for i, (name, parts) in enumerate(rows):
        left, tot_ = 0, sum(v for _, v, _ in parts)
        for k, (pname, v, col) in enumerate(parts):
            ax.barh(1 - i, v, left=left, height=0.42, color=col, edgecolor="white", lw=0.8)
            txt = f"{pname}\n{int(v):,} ({v / tot_:.0%})"
            if v / tot_ > 0.25:
                ax.text(left + v / 2, 1 - i, txt, ha="center", va="center", fontsize=5,
                        color="white" if col in (BLUE, ORANGE) else INK)
            else:   # small segment: label above (first) or below (second) the bar
                yy = 1 - i + (0.27 if k == 1 else -0.27)
                ax.text(left + v / 2, yy, txt, ha="center", va="bottom" if k == 1 else "top", fontsize=5,
                        color=INK2)
            left += v
    ax.set_yticks([1, 0])
    ax.set_ylim(-0.45, 1.6)
    ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
    ax.set_xlabel("Bait–protein pairs", fontsize=5.5)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v / 1000)}k"))
    LET.append((ax, "b"))
    style(ax, "x")

    ax = fig.add_subplot(gs[1, 0])
    order = ["recovered", "missed (quantified, not called)", "not detected in reanalysis", "new in reanalysis",
             "tested, not binding (neither)"]
    names = ["recovered", "missed\n(quantified)", "not\ndetected", "new in\nreanalysis", "neither"]
    cols = [BLUE, GREEN, LIGHT, ORANGE, GREY]
    q = sup.set_index("status").reindex(order)
    x = np.arange(len(q))
    ax.bar(x, q.independent_support * 100, 0.62, color=cols, edgecolor="white", lw=0.5)
    for xi, r in zip(x, q.itertuples()):
        o = f"\nOR {r.odds_ratio_vs_background:.1f}" if pd.notna(r.odds_ratio_vs_background) else ""
        ax.text(xi, r.independent_support * 100 + 0.3, f"{r.independent_support:.1%}{o}", ha="center",
                fontsize=5, color=INK, va="bottom")
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=5, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, q.independent_support.max() * 100 * 1.35)
    ax.set_ylabel("Independent support (%)", fontsize=5.5)
    LET.append((ax, "c"))
    style(ax)

    ax = fig.add_subplot(gs[1, 1])
    r = ns["a_by_resource"].copy()
    nice = {"BioGRID_nonPL": "BioGRID (non-PL)", "BioGRID_PL": "BioGRID (PL)", "BioPlex_293T": "BioPlex 293T",
            "BioPlex_HCT116": "BioPlex HCT116", "IntAct_nonPL": "IntAct (non-PL)", "IntAct_PL": "IntAct (PL)",
            "HumanCellMap": "Human Cell Map"}
    r["name"] = r.source.map(lambda v: nice.get(v, v))
    r = r.sort_values("odds_ratio")
    y = np.arange(len(r))
    ax.barh(y + 0.18, r.frac_binding * 100, 0.34, color=BLUE, label="binding")
    ax.barh(y - 0.18, r.frac_not_binding * 100, 0.34, color=GREY, label="tested, not binding")
    ax.set_xscale("log")
    ax.set_xticks([0.01, 0.1, 1, 10, 100])
    ax.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
    ax.minorticks_off()
    ax.set_yticks(y)
    ax.set_yticklabels(["any resource" if n == "any" else n for n in r.name], fontsize=5)
    for yi, o in zip(y, r.odds_ratio):
        ax.text(150, yi, f"{o:.1f}", va="center", ha="right", fontsize=5, color=INK)
    ax.text(150, len(r) - 0.2, "OR", ha="right", fontsize=5)
    ax.set_xlim(0.01, 160)
    ax.set_xlabel("Pairs with support (%, log)", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="upper left", bbox_to_anchor=(-0.1, -0.2), ncol=2)
    LET.append((ax, "d"))
    style(ax, "x")

    ax = fig.add_subplot(gs[1, 2])
    cf = ns["b_confidence"].set_index("c")
    rp = ns["c_reproducibility"].set_index("k")
    cats = [("High", cf.loc["High"]), ("Standard", cf.loc["Standard"]), ("1 project", rp.loc[1] if 1 in rp.index
                                                                         else rp.loc["1"]),
            ("2", rp.loc[2] if 2 in rp.index else rp.loc["2"]), ("≥3", rp.loc["≥3"])]
    x = np.array([0, 1.35, 3.05, 4.2, 5.35])
    ax.bar(x - 0.18, [c[1]["any"] * 100 for c in cats], 0.34, color=BLUE, label="any resource")
    ax.bar(x + 0.18, [c[1]["indep"] * 100 for c in cats], 0.34, color=GREEN, label="independent of PL")
    for xi, c in zip(x, cats):
        ax.text(xi - 0.18, c[1]["any"] * 100 + 1.5, f"{c[1]['any']:.0%}", ha="center", fontsize=5, color=INK)
    ax.set_xticks(x)
    kfmt = lambda n: f"{n / 1000:.1f}k" if n >= 1000 else f"{int(n)}"
    ax.set_xticklabels([f"{c[0].replace(' project', '')}\n{kfmt(c[1]['n'])}" for c in cats], fontsize=5)
    ax.text(0.67, 110, "confidence tier", ha="center", fontsize=5, color=INK2, va="top")
    ax.text(4.2, 110, "projects detecting pair", ha="center", fontsize=5, color=INK2, va="top")
    ax.set_xlabel("(n = pairs)", fontsize=5)
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Pairs with published support (%)", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="upper left", bbox_to_anchor=(-0.1, -0.2), ncol=2)
    LET.append((ax, "e"))
    style(ax)

    panels = put_letters(fig, "validation")
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_atlas_validation.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/ED_atlas_validation_panels", "ED_atlas_validation_")
    plt.close(fig)
    with pd.ExcelWriter(f"{FIG}/ED_atlas_validation_source_data.xlsx") as xw:
        proj.to_excel(xw, sheet_name="a_b_by_project", index=False)
        sup.to_excel(xw, sheet_name="c_independent_support", index=False)
        ns["a_by_resource"].to_excel(xw, sheet_name="d_by_resource", index=False)
        ns["b_confidence"].to_excel(xw, sheet_name="e_confidence", index=False)
        ns["c_reproducibility"].to_excel(xw, sheet_name="e_reproducibility", index=False)
    return dict(recall_pooled=tot.recovered / tot.author_hits, median_recall_project=proj.recall.median(),
                new_frac=s_.new_in_reanalysis / (s_.new_in_reanalysis + s_.recovered))


# ------------------------------------------------------------------------------------------------ ED organisation
def ed_organisation():
    fn = pd.read_csv(f"{FIG}/fig1c_function_by_cluster_family.tsv", sep="\t").set_index("function_class")
    pairs = pd.read_csv(f"{IN}/cell_condition_comparison/same_bait_pairs.tsv", sep="\t")
    pairs = pairs[~pairs.PXD_A.eq("PXD058982") & ~pairs.PXD_B.eq("PXD058982") & (pairs.bait_gene != "_markers")]
    sim = pd.read_csv(f"{IN}/context_interpretation/similarity_summary.tsv", sep="\t").set_index("group")
    ab = pd.read_csv(f"{IN}/context_interpretation/absence_decomposition_overall.tsv", sep="\t").set_index("pair")
    tech = pd.read_csv(f"{IN}/technology_comparison/technology_pairs_summary.tsv", sep="\t")
    sens = pd.read_csv(f"{IN}/sensitivity/sensitivity_summary.tsv", sep="\t")

    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=1.0, left=0.17, right=0.98, top=0.95, bottom=0.13,
                          width_ratios=[1.25, 1, 1])

    ax = fig.add_subplot(gs[0, 0])
    f = fn[fn.sum(axis=1) >= 8]
    frac = f.div(f.sum(axis=1), axis=0)
    ax.imshow(frac.values, cmap=CMAP, aspect="auto", vmin=0, vmax=0.7)
    for (i, j), v in np.ndenumerate(f.values):
        if v:
            ax.text(j, i, f"{v}", ha="center", va="center", fontsize=5,
                    color="white" if frac.values[i, j] > 0.45 else INK)
    ax.set_xticks(range(f.shape[1]))
    ax.set_xticklabels([c.replace(" / ", " /\n") for c in f.columns], fontsize=5, rotation=50, ha="right",
                       rotation_mode="anchor")
    ax.set_yticks(range(len(f)))
    ax.set_yticklabels([f"{i} ({n})" for i, n in zip(f.index, f.sum(axis=1))], fontsize=5)
    ax.tick_params(length=0, colors=INK2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    LET.append((ax, "a"))

    ax = fig.add_subplot(gs[0, 1])
    order = ["same study, different condition", "different study, same cell line", "different study, different cell line",
             "different study, cell line unknown"]
    labs = ["same study,\ndiff. condition", "diff. study,\nsame cell line", "diff. study,\ndiff. cell line",
            "diff. study,\nline unknown"]
    data = [pairs.loc[pairs.category == c, "logFC_spearman"].dropna().values for c in order]
    rng = np.random.default_rng(1)
    for i, (d, c) in enumerate(zip(data, [BLUE, nm.GREY_F, nm.GREY_F, nm.GREY_F])):
        ax.scatter(i + rng.uniform(-0.22, 0.22, len(d)), d, s=2.5 if len(d) > 100 else 6, color=c,
                   alpha=0.45 if len(d) > 100 else 0.9, lw=0)
        ax.hlines(np.median(d), i - 0.3, i + 0.3, color=INK, lw=1.0, zorder=3)
    for i, d in enumerate(data):
        ax.text(i, 1.02, f"n={len(d)}", ha="center", fontsize=5)
    ax.set_xticks(range(4))
    ax.set_xticklabels(labs, fontsize=5, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_ylim(-0.4, 1.1)
    ax.set_ylabel("Same-bait logFC agreement (ρ)", fontsize=5.5)
    LET.append((ax, "b"))
    style(ax)

    ax = fig.add_subplot(gs[0, 2])
    grp = ["same bait, within study", "same bait, between studies", "different baits, same localization"]
    gl = ["same bait, within study", "same bait, between studies", "different baits, same loc."]
    lv = [("median_protein", "Proteins"), ("median_complex", "Complexes"), ("median_compartment", "Compartments")]
    cols = [DARK, ORANGE, GREY]
    x = np.arange(3)
    for k, (g, c) in enumerate(zip(grp, cols)):
        ax.bar(x + (k - 1) * 0.26, [sim.loc[g, l] for l, _ in lv], 0.26, color=c, label=gl[k])
    ax.set_xticks(x)
    ax.set_xticklabels([n for _, n in lv], fontsize=5, rotation=30, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("Median similarity of two comparisons", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="upper left")
    LET.append((ax, "c"))
    style(ax)

    ax = fig.add_subplot(gs[1, 0])
    rows = ["within study", "between studies"]
    parts = [("not_quantified", "not quantified", "#f1f0ec"), ("sub_threshold", "sub-threshold", nm.NAVY[1]),
             ("not_enriched", "quantified, not enriched", DARK)]
    for i, rname in enumerate(rows):
        left = 0
        for key, pname, col in parts:
            v = ab.loc[rname, key]
            ax.barh(1 - i, v * 100, left=left, height=0.55, color=col, edgecolor=MUTED if col == "#f1f0ec" else "white",
                    lw=0.5, label=pname if i == 0 else None)
            ax.text(left + v * 50, 1 - i, f"{v:.0%}", ha="center", va="center", fontsize=5,
                    color="white" if col == DARK else INK)
            left += v * 100
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["Within study", "Between studies"], fontsize=5.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Missing binding proteins (%)", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2)
    LET.append((ax, "d"))
    style(ax, "x")

    ax = fig.add_subplot(gs[1, 1])
    t = tech.sort_values("logFC_spearman")
    y = np.arange(len(t))
    ax.scatter(t.jaccard, y, s=14, color=nm.GREY_F, lw=0, label="partner overlap (Jaccard)", zorder=3)
    ax.scatter(t.logFC_spearman, y, s=14, color=DARK, lw=0, label="logFC agreement (ρ)", zorder=3)
    ax.hlines(y, t[["jaccard", "logFC_spearman"]].min(axis=1), t[["jaccard", "logFC_spearman"]].max(axis=1),
              color=LIGHT, lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.bait_gene}{'*' if r.same_study else ''} ({r.tech_A}/{r.tech_B})"
                        for r in t.itertuples()], fontsize=5)
    ax.set_xlim(min(-0.05, float(t[["jaccard", "logFC_spearman"]].min().min()) - 0.05), 0.75)   # rho can be negative (TP53, 2026-12-23)
    ax.set_xlabel("Agreement between enzymes", fontsize=5.5)
    ax.legend(fontsize=5, frameon=False, loc="upper center", bbox_to_anchor=(0.3, -0.2), ncol=1)
    LET.append((ax, "e"))
    style(ax, "x")

    ax = fig.add_subplot(gs[1, 2])
    pick = [("odds ratio, per comparison MH (any resource)", "Support OR (any resource)"),
            ("median rho within study", "Within-study ρ"), ("median rho across studies", "Between-study ρ"),
            ("core pairs supported (any)", "Reproduced pairs supported"),
            ("localization purity of clusters", "Cluster localization purity")]
    s2 = sens.set_index("metric")
    vals = [(pname, s2.loc[m, "all_projects"], s2.loc[m, "tier1_only"]) for m, pname in pick if m in s2.index]
    y = np.arange(len(vals))[::-1]
    for yi, (pname, a, b) in zip(y, vals):
        ref = max(a, b)
        ax.barh(yi + 0.18, a / ref, 0.34, color=BLUE)
        ax.barh(yi - 0.18, b / ref, 0.34, color=GREEN)
        fmt = (lambda v: f"{v:.1f}") if a > 2 else (lambda v: f"{v:.2f}")
        ax.text(a / ref + 0.02, yi + 0.18, fmt(a), va="center", fontsize=5)
        ax.text(b / ref + 0.02, yi - 0.18, fmt(b), va="center", fontsize=5)
    ax.set_yticks(y)
    ax.set_yticklabels([v[0] for v in vals], fontsize=5)
    ax.set_xlim(0, 1.3)
    ax.set_xticks([])
    ari = s2.loc["adjusted Rand index vs all-project clustering", "tier1_only"]
    ntier = int(s2.loc["projects", "tier1_only"])
    ax.set_xlabel("Relative value")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label=f"all projects ({int(s2.loc['projects', 'all_projects'])})"),
                       Patch(color=GREEN, label=f"Tier 1 only ({ntier})")],
              fontsize=5, frameon=False, loc="upper center", bbox_to_anchor=(0.3, -0.24), ncol=1)
    LET.append((ax, "f"))
    style(ax, None)

    panels = put_letters(fig, "organisation")
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_atlas_organisation.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/ED_atlas_organisation_panels", "ED_atlas_organisation_")
    plt.close(fig)
    with pd.ExcelWriter(f"{FIG}/ED_atlas_organisation_source_data.xlsx") as xw:
        fn.to_excel(xw, sheet_name="a_function_by_cluster")
        pairs[["bait_gene", "category", "comparison_A", "comparison_B", "jaccard", "logFC_spearman"]].to_excel(
            xw, sheet_name="b_same_bait_pairs", index=False)
        sim.to_excel(xw, sheet_name="c_similarity")
        ab.to_excel(xw, sheet_name="d_absence")
        tech.to_excel(xw, sheet_name="e_technology", index=False)
        sens.to_excel(xw, sheet_name="f_tier1", index=False)
    med = {c: pairs.loc[pairs.category == c, "logFC_spearman"].median() for c in order}
    return dict(median_rho_by_context={k: round(v, 2) for k, v in med.items()},
                n_tech_baits=len(tech), tech_jaccard_median=tech.jaccard.median(),
                tech_rho_median=tech.logFC_spearman.median())


def main():
    nm.rc()
    print("validation", ed_validation())
    print("organisation", ed_organisation())


if __name__ == "__main__":
    main()
