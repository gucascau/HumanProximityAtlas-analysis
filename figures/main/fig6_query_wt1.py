#!/usr/bin/env python3
"""Main Fig. 6 - the atlas places new experiments: a performance estimate, then a worked example (2026-12-08; volcano added and c-e -> d-f on 2026-12-09).
 a  the query (any results table or gene list -> atlas map -> placement, enriched neighbourhoods, similar baits) and
    the two evaluations below
 b  project hold-out benchmark: placement accuracy vs UniProt and HPA, all comparisons and baits absent from the
    training projects (highlighted), n evaluable, 95% bootstrap CI, chance ticks (same computation and seed as
    Supplementary Fig. query benchmark panel b; integrated/atlas_query/benchmark/per_query.tsv)
 c  WT1 vs mock volcano, WT1 (bait) in grey, with the candidate ranks of Supplementary Fig. 15c,d and Supplementary
    Table 8 (wt1_volcano_ranked; 2026-12-22, so that panel, legend, text and table agree): black = top 5 by WT1 log2
    fold change alone (ranking A) that leave the top 5 with the atlas; orange = top 5 by WT1 enrichment + atlas context
    (ranking C); black ring = in both. The adjusted-P / fewest-other-baits version is kept as wt1_volcano().
 d  WT1 partner enrichment in the held-out neighbourhoods; blue = enriched (FDR < 0.05); right column = WT1 bait
    placement
 e  20 nearest atlas baits by partner overlap, transcription regulators (blue) first
 f  gene-gene network of the WT1 partners (Fused_Score >= 0.95; force-directed)
Before 2026-12-08: a = WT1 workflow (layered_panels.py), b-d = now c-e. The disease panels (former Fig. 6a-c) are Extended Data Fig. 10
(ed_disease.py). portal() (the former panel e) is kept but not drawn.
Output: Results/BaitInteractomes/figures/Fig6_wt1_portal.{pdf,png}, _source_data.xlsx, Fig6_wt1_portal_panels/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name

import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch, PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402

import layered_panels as lp  # noqa: E402

nm = lp.nm
PAGES = [  # (page, what it shows) - from Methods, Web portal (site/app.js pages)
    ("Search", "any gene, as bait or as\nbinding protein"),
    ("Gene as bait", "comparisons, binding proteins,\nscores, published support"),
    ("Gene as binding protein", "neighbourhood, confidence,\n10 nearest neighbours, annotations"),
    ("Proximity map", "interactive map of {map_proteins:,} proteins,\nfilter by confidence"),
    ("Network view", "bait–protein edges collapsed\nover comparisons"),
    ("Neighbourhoods", "20 components: top proteins,\nbaits, disease enrichments"),
    ("Studies", "{projects} projects: accession, PMID,\ntechnology, cell line"),
    ("Downloads", "binding pairs, comparisons,\npredictions, neighbourhoods"),
    ("ProxLabToolkit", "score a new experiment\n(installation and usage)"),
]


def portal(ax):
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.02, 1.0)
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.0, 0.84), 1.0, 0.14, boxstyle="round,pad=0.004,rounding_size=0.02",
                                fc="#dbe7f7", ec=nm.NAVY[3], lw=0.6))
    import sys as _s, os as _o; _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), ".."))
    from atlas_counts import atlas_counts
    A = atlas_counts()
    ax.text(0.5, 0.91, f"Human Proximity Atlas portal: {A['comparisons']} comparisons · {A['bait_genes']} bait genes · "
            f"{A['pairs']:,} bait–protein pairs · {A['map_proteins']:,} mapped proteins", ha="center", va="center", fontsize=5.6,
            color=nm.NAVY[3], fontweight="bold")
    w, h, gx, gy = 0.315, 0.22, 0.0275, 0.04
    for i, (pg, txt) in enumerate(PAGES):
        r, c = divmod(i, 3)
        x = c * (w + gx)
        y = 0.78 - (r + 1) * h - r * gy
        hl = pg in ("Gene as binding protein", "Proximity map", "ProxLabToolkit")
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.02",
                                    fc="white", ec=nm.NAVY[3] if hl else "#a3a29c", lw=0.6 if hl else 0.5))
        ax.text(x + 0.012, y + h - 0.045, pg, ha="left", va="top", fontsize=5.6, fontweight="bold",
                color=nm.NAVY[3] if hl else lp.INK)
        ax.text(x + 0.012, y + h - 0.105, txt.format(**A), ha="left", va="top", fontsize=5.0, color=lp.INK2, linespacing=1.2)
    return pd.DataFrame([(pg, txt.format(**A)) for pg, txt in PAGES], columns=["page", "content"])


STORY, OTHERC = "#0072B2", "#c9c7c1"
FS_TICK, FS_VAL, FS_HEAD = 5.2, 5.0, 5.2       # identical text sizes in panels b and c          # one colour for the story (transcription/chromatin), grey otherwise


def wt1_neighbourhoods(ax):
    """b: WT1 call enrichment in the 19 held-out neighbourhoods with a compartment prediction (former Supplementary
    Fig. 11d), the enriched ones (FDR < 0.05, fold > 1) in blue; right column = share of the WT1 bait profile placed in
    each neighbourhood. Denominators (wt1_query.py): tested proteins on the held-out map, outside the low-specificity
    component (2,040 of 2,253 tested; 314 of 340 calls), printed under the axis."""
    import supp14_wt1_query as sw
    wq = f"{lp.IN}/wt1_query"
    enr = pd.read_csv(f"{wq}/neighbourhood_enrichment.tsv", sep="\t")
    place = pd.read_csv(f"{wq}/bait_placement.tsv", sep="\t").set_index("neighbourhood").share
    e = enr.sort_values("fold").reset_index(drop=True)
    y = np.arange(len(e))
    lf = np.log2(e.fold.clip(lower=1 / 32))
    up = ((e.FDR < 0.05) & (e.fold > 1)).values
    cols = [STORY if u else OTHERC for u in up]
    ax.hlines(y, 0, lf, color=cols, lw=1.2)
    ax.scatter(lf, y, s=22, color=cols, lw=0, zorder=3)
    for yi, n, u in zip(y, e.neighbourhood, up):
        sh = place.get(n, 0)
        if sh >= 0.01:
            ax.text(1.05, yi, f"{sh:.0%}", transform=ax.get_yaxis_transform(), va="center", ha="center",
                    fontsize=FS_VAL, color=STORY, fontweight="bold")
    ax.text(1.05, len(e) - 0.4, "WT1\nbait", transform=ax.get_yaxis_transform(), ha="center", va="bottom",
            fontsize=FS_HEAD, color=lp.INK, fontweight="bold")
    ax.axvline(0, color=nm.GREY_D, lw=0.5)
    ax.set_xticks([-4, -2, 0])
    ax.set_yticks(y)
    ax.set_yticklabels([sw.SL.get(n, n) for n in e.neighbourhood], fontsize=FS_TICK)
    for t, u in zip(ax.get_yticklabels(), up):
        if u:
            t.set_color(STORY)
            t.set_fontweight("bold")
    ax.set_ylim(-0.7, len(e) - 0.3)
    n_call, n_test = int(enr.called.sum()), int(enr.tested.sum())
    ax.set_xlabel(f"WT1 calls vs tested\n(log2 fold; {n_call} of {n_test:,})")
    nm.clean(ax)
    return e.assign(enriched=up, wt1_bait_share=[place.get(n, 0) for n in e.neighbourhood],
                    calls_in_analysis=n_call, tested_in_analysis=n_test)


NEWC, ALLC = STORY, "#9fb7d3"
ATLC = "#D55E00"    # Fig. 6c: top partners by the atlas (specificity across baits)   # baits absent from the training projects (highlighted) / all held-out comparisons


def query_workflow(ax):
    """a: what the query does, and the two ways the figure evaluates it (hold-out benchmark b, WT1 example c-e)."""
    import sys as _s, os as _o; _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), ".."))
    from atlas_counts import atlas_counts
    A = atlas_counts()
    from matplotlib.patches import FancyArrowPatch
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.02, 1.0)
    ax.axis("off")

    def box(x, y, w, h, t, fc, ec, col=lp.INK, bold=False, fs=5.2):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.02", fc=fc, ec=ec,
                                    lw=0.6, clip_on=False))
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=fs, color=col, linespacing=1.2,
                fontweight="bold" if bold else "normal")

    def arr(p, q):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, lw=0.6, color=nm.GREY_D,
                                     shrinkA=0, shrinkB=0))
    box(0.00, 0.56, 0.27, 0.36, "New experiment\nresults table from any\npipeline, or a gene list", "#f1f0ec",
        "#a3a29c")
    box(0.36, 0.56, 0.26, 0.36, f"Atlas map\n20 neighbourhoods\n{A['map_baits']} bait genes", nm.NAVY[3], nm.NAVY[3],
        col="white", bold=True)
    box(0.71, 0.56, 0.29, 0.36, "Bait placement\nEnriched neighbourhoods\nMost similar atlas baits", "white",
        nm.NAVY[3])
    arr((0.272, 0.74), (0.357, 0.74))
    arr((0.622, 0.74), (0.707, 0.74))
    ax.text(0.49, 0.50, "runs in the web browser; data stay on the user's computer", ha="center", va="top",
            fontsize=4.8, color=lp.INK2, style="italic")
    box(0.00, 0.02, 0.48, 0.30, f"How accurate? Each of {A['projects']} projects held out,\nmap rebuilt without it (b)", "white",
        NEWC, col=NEWC, bold=True, fs=5.0)
    box(0.52, 0.02, 0.48, 0.30, "What does it return? WT1 miniTurbo\n(this study), map rebuilt without it (c–f)",
        "white", nm.NAVY[3], col=nm.NAVY[3], bold=True, fs=5.0)
    return pd.DataFrame({"step": ["input", "reference", "outputs", "evaluation", "example"],
                         "content": ["results table (any pipeline) or gene list", "atlas map, 20 neighbourhoods",
                                     "placement; enriched neighbourhoods; similar baits",
                                     f"{A['projects']} projects held out in turn (b)", "WT1 miniTurbo, map without WT1 (c-f)"]})


def query_benchmark(ax):
    """b: placement accuracy of held-out comparisons (ProxLabToolkit default calls), UniProt and HPA, all comparisons
    and those of baits absent from the training projects; chance = placements permuted across comparisons.
    Computed exactly as Supplementary Fig. (query benchmark) panel b (same seed and order, so the three shared values
    are identical), plus HPA for new baits."""
    import supp12_query_benchmark as sq
    sq.RNG = np.random.default_rng(3)
    per = pd.read_csv(f"{sq.IN}/per_query.tsv", sep="\t")
    g = per[per.input == sq.TK]
    rows = []
    for ref, col, new in (("UniProt", "uniprot", False), ("UniProt", "uniprot", True), ("HPA", "hpa", False),
                          ("HPA", "hpa", True)):
        x = g.dropna(subset=[f"correct_{col}"])
        sets = [set(s.split(";")) for s in x[f"bait_{col}"]]
        mask = ~x.known_bait.values if new else None
        v = x[f"correct_{col}"].astype(float).values
        v = v[mask] if new else v
        lo, hi = sq.boot_ci(v)
        rows.append((ref, "new baits" if new else "all", v.mean(), lo, hi, sq.chance(x.placement.values, sets, mask),
                     len(v)))
    d = pd.DataFrame(rows, columns=["reference", "comparisons", "accuracy", "ci_low", "ci_high", "chance", "n"])
    ypos = [0, 1, 2.7, 3.7]
    for y, r in zip(ypos, d.itertuples()):
        c = NEWC if r.comparisons == "new baits" else ALLC
        ax.barh(y, r.accuracy * 100, 0.72, color=c, lw=0, zorder=2)
        ax.plot([r.ci_low * 100, r.ci_high * 100], [y, y], color=lp.INK, lw=0.5, zorder=3)
        ax.plot([r.chance * 100] * 2, [y - 0.42, y + 0.42], color=lp.INK, lw=1.2, zorder=4)
        ax.text(r.ci_high * 100 + 2, y, f"{r.accuracy:.0%}", va="center", fontsize=FS_VAL + 0.4, fontweight="bold",
                color=c if r.comparisons == "new baits" else lp.INK)
        ax.text(r.chance * 100 - 1.5, y, f"{r.chance:.0%}", va="center", ha="right", fontsize=FS_VAL - 0.2,
                color="white" if r.comparisons == "new baits" else lp.INK)
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"All (n = {r.n})" if r.comparisons == "all" else f"New baits (n = {r.n})"
                        for r in d.itertuples()], fontsize=FS_TICK)
    for t, r in zip(ax.get_yticklabels(), d.itertuples()):
        if r.comparisons == "new baits":
            t.set_color(NEWC)
            t.set_fontweight("bold")
    for y, lab in ((-0.75, "vs UniProt"), (1.95, "vs HPA imaging")):
        ax.text(-0.02, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS_HEAD,
                fontweight="bold", color=lp.INK)
    ax.set_ylim(4.3, -1.2)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Held-out comparisons placed in the\nbait's annotated compartment (%)")
    ax.legend(handles=[Line2D([], [], color=lp.INK, lw=1.2, ls="", marker="|", ms=7, mew=1.2,
                              label="chance (placements permuted)")],
              loc="lower right", bbox_to_anchor=(1.0, 1.0), fontsize=FS_VAL, frameon=False, handletextpad=0.2,
              borderaxespad=0)
    nm.clean(ax)
    return d


TOPN = 20
EXCLUDE_BAITS = {"PAX3-FOXO1"}   # fusion oncoprotein bait: left out of the WT1 reference-bait comparisons (2026-12-14)


def wt1_volcano(ax, show_bait=True):   # not drawn since 2026-12-22 (genes differed from ST8 / Supp Fig. 15)
    """c (restored 2026-12-14 at the user's request): atlas WT1 comparison (NegKTSwt_vs_Mock, robust-correction
    ProxLabToolkit results), calls shaded; WT1 (bait) in grey (STATUS line); black = top 5 calls by adjusted P (WT1
    alone; ties by fold change), orange = top 5 high-confidence partners ranked by the atlas (fewest other atlas baits
    binding them; ties by fold change; n in brackets). wt1_volcano_ranked() = rank-based alternative."""
    w = pd.read_csv(f"{lp.IN}/wt1_query/wt1_comparison.tsv", sep="\t")
    y = -np.log10(w.FinaladjP_FisherCorrected.clip(lower=1e-12))
    ax.scatter(w.max_logFC[~w.called], y[~w.called], s=2, color="#e4e2dc", lw=0, rasterized=True)
    ax.scatter(w.max_logFC[w.called], y[w.called], s=3, color=ALLC, lw=0, rasterized=True)
    top = w[w.called].sort_values(["FinaladjP_FisherCorrected", "max_logFC"], ascending=[True, False]).head(5)
    ax.scatter(top.max_logFC, y[top.index], s=12, color=lp.INK, edgecolor="white", lw=0.5, zorder=5)
    POS = {"SMARCD2": (-2.0, 3.95), "ARID1B": (1.0, 4.25), "RBM14": (4.6, 4.45), "ZNF609": (7.3, 4.15),
           "EEA1": (10.2, 4.45)}                        # label positions (data units), leader lines to the points
    if show_bait:
        import re
        st = open(f"{lp.B}/../WT1Proximity/ProxLabToolkit/partial_mnar/NegKTSwt_vs_Mock/STATUS").readline()
        blfc, bp = map(float, re.search(r"WT1 max_logFC ([\d.]+), adjP ([\d.e-]+)", st).groups())
        ax.scatter([blfc], [-np.log10(bp)], s=22, color=nm.GREY_D, edgecolor="white", lw=0.5, zorder=6)
        ax.annotate("WT1", (blfc, -np.log10(bp)), (-5, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=FS_VAL, color=nm.GREY_F, fontweight="bold")
        POS = {**POS, "EEA1": (11.7, 3.08)}
        ax.set_xlim(right=12.6)
    for r in top.itertuples():
        tx, ty = POS.get(r.prey, (r.max_logFC, y[r.Index] + 0.3))
        ax.annotate(r.prey, (r.max_logFC, y[r.Index]), (tx, ty), ha="center", va="bottom", fontsize=FS_VAL,
                    color=lp.INK, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=lp.INK2, lw=0.4, shrinkA=0, shrinkB=2))
    nodes = pd.read_csv(f"{lp.IN}/wt1_query/network_nodes.tsv", sep="\t")   # high-confidence partners (Fused >= 0.95)
    atl = nodes.sort_values(["n_other_baits", "max_logFC"], ascending=[True, False]).head(5)   # most WT1-specific
    ai = w.index[w.prey.isin(atl.prey)]
    ax.scatter(w.max_logFC[ai], y[ai], s=12, color=ATLC, edgecolor="white", lw=0.5, zorder=5)
    for k, r in enumerate(w.loc[ai].assign(yy=y[ai]).sort_values("yy", ascending=False).itertuples()):
        nb = int(atl.set_index("prey").n_other_baits[r.prey])
        ax.annotate(f"{r.prey} ({nb})", (r.max_logFC, r.yy), (12.4, 2.8 - 0.3 * k), ha="right", va="center",
                    fontsize=FS_VAL, color=ATLC, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=ATLC, lw=0.4, shrinkA=0, shrinkB=2))
    hd = [Line2D([], [], marker="o", ls="", color=lp.INK, ms=3, label="top 5, WT1 alone"),
          Line2D([], [], marker="o", ls="", color=ATLC, ms=3, label="top 5, with atlas\n(n other baits)")]
    if show_bait:
        hd.append(Line2D([], [], marker="o", ls="", color=nm.GREY_D, ms=3, label="WT1 (bait)"))
    ax.legend(handles=hd, loc="upper left", bbox_to_anchor=(0.0, 0.74), fontsize=FS_VAL - 0.4, frameon=False,
              handletextpad=0.1, borderaxespad=0.2, labelspacing=0.3)
    ax.set_ylim(-0.15, 4.75)
    ax.set_yticks([0, 1, 2, 3])
    ax.axhline(-np.log10(0.05), color=nm.GREY_D, lw=0.5, ls="--")
    ax.axvline(0.25, color=nm.GREY_D, lw=0.5, ls="--")
    ax.set_xlabel("log2 fold change, WT1 vs mock")
    ax.set_ylabel("−log10 adjusted P")
    ax.text(0.0, 1.02, f"{int(w.called.sum())} calls of {len(w):,} proteins", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=FS_HEAD, color=lp.INK, fontweight="bold")
    nm.clean(ax)
    return w.assign(top5_by_adjP=w.prey.isin(top.prey), top5_by_atlas=w.prey.isin(atl.prey),
                    n_other_baits=w.prey.map(nodes.set_index("prey").n_other_baits))


def wt1_volcano_ranked(ax, show_bait=True):   # drawn as panel c since 2026-12-22
    """c: atlas WT1 comparison (NegKTSwt_vs_Mock, robust-correction ProxLabToolkit results), WT1 calls (adj. P <= 0.05,
    logFC > 0.25) shaded; WT1 (bait) in grey (STATUS line). Candidate ranks as Supplementary Fig. 12c,d
    (wt1_atlas_ranking.py, ranks among the 323 atlas-mappable calls): black = top 5 by WT1 enrichment alone
    (log2 fold change, rank_A) that leave the top 5 with atlas context; orange = top 5 by WT1 enrichment + atlas
    (rank_C), black ring = in both top 5s; labels = rank alone -> with atlas."""
    w = pd.read_csv(f"{lp.IN}/wt1_query/wt1_comparison.tsv", sep="\t")
    rk = pd.read_csv(f"{lp.IN}/wt1_query/ranking/P3_ranking_all_calls.tsv", sep="\t").set_index("prey")
    y = -np.log10(w.FinaladjP_FisherCorrected.clip(lower=1e-12))
    ax.scatter(w.max_logFC[~w.called], y[~w.called], s=2, color="#e4e2dc", lw=0, rasterized=True)
    ax.scatter(w.max_logFC[w.called], y[w.called], s=3, color=ALLC, lw=0, rasterized=True)
    ta, tc = set(rk.index[rk.rank_A <= 5]), set(rk.index[rk.rank_C <= 5])
    pt = w.set_index("prey").assign(yy=y.values)
    lab = lambda g: f"{g} {int(rk.rank_A[g])}→{int(rk.rank_C[g])}"   # noqa: E731
    if show_bait:
        import re
        st = open(f"{lp.B}/../WT1Proximity/ProxLabToolkit/partial_mnar/NegKTSwt_vs_Mock/STATUS").readline()
        blfc, bp = map(float, re.search(r"WT1 max_logFC ([\d.]+), adjP ([\d.e-]+)", st).groups())
        ax.scatter([blfc], [-np.log10(bp)], s=22, color=nm.GREY_D, edgecolor="white", lw=0.5, zorder=6)
        ax.annotate("WT1", (blfc, -np.log10(bp)), (0, 5), textcoords="offset points", ha="center",
                    va="bottom", fontsize=FS_VAL, color=nm.GREY_F, fontweight="bold")
    POS = {"ZNF609": (0.2, 3.95), "MAGI1": (2.8, 4.45), "EEA1": (9.9, 4.45)}   # dropped from the top 5 (data units)
    for g in sorted(ta - tc, key=lambda g: rk.rank_A[g]):
        ax.scatter(pt.max_logFC[g], pt.yy[g], s=12, color=lp.INK, edgecolor="white", lw=0.5, zorder=5)
        ax.annotate(lab(g), (pt.max_logFC[g], pt.yy[g]), POS.get(g, (pt.max_logFC[g], pt.yy[g] + 0.4)), ha="center",
                    va="bottom", fontsize=FS_VAL, color=lp.INK, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=lp.INK2, lw=0.4, shrinkA=0, shrinkB=2))
    NUMOFF = {"JUNB": (5, 0, "left", "center"), "NCOA3": (0, -5, "center", "top"), "EP300": (-3, 4, "right", "bottom"),
              "MAMLD1": (-5, 1, "right", "center"), "SSBP3": (-4, -4, "right", "top")}   # number offsets (points)
    key = []
    for g in sorted(tc, key=lambda g: rk.rank_C[g]):
        both = g in ta
        ax.scatter(pt.max_logFC[g], pt.yy[g], s=14, color=ATLC, edgecolor=lp.INK if both else "white",
                   lw=0.8 if both else 0.5, zorder=5)
        dx, dy, ha, va = NUMOFF.get(g, (4, 0, "left", "center"))
        ax.annotate(f"{int(rk.rank_C[g])}", (pt.max_logFC[g], pt.yy[g]), (dx, dy), textcoords="offset points",
                    ha=ha, va=va, fontsize=FS_VAL, color=ATLC, fontweight="bold", zorder=6,
                    bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.8))
        key.append(f"{int(rk.rank_C[g])}  {g}  {int(rk.rank_A[g])}→{int(rk.rank_C[g])}")
    ax.text(0.98, 0.03, "with atlas\n" + "\n".join(key), transform=ax.transAxes, ha="right", va="bottom",
            fontsize=FS_VAL, color=ATLC, fontweight="bold", linespacing=1.25)
    hd = [Line2D([], [], marker="o", ls="", color=lp.INK, ms=3, label="top 5, WT1 alone"),
          Line2D([], [], marker="o", ls="", color=ATLC, ms=3, label="top 5, with atlas"),
          Line2D([], [], marker="o", ls="", color=ATLC, mec=lp.INK, mew=0.8, ms=3, label="in both")]
    if show_bait:
        hd.append(Line2D([], [], marker="o", ls="", color=nm.GREY_D, ms=3, label="WT1 (bait)"))
    lg = ax.legend(handles=hd, loc="upper left", bbox_to_anchor=(0.0, 0.76), fontsize=FS_VAL - 0.4, frameon=False,
                   handletextpad=0.1, borderaxespad=0.2, labelspacing=0.3, title="rank: alone→atlas",
                   title_fontsize=FS_VAL - 0.4)
    lg._legend_box.align = "left"
    ax.set_xlim(right=12.6)
    ax.set_ylim(-0.15, 4.75)
    ax.set_yticks([0, 1, 2, 3])
    ax.axhline(-np.log10(0.05), color=nm.GREY_D, lw=0.5, ls="--")
    ax.axvline(0.25, color=nm.GREY_D, lw=0.5, ls="--")
    ax.set_xlabel("log2 fold change, WT1 vs mock")
    ax.set_ylabel("−log10 adjusted P")
    ax.text(0.0, 1.02, f"{int(w.called.sum())} calls of {len(w):,} proteins", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=FS_HEAD, color=lp.INK, fontweight="bold")
    nm.clean(ax)
    return w.assign(rank_wt1_alone=w.prey.map(rk.rank_A), rank_with_atlas=w.prey.map(rk.rank_C),
                    top5_wt1_alone=w.prey.isin(ta), top5_with_atlas=w.prey.isin(tc))


def wt1_nearest_tf(ax):
    """c: atlas baits whose partners overlap most with WT1's; TF share of the top 10 vs all baits."""
    near = pd.read_csv(f"{lp.IN}/wt1_query/nearest_baits.tsv", sep="\t")
    near = near[~near.bait.isin(EXCLUDE_BAITS)].reset_index(drop=True)
    near["tf"] = near.function_class.fillna("").str.contains("Transcription")
    nn = near.head(TOPN).sort_values(["tf", "overlap"], ascending=[False, False]).iloc[::-1]   # TFs on top
    y = np.arange(len(nn))
    ax.barh(y, nn.overlap, 0.62, color=[STORY if t else OTHERC for t in nn.tf], lw=0)
    for yi, r in zip(y, nn.itertuples()):
        ax.text(r.overlap + nn.overlap.max() * 0.02, yi, f"{r.shared}", va="center", fontsize=FS_VAL, color=lp.INK2)
    ax.set_yticks(y)
    ax.set_yticklabels(nn.bait, fontsize=FS_TICK)
    for t, is_tf in zip(ax.get_yticklabels(), nn.tf):
        if is_tf:
            t.set_color(STORY)
            t.set_fontweight("bold")
    ax.set_ylim(-0.7, len(nn) - 0.3)
    ax.set_xlim(0, nn.overlap.max() * 1.3)
    ax.set_xlabel("Partner overlap with WT1")
    k, f_all = int(near.head(TOPN).tf.sum()), near.tf.mean()
    ax.text(0.0, 1.02, f"{k}/{TOPN} transcription regulators (all baits: {f_all:.0%})" if os.environ.get("NMSTYLE") else
            f"{k} of {TOPN} are transcription regulators\n(vs {f_all:.0%} of all {len(near)} baits)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=FS_HEAD, color=lp.INK, fontweight="bold")
    nm.clean(ax)
    return near


FUNC = {"Transcription regulator": "#1f3a5f", "Chromatin regulator": "#8e6bbf", "Ubiquitin system": "#c51b7d",
        "RNA processing": "#35978f", "Receptor/signaling": "#a6761d", "Membrane trafficking": "#e7a9c8",
        "Other/unclassified": "#bdbcb6"}
COMP = {"Nucleus": "#0072B2", "Cytosol / RNA granules": "#E69F00", "Cytoskeleton / centrosome": "#DDCC77",
        "Golgi": "#882255", "Endosome / lysosome / vesicle": "#882255", "ER / nuclear envelope": "#009E73", "Mitochondrion": "#CC79A7",
        "Plasma membrane / junction": "#D55E00", "Nucleolus": "#56B4E9"}


def wt1_network(ax):
    """gene-gene network of the WT1 high-confidence partners (force-directed layout)."""
    import networkx as nx
    wq = f"{lp.IN}/wt1_query"
    nodes = pd.read_csv(f"{wq}/network_nodes.tsv", sep="\t")
    edges = pd.read_csv(f"{wq}/network_edges.tsv", sep="\t")
    fc = pd.read_csv(f"{lp.IN}/annotation/protein_function_classes.tsv", sep="\t").drop_duplicates("gene")
    nd = nodes.merge(fc[["gene", "function_class"]], left_on="prey", right_on="gene", how="left")
    nd["function_class"] = nd.function_class.fillna("Other/unclassified").where(
        nd.function_class.fillna("Other/unclassified").isin(FUNC), "Other/unclassified")
    nd["compartment"] = nd.compartment.fillna("Not assigned")
    nd = nd.set_index("prey")
    e = edges[edges.a.isin(nd.index) & edges.b.isin(nd.index)]
    co = e[e.cobinding >= 0.5]
    st = e[e.string.notna()]
    G = nx.Graph()
    G.add_edges_from((r.a, r.b, {"weight": 1.0 + r.cobinding}) for r in co.itertuples())
    G.add_edges_from((r.a, r.b, {"weight": 1.0}) for r in st.itertuples())
    linked = list(G.nodes)
    iso = sorted(set(nd.index) - set(linked), key=lambda g: (nd.loc[g, "function_class"], g))
    comps = sorted(nx.connected_components(G), key=lambda c: (-len(c), sorted(c)[0]))   # deterministic order
    main = G.subgraph(comps[0])
    pm = nx.kamada_kawai_layout(main, weight=None)
    P = np.array(list(pm.values()))
    P = (P - P.min(0)) / (P.max(0) - P.min(0))
    pos = {g: np.array([0.04 + 0.70 * x, 0.18 + 0.78 * y]) for g, (x, y) in zip(pm, P)}
    y0 = 0.92                                        # smaller groups stacked on the right
    for cset in comps[1:]:
        sub = nx.Graph()                                  # sorted node order: layout independent of set hashing
        sub.add_nodes_from(sorted(cset))
        sub.add_edges_from(G.subgraph(cset).edges())
        ps = nx.circular_layout(sub) if len(cset) > 2 else {g: np.array([i - 0.5, 0.0]) for i, g in enumerate(sorted(cset))}
        Q = np.array(list(ps.values()))
        span = max(np.ptp(Q[:, 0]), 1e-9)
        h = 0.10 if len(cset) > 2 else 0.0
        for g, (x, y) in ps.items():
            pos[g] = np.array([0.85 + 0.10 * (x - Q[:, 0].min()) / span, y0 - h / 2 + h * (y - Q[:, 1].min()) /
                               max(np.ptp(Q[:, 1]), 1e-9) if h else y0])
        y0 -= h + 0.12
    for i, g in enumerate(iso):                      # unlinked partners in a row below
        pos[g] = np.array([0.2 + 0.6 * i / max(len(iso) - 1, 1), 0.05])
    for r in st.itertuples():
        (x0, y0), (x1, y1) = pos[r.a], pos[r.b]
        ax.plot([x0, x1], [y0, y1], color="#b5b3ad", lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
    for r in co.itertuples():
        (x0, y0), (x1, y1) = pos[r.a], pos[r.b]
        ax.plot([x0, x1], [y0, y1], color=nm.NAVY[2], lw=0.4 + 1.8 * (r.cobinding - 0.5), alpha=0.75, zorder=2)
    for g, (x, y) in pos.items():
        r = nd.loc[g]
        size = 70 if r.n_other_baits <= 5 else 40 if r.n_other_baits <= 30 else 20
        ax.scatter(x, y, s=size, color=FUNC[r.function_class], edgecolor=COMP.get(r.compartment, "#999"),
                   lw=1.3, zorder=4)
        ax.text(x, y + 0.024, g + ("*" if r.known_partner else ""), ha="center", va="bottom", fontsize=5.0,
                color=lp.INK, zorder=5, fontweight="bold" if r.n_other_baits <= 5 else "normal",
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.75))
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.5, 0.0, "partners without a co-binding or STRING link", ha="center", va="top", fontsize=4.8,
                color=lp.INK2, transform=ax.transData)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.04, 1.02)
    ax.axis("off")
    hf = [Line2D([], [], marker="o", ls="", color=c, ms=4, label=f) for f, c in FUNC.items()
          if f in set(nd.function_class)]
    corder = [c for c in COMP if c in set(nd.compartment)]
    hc = [Line2D([], [], marker="o", ls="", mfc="white", mec=COMP[c], mew=1.6, ms=4.5, label=c) for c in corder]
    hs = [Line2D([], [], marker="o", ls="", color="#888", ms=s_, label=l)
          for s_, l in ((6.2, "≤ 5 other baits (bold)"), (4.8, "6–30 other baits"), (3.4, "> 30 other baits"))]
    hs += [Line2D([], [], color=nm.NAVY[2], lw=1.2, label="Co-bound in the atlas (cosine ≥ 0.5)"),
           Line2D([], [], color="#b5b3ad", lw=0.8, ls=(0, (2.5, 1.5)), label="STRING (combined score ≥ 700)"),
           Line2D([], [], ls="", label="* known WT1 interactor")]
    kw = dict(fontsize=5.0, frameon=False, handletextpad=0.3, borderaxespad=0, labelspacing=0.35)
    l1 = ax.legend(handles=hf, title="Function (fill)", title_fontsize=5.4, loc="upper left",
                   bbox_to_anchor=(1.0, 1.0), **kw)
    l1._legend_box.align = "left"
    ax.add_artist(l1)
    l2 = ax.legend(handles=hc, title="Compartment (ring; atlas)", title_fontsize=5.4, loc="upper left",
                   bbox_to_anchor=(1.0, 0.64), **kw)
    l2._legend_box.align = "left"
    ax.add_artist(l2)
    ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.0, 0.33), **kw)
    out = nd.drop(columns=["gene"]).assign(x=[pos[g][0] for g in nd.index], y=[pos[g][1] for g in nd.index],
                                           linked=[g in linked for g in nd.index])
    return out.reset_index()


def main():
    K = 0.95 if os.environ.get("NMSTYLE") else 1.0   # compact layout in the NMstyle pilot
    H = 232 * K
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, H * nm.MM))
    A = lambda x0, top, w, bot: fig.add_axes([x0, 1 - bot * K / H, w, (bot - top) * K / H])  # noqa: E731
    ax_a = A(0.03, 6, 0.50, 40)        # query workflow and the two evaluations
    ax_b = A(0.74, 10, 0.23, 40)       # hold-out benchmark (performance estimate)
    ax_c = A(0.065, 68, 0.20, 128)     # WT1: volcano (experiment alone)
    ax_d = A(0.465, 68, 0.17, 128)     # WT1: neighbourhood enrichment + bait placement (with the atlas)
    ax_e = A(0.82, 68, 0.15, 128)      # WT1: nearest atlas baits
    ax_f = A(0.03, 137, 0.74, 230)     # WT1: partner network
    yh = 1 - 57 * K / H                # header band: WT1 without (c) vs with the atlas (d-f)
    for x0, x1, txt, col in ((0.01, 0.30, "WT1 experiment alone: a list of calls", lp.INK2),
                             (0.33, 0.99, "With the atlas (WT1 held out): neighbourhoods, similar baits, partner network", STORY)):
        fig.add_artist(Line2D([x0, x1], [yh, yh], transform=fig.transFigure, color=col, lw=0.8))
        fig.text((x0 + x1) / 2, yh + 0.004, txt, ha="center", va="bottom", fontsize=5.6, fontweight="bold", color=col)
    src = {"a_query_workflow": query_workflow(ax_a), "b_holdout_placement": query_benchmark(ax_b),
           "c_wt1_volcano": wt1_volcano_ranked(ax_c), "d_wt1_neighbourhoods": wt1_neighbourhoods(ax_d),
           "e_wt1_nearest_baits": wt1_nearest_tf(ax_e), "f_wt1_network": wt1_network(ax_f)}
    for ax, ch, dx, dy in ((ax_a, "a", -0.02, 0.03), (ax_b, "b", -0.19, 0.05), (ax_c, "c", -0.05, 0.025),
                           (ax_d, "d", -0.17, 0.025), (ax_e, "e", -0.09, 0.025), (ax_f, "f", -0.01, 0.0)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/Fig6_wt1_portal.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f},
                   f"{lp.FIG}/Fig6_wt1_portal_panels", "Fig6")
    with pd.ExcelWriter(f"{lp.FIG}/Fig6_wt1_portal_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=False)
    print(f"{lp.FIG}/Fig6_wt1_portal.pdf")


if __name__ == "__main__":
    main()
