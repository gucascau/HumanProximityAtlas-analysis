#!/usr/bin/env python3
"""Main Fig. 7 - querying new proximity data against the atlas: WT1 (-KTS isoform).
Nature Methods style (figures/nm_style.py): 183 mm wide, Arial 5-7 pt, bold lowercase letters outside the
plots, no in-panel titles. Restyled 2026-11-13 (old version: scratchpad backup fig7_wt1_pre_nm.py); neighbourhood
colours are no longer hard-coded by name: the neighbourhoods significantly enriched for WT1 partners (FDR < 0.05,
fold > 1) get the highlight colours in order of enrichment, all others grey.

Only the atlas WT1 comparison is used (induced WT1 -KTS vs mock; wt1_query.py), treated as a new bait: the proximity
map is rebuilt without it and WT1 is interpreted against that held-out map and the other atlas baits.
 a  query workflow
 b  enrichment of WT1 partners by held-out-map neighbourhood (vs all proteins tested in the WT1 comparison; Fisher,
    BH); known WT1 interactors called vs other proteins
 c  placement of the WT1 bait: its binding profile projected onto the held-out map's protein weights (NNLS),
    share per neighbourhood
 d  nearest atlas baits by partner overlap (Otsuka-Ochiai); transcription regulators dark
 e  WT1 partner network (fused score >= 0.95): edges = atlas co-binding (cosine of the partners' binding profiles over
    the other baits >= 0.5); node colour = held-out neighbourhood; size = atlas specificity (number of other baits
    binding the partner); dark ring = known WT1 interactor (non-proximity evidence)
Inputs: Results/BaitInteractomes/integrated/wt1_query/
Output: Results/BaitInteractomes/figures/Fig7_main.{pdf,png}, Fig7_panels/, Fig7_main_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402

import fig6_main as f6  # noqa: E402

nm = f6.nm
IN, FIG = f6.IN, f6.FIG
INK, INK2, GREY, GREY_D, DARK, MID, LIGHT, PALE = (f6.INK, f6.INK2, f6.GREY, f6.GREY_D, f6.DARK, f6.MID, f6.LIGHT,
                                                   f6.PALE)
box, arrow = f6.box, f6.arrow
HIGHLIGHT = [DARK, "#0072B2", "#56B4E9", "#9db3cc", "#882255", "#009E73"]     # enriched neighbourhoods, in order
OTHER = "#c9c7bf"
# short names for the axes (fallback: full name)
SL = {"Chromatin / transcriptional co-regulators": "Chromatin / co-regulators",
      "Nucleoplasm / proteasome (TF baits)": "Nucleoplasm (TF baits)",
      "Nucleoplasm / chromatin modifiers": "Nucleoplasm / chromatin modifiers",
      "hnRNP / mRNA processing": "hnRNP / mRNA processing",
      "Mito. outer membrane": "Mito. outer memb.", "Mito. inner membrane / IMS": "Mito. inner memb.", "Mito. matrix / mitoribosome": "Mito. matrix",
      "Nucleoplasm / DNA damage (PARP baits)": "DNA damage (PARP)", "Nucleolus / ribosome biogenesis": "Nucleolus",
      "Stress granule / P-body": "Stress granule / P-body", "Cytosol (signalling, actin)": "Cytosol (signalling)",
      "Centrosome / cilium / cytoskeleton": "Centrosome / cilium", "Cytosolic ribosome / mRNA turnover":
      "Ribosome / mRNA turnover", "Endolysosome / Golgi / vesicles": "Endolysosome / Golgi",
      "Plasma membrane / Rho GTPases": "PM / Rho GTPases", "Plasma membrane / cell junctions": "PM / junctions",
      "ER membrane / nuclear envelope": "ER membrane / NE",
      "Membrane-associated, low specificity (channel baits)": "Membrane-assoc., low specificity"}


def short(n):
    return SL.get(n, n)


def nb_colours(enr):
    sig = enr[(enr.FDR < 0.05) & (enr.fold > 1)].sort_values("fold", ascending=False).neighbourhood.tolist()
    return {n: HIGHLIGHT[i] for i, n in enumerate(sig[:len(HIGHLIGHT)])}


def panel_a(ax, ntest, ncall, nbaits, outputs="Neighbourhoods (b)\nBait placement (c)\nNearest baits (d)\nPartner network (e)"):
    ax.axis("off")
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(0, 1)
    box(ax, 0.0, 0.2, 0.17, 0.6, "WT1 miniTurbo\ninduced vs mock\n(this study)", "#f1f0ec", GREY_D)
    box(ax, 0.22, 0.2, 0.17, 0.6, f"ProxLabToolkit\n{ncall} of {ntest:,} proteins\ncalled", PALE, DARK)
    box(ax, 0.47, 0.55, 0.25, 0.38, "Proximity map rebuilt\nwithout WT1 (held out)", DARK, DARK, tc="white")
    box(ax, 0.47, 0.07, 0.25, 0.38, f"{nbaits} other atlas baits\n+ STRING, BioGRID, IntAct", PALE, DARK)
    box(ax, 0.78, 0.05, 0.22, 0.9, outputs,
        "white", INK2)
    arrow(ax, (0.17, 0.5), (0.22, 0.5))
    arrow(ax, (0.39, 0.55), (0.47, 0.72))
    arrow(ax, (0.39, 0.45), (0.47, 0.27))
    arrow(ax, (0.72, 0.72), (0.78, 0.6))
    arrow(ax, (0.72, 0.27), (0.78, 0.4))


def main(network_only=False):
    wq = f"{IN}/wt1_query"
    enr = pd.read_csv(f"{wq}/neighbourhood_enrichment.tsv", sep="\t")
    near = pd.read_csv(f"{wq}/nearest_baits.tsv", sep="\t")
    nodes = pd.read_csv(f"{wq}/network_nodes.tsv", sep="\t")
    edges = pd.read_csv(f"{wq}/network_edges.tsv", sep="\t")
    place = pd.read_csv(f"{wq}/bait_placement.tsv", sep="\t")
    wsum = open(f"{wq}/summary.txt").read()
    kt, kc, fk, fo = re.search(r"'known_tested': (\d+), 'known_called': (\d+), 'frac_called_known': ([\d.]+), "
                               r"'frac_called_other': ([\d.]+)", wsum).groups()
    ntest, ncall = (int(x) for x in re.search(r"WT1 -KTS: (\d+) tested, (\d+) called", wsum).groups())
    NB = nb_colours(enr)
    col = lambda n: NB.get(n, OTHER)  # noqa: E731

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 185 * nm.MM))
    gs = fig.add_gridspec(3, 1, hspace=0.32, left=0.04, right=0.985, top=0.975, bottom=0.085,
                          height_ratios=[0.3, 1, 1.85])
    g2 = fig.add_gridspec(3, 3, hspace=0.32, left=0.2, right=0.985, top=0.975, bottom=0.085,
                          height_ratios=[0.3, 1, 1.85], wspace=0.95, width_ratios=[1.1, 0.8, 0.7])
    ax_a = fig.add_subplot(gs[0])
    panel_a(ax_a, ntest, ncall, near.bait.nunique())
    r2 = [g2[1, 0], g2[1, 1], g2[1, 2]]

    # b enrichment
    ax_b = fig.add_subplot(r2[0])
    e = pd.concat([enr.head(6), enr.tail(3)]).drop_duplicates("neighbourhood")
    e = e.assign(fold=e.fold.clip(lower=1 / 16))      # 0 called: drawn at the floor, labelled 0x
    y = np.arange(len(e))[::-1]
    ax_b.barh(y, np.log2(e.fold), 0.62, color=[col(n) for n in e.neighbourhood], lw=0)
    for yi, r in zip(y, e.itertuples()):
        star = "***" if r.FDR < 0.001 else "**" if r.FDR < 0.01 else "*" if r.FDR < 0.05 else ""
        xx = np.log2(r.fold)
        ax_b.text(xx + (0.1 if xx >= 0 else -0.1), yi, f"{0 if r.fold <= 1 / 16 else r.fold:.1f}× {star}", va="center",
                  ha="left" if xx >= 0 else "right", fontsize=5.0, color=INK2)
    ax_b.axvline(0, color=GREY_D, lw=0.5)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([short(n) for n in e.neighbourhood], fontsize=5.5)
    lo = min(np.log2(e.fold).min() - 1.6, -1)
    ax_b.set_xlim(lo, max(np.log2(e.fold).max() + 1.6, 1))
    ax_b.set_xlabel("WT1 partners vs tested proteins (log2 fold)")
    ax_b.text(0.02, 0.99, f"Known WT1 interactors:\n{kc} of {kt} tested called\n({float(fk):.0%} vs {float(fo):.0%} "
              f"of others)", transform=ax_b.transAxes, fontsize=5.0, color=INK2, va="top")
    nm.clean(ax_b)

    # c bait placement
    ax_c = fig.add_subplot(r2[1])
    p = place.head(5).iloc[::-1]
    ax_c.barh(np.arange(len(p)), p.share * 100, 0.62, color=[col(n) for n in p.neighbourhood], lw=0)
    for yi, v in enumerate(p.share):
        ax_c.text(v * 100 + 1.5, yi, f"{v:.0%}", va="center", fontsize=5.0, color=INK2)
    ax_c.set_yticks(np.arange(len(p)))
    ax_c.set_yticklabels([short(n) for n in p.neighbourhood], fontsize=5.5)
    ax_c.set_xlim(0, max(75, p.share.max() * 100 * 1.25))
    ax_c.set_xlabel("Share of WT1 bait profile (%)")
    nm.clean(ax_c)

    # d nearest baits
    ax_d = fig.add_subplot(r2[2])
    nn = near.head(10).iloc[::-1]
    tf = nn.function_class.fillna("").str.contains("Transcription") | nn.bait.str.contains("FOXO1")
    ax_d.barh(np.arange(len(nn)), nn.overlap, 0.62, color=[DARK if t else GREY for t in tf], lw=0)
    ax_d.set_yticks(np.arange(len(nn)))
    ax_d.set_yticklabels(nn.bait, fontsize=5.5)
    for yi, r in enumerate(nn.itertuples()):
        ax_d.text(r.overlap + nn.overlap.max() * 0.02, yi, f"{r.shared}", va="center", fontsize=5.0, color=INK2)
    ax_d.set_xlim(0, nn.overlap.max() * 1.3)
    ax_d.set_xlabel("Partner overlap with WT1")
    ax_d.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=DARK, label="Transcription regulator"),
                         plt.Rectangle((0, 0), 1, 1, color=GREY, label="Other bait")],
                **{**nm.KEY, "ncol": 1, "fontsize": 5.0})
    nm.clean(ax_d)

    # e network
    ax_e = fig.add_subplot(gs[2])
    ax_e.axis("off")
    co = edges[(edges.cobinding >= 0.5) & edges.a.isin(nodes.prey) & edges.b.isin(nodes.prey)]
    stg = edges[edges.string.notna() & (edges.cobinding < 0.5) & edges.a.isin(nodes.prey) & edges.b.isin(nodes.prey)]
    grp_order = list(NB) + ["other"]
    nd = nodes.copy()
    nd["grp"] = [g if g in NB else "other" for g in nd.neighbourhood]
    nd["gi"] = nd.grp.map({g: k for k, g in enumerate(grp_order)})
    nd = nd.sort_values(["gi", "n_other_baits", "prey"]).reset_index(drop=True)
    gap = 0.9
    slots, cur, last = [], 0.0, None
    for g in nd.grp:
        if last is not None and g != last:
            cur += gap
        slots.append(cur)
        cur += 1
        last = g
    total = cur + gap
    RX, RY = 1.9, 1.08
    ang = {g_: np.pi / 2 - 2 * np.pi * sl / total for g_, sl in zip(nd.prey, slots)}
    pos = {g_: np.array([RX * np.cos(a_), RY * np.sin(a_)]) for g_, a_ in ang.items()}
    lfc = nd.set_index("prey").max_logFC

    def chord(p0, p1, **kw):
        c = (p0 + p1) / 2 * 0.55
        ax_e.add_patch(PathPatch(Path([p0, c, p1], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none", **kw))
    lo_, hi_ = lfc.min(), lfc.max()
    for g_, (px, py) in pos.items():
        ax_e.plot([0, px * 0.95], [0, py * 0.95], color="#e4e2dc",
                  lw=0.25 + 1.3 * (lfc[g_] - lo_) / max(hi_ - lo_, 1e-9), zorder=1)
    for r in co.itertuples():
        chord(pos[r.a], pos[r.b], ec=MID, lw=0.4 + 1.6 * (r.cobinding - 0.5), alpha=0.8, zorder=2)
    ax_e.scatter(0, 0, s=650, color=INK, zorder=5)
    ax_e.text(0, 0, "WT1", ha="center", va="center", fontsize=7, color="white", fontweight="bold", zorder=6)
    ndi = nd.set_index("prey")
    for g_, (px, py) in pos.items():
        r = ndi.loc[g_]
        size = 60 if r.n_other_baits <= 5 else 30 if r.n_other_baits <= 30 else 12
        ax_e.scatter(px, py, s=size, color=col(r.neighbourhood), edgecolor=INK if r.known_partner else "white",
                     lw=1.0 if r.known_partner else 0.4, zorder=4)
        a_ = ang[g_]
        lx, ly = (RX + 0.1) * np.cos(a_), (RY + 0.07) * np.sin(a_)
        ca = np.cos(a_)
        ax_e.text(lx, ly, g_, ha="left" if ca > 0.15 else "right" if ca < -0.15 else "center",
                  va="center" if abs(ca) > 0.15 else ("bottom" if np.sin(a_) > 0 else "top"), fontsize=5.0,
                  color=INK, fontweight="bold" if r.n_other_baits <= 5 else "normal", zorder=5)
    ax_e.set_xlim(-RX - 0.55, RX + 0.55)
    ax_e.set_ylim(-RY - 0.18, RY + 0.18)
    ax_e.set_aspect("equal")
    hand = [Line2D([], [], marker="o", ls="", color=c, ms=4, label=short(n)) for n, c in NB.items()]
    hand += [Line2D([], [], marker="o", ls="", color=OTHER, ms=4, label="Other neighbourhood")]
    hand += [Line2D([], [], marker="o", ls="", color="#888", ms=s_, label=l)
             for s_, l in ((5.5, "≤ 5 other baits (bold label)"), (4.0, "6–30 other baits"), (2.6, "> 30 other baits"))]
    if nodes.known_partner.any():
        hand.append(Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=4, mew=1.0,
                           label="Known WT1 interactor"))
    hand += [Line2D([], [], color="#d8d6cf", lw=1.2, label="WT1 → partner (width: log2 FC)"),
             Line2D([], [], color=MID, lw=1.2, label="Co-bound in the atlas (cosine ≥ 0.5)")]
    ax_e.legend(handles=hand, fontsize=5.0, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.0), ncol=4,
                handletextpad=0.3, columnspacing=1.2)

    if network_only:                       # Supplementary Fig. 11 (layer order, 2026-11-14): the network alone
        for ax in (ax_a, ax_b, ax_c, ax_d):
            fig.delaxes(ax)
        fig.set_size_inches(183 * nm.MM, 135 * nm.MM)
        ax_e.set_position([0.02, 0.1, 0.96, 0.88])
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/SuppFig_wt1_network.{ext}", dpi=300)
        with pd.ExcelWriter(f"{FIG}/SuppFig_wt1_network_source_data.xlsx") as xw:
            nodes.to_excel(xw, sheet_name="nodes", index=False)
            edges.to_excel(xw, sheet_name="edges", index=False)
        print("written SuppFig_wt1_network", dict(partners=len(nodes), cobinding=len(co)))
        return
    for ax, ch, dx in ((ax_a, "a", -0.03), (ax_b, "b", -0.165), (ax_c, "c", -0.17), (ax_d, "d", -0.09),
                       (ax_e, "e", -0.03)):
        nm.letter(fig, ax, ch, dx=dx, dy=0.008)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/Fig7_main.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e}, f"{FIG}/Fig7_panels", "Fig7")
    with pd.ExcelWriter(f"{FIG}/Fig7_main_source_data.xlsx") as xw:
        enr.to_excel(xw, sheet_name="b_neighbourhoods", index=False)
        place.to_excel(xw, sheet_name="c_bait_placement", index=False)
        near.to_excel(xw, sheet_name="d_nearest_baits", index=False)
        nodes.to_excel(xw, sheet_name="e_nodes", index=False)
        edges.to_excel(xw, sheet_name="e_edges", index=False)
    print("written Fig7_main", dict(partners=len(nodes), cobinding=len(co), string=len(stg), highlighted=list(NB)))


if __name__ == "__main__":
    import sys
    if "network" in sys.argv:
        main(network_only=True)
    elif "--force" in sys.argv:
        main()
    else:
        sys.exit("Fig. 7 was split (2026-11-14): panels a-d -> Fig. 6d-g (fig6_applications.py), network -> "
                 "Supplementary Fig. 11 (python3 fig7_wt1.py network). Use --force to draw the old Fig. 7.")
