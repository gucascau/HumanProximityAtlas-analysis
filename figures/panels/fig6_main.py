#!/usr/bin/env python3
"""Main Fig. 6 - prospective and independent validation of the atlas and the proximity map.
Nature Methods style (figures/nm_style.py): 183 mm wide, Arial 5-7 pt, bold lowercase letters outside the
plots, no in-panel titles; compartment colours (Okabe-Ito) as in Fig. 5a. Restyled 2026-11-13 (old version:
scratchpad backup fig6_main_pre_nm.py).

 a  design of the temporal hold-out: a map rebuilt only from comparisons public before 2023 is tested on later
    comparisons (three tests).
 b  test 1 per comparison: fraction of proteins bound when their predicted compartment matches the later bait's
    compartment vs when it does not (all predictions; each point a test comparison).
 c  test 1 by type of prediction: Mantel-Haenszel odds ratio (95% bootstrap CI). Predictions that contradict UniProt
    do not replicate.
 d  test 2: baits never profiled before the cut-off, placed by the training map; correct (UniProt) per predicted
    compartment.
 e  HPA immunofluorescence (never used to build or name the map) by confidence tier, all proteins and proteins the
    Human Cell Map does not localize; dash = permuted baseline.
 f  STRING v12 combined score >= 400 by fused-score bin of the called pair, vs tested-not-called pairs.
 g  AlphaFold-Multimer triage: ipTM vs pDockQ for bait-partner pairs of six baits, coloured by partner class;
    pairs with ipTM >= 0.5 are direct-contact candidates.
Inputs: integrated/{temporal_holdout,hpa_concordance,string_comparison}/, StructureTriage/AF2multimer/af2_scores.tsv
Output: Results/BaitInteractomes/figures/Fig6_main.{pdf,png}, Fig6_panels/, Fig6_main_source_data.xlsx
Usage: python3 fig6_main.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch  # noqa: E402

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
AF = f"{B}/Results/StructureTriage/AF2multimer"
_spec = importlib.util.spec_from_file_location("nm_style", f"{_CODE}/figures/nm_style.py")
nm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nm)
INK, INK2, GREY, GREY_D = nm.INK, nm.INK2, nm.GREY, nm.GREY_D
DARK, MID, LIGHT, PALE = nm.NAVY[3], nm.NAVY[2], nm.NAVY[1], nm.NAVY[0]
ORANGE = "#D55E00"                                  # does not replicate / test set
CC = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
      "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
      "Nucleolus": "#56B4E9", "Golgi": "#882255", "Endosome / lysosome / vesicle": "#882255"}
SHORT = {"Mitochondrion": "Mitochondrion", "ER / nuclear envelope": "ER / NE", "Plasma membrane / junction": "PM / junction",
         "Cytoskeleton / centrosome": "Cytoskeleton", "Cytosol / RNA granules": "Cytosol / RNP", "Nucleus": "Nucleus",
         "Nucleolus": "Nucleolus", "Golgi": "Golgi / endolysosome", "Endosome / lysosome / vesicle": "Golgi / endolysosome"}


def box(ax, x, y, w, h, text, fc, ec, tc=INK, fs=5.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.005,rounding_size=0.015", fc=fc, ec=ec, lw=0.6))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=tc, linespacing=1.2)


def arrow(ax, p, q):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, color=INK2, lw=0.6))


def panel_a(ax, n_train_cmp, n_test_cmp, n_train_proj, n_test_proj, n_new):
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.annotate("", xy=(0.99, 0.9), xytext=(0.01, 0.9), arrowprops=dict(arrowstyle="-|>", color=GREY_D, lw=0.6))
    ax.plot([0.40, 0.40], [0.08, 0.95], color=INK2, lw=0.5, ls="--")
    ax.text(0.40, 0.965, "1 January 2023", ha="center", fontsize=5.5, color=INK)
    ax.text(0.20, 0.925, "2015–2022", ha="center", fontsize=5.2, color=INK2)
    ax.text(0.70, 0.925, "2023–2026", ha="center", fontsize=5.2, color=INK2)
    box(ax, 0.02, 0.55, 0.34, 0.27, f"Training atlas\n{n_train_cmp} comparisons\n{n_train_proj} public projects", PALE, DARK)
    box(ax, 0.02, 0.13, 0.34, 0.27, "Proximity map rebuilt\n(NMF, k = 20)\ncompartment per protein", DARK, DARK,
        tc="white")
    arrow(ax, (0.19, 0.55), (0.19, 0.40))
    box(ax, 0.45, 0.55, 0.53, 0.27, f"Test comparisons\n{n_test_cmp} comparisons, {n_test_proj} public projects\n"
        f"{n_new} baits never profiled before", "#fbe3d6", ORANGE)
    tests = ["Test 1\nLater baits bind\npredicted\nproteins?", "Test 2\nNew baits\nplaced?",
             "Test 3\nCo-bound proteins\nare map\nneighbours?"]
    for i, t in enumerate(tests):
        x = 0.45 + i * 0.18
        box(ax, x + 0.005, 0.08, 0.165, 0.34, t, "white", INK2, fs=5.0)
        arrow(ax, (x + 0.0875, 0.55), (x + 0.0875, 0.42))
    arrow(ax, (0.36, 0.265), (0.455, 0.265))
    ax.text(0.405, 0.29, "predict", ha="center", va="bottom", fontsize=5.0, color=INK2)


def main():
    th = f"{IN}/temporal_holdout"
    t1 = pd.read_csv(f"{th}/test1_colabelling.tsv", sep="\t").set_index("subset")
    t2 = pd.read_csv(f"{th}/test2_bait_placement.tsv", sep="\t").set_index("reference")
    t2d = pd.read_csv(f"{th}/test2_bait_placement_detail.tsv", sep="\t")
    per = pd.read_csv(f"{th}/per_comparison.tsv", sep="\t")
    dates = pd.read_csv(f"{th}/project_dates.tsv", sep="\t")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    hc = pd.read_csv(f"{IN}/hpa_concordance/by_confidence.tsv", sep="\t")
    sf = pd.read_csv(f"{IN}/string_comparison/support_by_fused_score.tsv", sep="\t")
    na = pd.read_csv(f"{IN}/string_comparison/neighbourhood_agreement.tsv", sep="\t").set_index("links")
    af = pd.read_csv(f"{AF}/af2_scores.tsv", sep="\t")
    af = af[af.iptm.notna()]

    pub = set(summ.PXD_ID) - {"WT1Proximity"}
    yr = dates[dates.dataset.isin(pub)].assign(year=pd.to_datetime(dates.announce_date, errors="coerce").dt.year)
    yr = yr.dropna(subset=["year"])
    head = open(f"{th}/summary.txt").readline()
    m = re.search(r"training map from (\d+) comparisons; test (\d+) comparisons.*\((\d+) baits never", head)
    n_train_cmp, n_test_cmp, n_new = (int(v) for v in m.groups())

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 185 * nm.MM))
    gs = fig.add_gridspec(3, 1, hspace=0.5, left=0.075, right=0.985, top=0.97, bottom=0.07,
                          height_ratios=[1, 1.05, 1])
    r1 = gs[0].subgridspec(1, 2, wspace=0.25, width_ratios=[1.75, 1])
    g2 = fig.add_gridspec(3, 2, hspace=0.5, left=0.215, right=0.985, top=0.97, bottom=0.07,
                          height_ratios=[1, 1.05, 1], wspace=0.42, width_ratios=[1.0, 1.0])   # room for c's labels
    r2 = [g2[1, 0], g2[1, 1]]
    r3 = gs[2].subgridspec(1, 3, wspace=0.45, width_ratios=[1, 0.85, 1.15])

    # a  design
    ax_a = fig.add_subplot(r1[0])
    panel_a(ax_a, n_train_cmp, n_test_cmp, int((yr.year < 2023).sum()), int((yr.year >= 2023).sum()), n_new)

    # b  per-comparison scatter
    ax_b = fig.add_subplot(r1[1])
    q = per.dropna(subset=["bound_if_matched", "bound_if_not_matched"])
    above = q.bound_if_matched > q.bound_if_not_matched
    ax_b.scatter(q.bound_if_not_matched[~above] * 100, q.bound_if_matched[~above] * 100, s=6, color=GREY, lw=0)
    ax_b.scatter(q.bound_if_not_matched[above] * 100, q.bound_if_matched[above] * 100, s=6, color=DARK, lw=0,
                 alpha=0.8)
    mx = np.nanpercentile(np.r_[q.bound_if_matched, q.bound_if_not_matched], 99) * 100 * 1.1
    ax_b.plot([0, mx], [0, mx], color=GREY_D, ls="--", lw=0.5)
    ax_b.set_xlim(0, mx)
    ax_b.set_ylim(0, max(mx, q.bound_if_matched.max() * 100 * 1.05))
    r = t1.loc["all predictions"]
    ax_b.text(0.97, 0.03, f"{above.mean():.0%} of {len(q)} above the diagonal\n"
              f"pooled {r.bound_if_matched:.1%} vs {r.bound_if_not_matched:.1%}", transform=ax_b.transAxes,
              va="bottom", ha="right", fontsize=5.2, color=INK2)
    ax_b.set_xlabel("Bound, compartment differs (%)")
    ax_b.set_ylabel("Bound, compartment matches (%)")
    nm.clean(ax_b)

    # c  forest by type of prediction
    ax_c = fig.add_subplot(r2[0])
    rows = [("all predictions", "All predictions"),
            ("High/Medium predictions", "High/medium confidence"),
            ("supported (UniProt or HCM), High/Medium", "   Supported by UniProt or HCM"),
            ("new predictions, High/Medium", "   New (not UniProt or HCM)"),
            ("new: no UniProt location, High/Medium", "      No UniProt location"),
            ("new: contradicts UniProt, High/Medium", "      Contradicts UniProt"),
            ("new baits only", "Baits never profiled before")]
    y = np.arange(len(rows))[::-1]
    hi_x = max(t1.loc[k].OR_hi for k, _ in rows)
    xr = np.ceil(hi_x * 2) / 2 + 0.1
    for yi, (k, lab) in zip(y, rows):
        rr = t1.loc[k]
        col = ORANGE if k in ("new: contradicts UniProt, High/Medium", "new predictions, High/Medium") else DARK
        ax_c.errorbar(rr.MH_odds_ratio, yi, xerr=[[rr.MH_odds_ratio - rr.OR_lo], [rr.OR_hi - rr.MH_odds_ratio]],
                      fmt="o", color=col, ms=3.2, lw=0.8, capsize=1.5)
        ax_c.text(xr + 0.32, yi, f"{rr.MH_odds_ratio:.2f}", va="center", ha="right", fontsize=5.2, color=INK)
        ax_c.text(xr + 0.62, yi, f"{int(rr.n_comparisons)}", va="center", ha="right", fontsize=5.2, color=INK2)
    ax_c.text(xr + 0.32, len(rows) - 0.3, "OR", ha="right", fontsize=5.2, color=INK, fontweight="bold")
    ax_c.text(xr + 0.62, len(rows) - 0.3, "n", ha="right", fontsize=5.2, color=INK, fontweight="bold")
    ax_c.axvline(1, color=GREY_D, lw=0.5, ls="--")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([lab for _, lab in rows], fontsize=5.5)
    ax_c.set_xlim(0.8, xr + 0.65)
    ax_c.set_ylim(-0.6, len(rows) - 0.1)
    ax_c.set_xticks(np.arange(1, xr, 0.5))
    ax_c.spines["bottom"].set_bounds(0.8, xr)
    ax_c.set_xlabel("Odds ratio, bound if compartment matches\n(Mantel–Haenszel, 95% CI)")
    nm.clean(ax_c)

    # d  new-bait placement by predicted compartment
    ax_d = fig.add_subplot(r2[1])
    dd = t2d[t2d.uniprot.notna()].copy()
    dd["hit"] = [p in str(u).split(";") for p, u in zip(dd.predicted, dd.uniprot)]
    order = [c for c in CC if c in set(dd.predicted)] + [c for c in sorted(set(dd.predicted)) if c not in CC]
    cnt = dd.groupby("predicted").hit.agg(["sum", "count"]).reindex(order)
    x = np.arange(len(order))
    cols = [CC.get(c, GREY) for c in order]
    ax_d.bar(x, cnt["sum"], 0.62, color=cols, lw=0)
    ax_d.bar(x, cnt["count"] - cnt["sum"], 0.62, bottom=cnt["sum"], color="white", edgecolor=cols, lw=0.6,
             hatch="//////")
    for xi, (c, rr) in zip(x, cnt.iterrows()):
        ax_d.text(xi, rr["count"] + cnt["count"].max() * 0.015, f"{int(rr['sum'])}/{int(rr['count'])}", ha="center",
                  va="bottom", fontsize=5.0, color=INK2)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels([SHORT.get(c, c) for c in order], fontsize=5.5, rotation=35, ha="right",
                         rotation_mode="anchor")
    ax_d.set_ylabel("New-bait comparisons")
    ax_d.set_ylim(0, cnt["count"].max() * 1.5)
    u, h = t2.loc["UniProt"], t2.loc["HPA imaging"]
    ax_d.text(0.02, 0.98, f"Correct vs UniProt {u.accuracy:.0%} (permuted {u.permuted_baseline:.0%})\n"
              f"Correct vs HPA {h.accuracy:.0%} (permuted {h.permuted_baseline:.0%})\n"
              f"{int(u.n_baits)} baits; P = {u.P_perm:.3f}", transform=ax_d.transAxes, ha="left", va="top",
              fontsize=5.2, color=INK2)
    ax_d.legend(handles=[Patch(fc=GREY_D, lw=0, label="In UniProt"),
                         Patch(fc="white", ec=GREY_D, hatch="//////", lw=0.6, label="Not in UniProt")],
                loc="upper right", fontsize=5.2, frameon=False, handlelength=1.0, borderaxespad=0.1)
    nm.clean(ax_d)

    # e  HPA by tier
    ax_e = fig.add_subplot(r3[0])
    rel = "Enhanced/Supported/Approved"
    groups = [("all", "All proteins", DARK), ("not in HCM", "Not in Human Cell Map", MID)]
    tiers = ["High", "Medium", "Low"]
    hsrc = []
    for j, (g, lab, col) in enumerate(groups):
        de = hc[(hc.hpa_reliability == rel) & (hc.group == g)].set_index("confidence").reindex(tiers)
        hsrc.append(de.reset_index().assign(group=g))
        xx = np.arange(3) + (j - 0.5) * 0.3
        mk = "o" if j == 0 else "s"
        ax_e.errorbar(xx, de.agreement * 100, yerr=[(de.agreement - de.lo) * 100, (de.hi - de.agreement) * 100],
                      fmt=mk, color=col, ms=3.2, lw=0.8, capsize=1.5, label=lab)
        ax_e.plot(xx, de.baseline * 100, "_", ms=7, mew=1.0, color=INK)
        for xi, rr in zip(xx, de.itertuples()):
            ax_e.text(xi, rr.hi * 100 + 2.5, f"{int(rr.n):,}", ha="center", fontsize=4.8, color=INK2)
    ax_e.set_xticks(range(3))
    ax_e.set_xticklabels(tiers)
    ax_e.set_xlim(-0.5, 2.5)
    ax_e.set_ylim(0, 100)
    ax_e.set_xlabel("Confidence tier")
    ax_e.set_ylabel("Agrees with HPA imaging (%)")
    hh, ll = ax_e.get_legend_handles_labels()
    hh.append(Line2D([], [], marker="_", ls="", color=INK, ms=7, mew=1.0))
    ll.append("Permuted baseline")
    ax_e.legend(hh, ll, loc="upper right", fontsize=5.0, frameon=False, handlelength=1.0, borderaxespad=0.1)
    nm.clean(ax_e)

    # f  STRING by fused score
    ax_f = fig.add_subplot(r3[1])
    labs = ["Not\ncalled", "< 0.5", "0.5–\n0.8", "0.8–\n0.95", "≥ 0.95"]
    s = sf.set_index("fs").reindex(["tested, not called", "<0.5", "0.5–0.8", "0.8–0.95", "≥0.95"])
    x = np.arange(len(s))
    ax_f.bar(x, s.combined_pct, 0.62, color=[GREY, LIGHT, MID, MID, DARK], lw=0)
    for xi, v in zip(x, s.combined_pct):
        ax_f.text(xi, v + s.combined_pct.max() * 0.02, f"{v:.1f}", ha="center", va="bottom", fontsize=5.0, color=INK2)
    ax_f.set_xticks(x)
    ax_f.set_xticklabels(labs, fontsize=5.5)
    ax_f.set_ylim(0, s.combined_pct.max() * 1.35)
    ax_f.set_ylabel("Pairs in STRING, combined score ≥ 400 (%)")
    ax_f.set_xlabel("Fused score of the called pair")
    nr = na.iloc[0]
    ax_f.text(0.03, 0.98, f"Links within a neighbourhood:\n{nr.fold:.1f}× permuted", transform=ax_f.transAxes,
              va="top", fontsize=5.2, color=INK2)
    nm.clean(ax_f)

    # g  AlphaFold triage
    ax_g = fig.add_subplot(r3[2])
    cls = [("context-specific", "Context-specific", LIGHT), ("recurrent", "Recurrent", MID), ("core", "Core", DARK)]
    for c, lab, col in cls:
        dg = af[af.cls == c]
        ax_g.scatter(dg.pdockq, dg.iptm, s=5, color=col, lw=0.25, edgecolor="white",
                     label=f"{lab} ({(dg.iptm >= 0.5).mean():.0%} of {len(dg)})")
    ax_g.axhline(0.5, color=GREY_D, ls="--", lw=0.5)
    lab_pairs = {("VHL", "ELOC"): (0.66, 0.97, "center"), ("TPMT", "FSCN1"): (0.47, 1.02, "center"),
                 ("TERF2IP", "PPP1CC"): (0.25, 0.97, "center"), ("EXD2", "NDUFA2"): (0.06, 0.89, "left"),
                 ("EXD2", "IARS2"): (0.45, 0.68, "left")}
    for (bt, pr), (tx, ty, ha) in lab_pairs.items():
        rr = af[(af.bait == bt) & (af.prey == pr)]
        if len(rr):
            rr = rr.iloc[0]
            ax_g.annotate(f"{bt}–{pr}", (rr.pdockq, rr.iptm), (tx, ty), fontsize=5.0, color=INK, ha=ha, va="center",
                          arrowprops=dict(arrowstyle="-", color=GREY_D, lw=0.4, shrinkA=1, shrinkB=1.5))
    ax_g.set_xlim(0, 0.75)
    ax_g.set_ylim(0, 1.06)
    ax_g.set_xlabel("pDockQ")
    ax_g.set_ylabel("AlphaFold-Multimer ipTM")
    ax_g.legend(fontsize=5.0, loc="lower right", handletextpad=0.1, markerscale=1.4, borderpad=0.3,
                title="Partner class (ipTM ≥ 0.5)", title_fontsize=5.0, frameon=True, framealpha=0.92,
                edgecolor="none", facecolor="white")
    nm.clean(ax_g)

    for ax, ch, dx in ((ax_a, "a", -0.012), (ax_b, "b", -0.06), (ax_c, "c", -0.2), (ax_d, "d", -0.06),
                       (ax_e, "e", -0.06), (ax_f, "f", -0.06), (ax_g, "g", -0.06)):
        nm.letter(fig, ax, ch, dx=dx, dy=0.012)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/Fig6_main.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f, "g": ax_g},
                   f"{FIG}/Fig6_panels", "Fig6")
    with pd.ExcelWriter(f"{FIG}/Fig6_main_source_data.xlsx") as xw:
        yr.to_excel(xw, sheet_name="a_projects", index=False)
        q.to_excel(xw, sheet_name="b_per_comparison", index=False)
        t1.to_excel(xw, sheet_name="c_colabelling")
        dd.to_excel(xw, sheet_name="d_new_bait_placement", index=False)
        pd.concat(hsrc).to_excel(xw, sheet_name="e_hpa", index=False)
        sf.to_excel(xw, sheet_name="f_string_by_fused_score", index=False)
        af[["bait", "prey", "cls", "iptm", "pdockq", "any_support"]].to_excel(xw, sheet_name="g_alphafold",
                                                                              index=False)
    print(dict(b_frac_above=round(float(above.mean()), 3), b_n=len(q), d=cnt.to_dict(),
               g_n=len(af), g_hits=int((af.iptm >= 0.5).sum())))


if __name__ == "__main__":
    import sys
    if "--force" not in sys.argv:
        sys.exit("Fig. 6 was re-composed (2026-11-14): hold-out panels -> fig5_map_validation.py; HPA/STRING/AlphaFold in SuppFig_validation. Use --force to draw the old figure.")
    main()
