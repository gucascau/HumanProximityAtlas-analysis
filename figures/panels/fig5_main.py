#!/usr/bin/env python3
"""Main Figure 5 - a proximity map localizes 7,023 proteins and places disease genes in neighbourhoods.

Proximity map
 a  t-SNE of the 7,023 mapped proteins (cosine of bait profiles), coloured by predicted compartment; numbers = the 20
    NMF neighbourhoods (named below the map).
 b  Agreement with independent references (UniProt cross-fitted, HPA imaging, HPA Enhanced/Supported, Human Cell
    Map) by confidence tier, vs permuted predictions.
 c  Coverage: mapped proteins, High/Medium confidence, and among those the ones absent from the Human Cell Map,
    without a UniProt location, poorly characterised, or placeable only by combining projects.
Disease
 d  Disease genes concentrate in specific neighbourhoods: strongest enrichment per Mendelian disease group and cancer
    gene set (odds ratio adjusted for the number of baits binding / quantifying each protein and annotation score;
    BH <= 0.05 for both the plain and adjusted test).
 e  Map neighbours predict disease genes: ROC AUC for recovering each Mendelian disease group from a protein's 25
    nearest map neighbours (leave-one-out), with the 95th percentile of matched random gene sets.
 f  Novel candidates (no shared CORUM complex with known genes of the disease), top-ranked for two diseases, with
    their closest known disease genes on the map; * = ClinVar pathogenic variant for the same disease.
Input: Results/BaitInteractomes/integrated/proximity_map/..., integrated/disease/...
Output: Results/BaitInteractomes/figures/Fig5_main.{pdf,png} + Fig5_main_source_data.xlsx
Usage: python3 fig5_main.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("fg", f"{HERE}/plot_fig_proximity_map.py")
fg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fg)
B = _HPA_ROOT + "/Results/BaitInteractomes"
_spec = importlib.util.spec_from_file_location("nm_style", f"{HERE}/../nm_style.py")
nm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nm)
# predicted compartments: Okabe-Ito, as in the Hein 2025 figures
CCOL = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
        "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
        "Nucleolus": "#56B4E9", "Golgi / endolysosome": "#882255", "No prediction": "#d3d1c7"}
PM, DIS, FIG = f"{B}/integrated/proximity_map", f"{B}/integrated/disease", f"{B}/figures"
INK, INK2 = nm.INK, nm.INK2
DARK, MID, LIGHT, GREY = nm.NAVY[3], nm.NAVY[2], nm.NAVY[1], nm.GREY
CAND = ["Ciliopathy", "Mitochondrial disease"]
DZ = {"Bone marrow failure / ribosomopathy": "Ribosomopathy / BMF", "Congenital disorder of glycosylation": "Glycosylation disorder (CDG)",
      "Charcot-Marie-Tooth / neuropathy": "CMT / neuropathy", "ALS / frontotemporal dementia": "ALS / FTD",
      "Intellectual disability (NDD)": "Intellectual disability"}


def short_unit(u):
    return u.split(" ", 1)[1] if u.split(" ", 1)[0].isdigit() else u


def main():
    pred = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    tsne = pd.read_csv(f"{PM}/tsne_coordinates.tsv", sep="\t", index_col=0)
    comps = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t").set_index("component")
    val = pd.read_csv(f"{PM}/validation.tsv", sep="\t")
    ni = pd.read_csv(f"{PM}/integration_gain/proteins_needing_integration.tsv", sep="\t")
    enr = pd.read_csv(f"{DIS}/enrichment_components.tsv", sep="\t")
    auc = pd.read_csv(f"{DIS}/candidates/auc.tsv", sep="\t")

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 205 * nm.MM))
    gtop = fig.add_gridspec(2, 2, left=0.03, right=0.98, top=0.965, bottom=0.48, width_ratios=[2.05, 1],
                            height_ratios=[1.6, 0.62], wspace=0.28, hspace=0.22)
    gbot = fig.add_gridspec(1, 3, left=0.2, right=0.97, top=0.37, bottom=0.05, width_ratios=[0.85, 0.85, 1.05],
                            wspace=1.1)

    # a  map
    ax_a = fig.add_subplot(gtop[0, 0])
    t = tsne.join(pred[["component", "predicted_compartment", "confidence"]], how="inner")
    t["disp"] = t.predicted_compartment.map(lambda c: fg.DISPLAY.get(c, c))
    order = [c for c in CCOL if c in set(t.disp)] + [c for c in sorted(set(t.disp)) if c not in CCOL]
    col = lambda c: CCOL.get(c, "#d3d1c7")
    for c in order:
        q = t[t.disp == c]
        ax_a.scatter(q.tSNE1, q.tSNE2, s=1.0, color=col(c), alpha=0.6, lw=0, rasterized=True)
    for k, q in t.groupby("component"):
        ax_a.text(q.tSNE1.median(), q.tSNE2.median(), str(int(k)), fontsize=5.5, fontweight="bold", color=INK,
                  ha="center", va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
    x0, x1 = t.tSNE1.min(), t.tSNE1.max()
    ax_a.set_xlim(x0 - 0.45 * (x1 - x0), x1 + 0.02 * (x1 - x0))
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    hand = [plt.Line2D([], [], marker="o", ls="", ms=3.2, color=col(c)) for c in order]
    ax_a.legend(hand, [f"{c} ({(t.disp == c).sum():,})" for c in order], fontsize=5.5, frameon=False,
                loc="upper left", handletextpad=0.2, borderaxespad=0, labelspacing=0.35)

    # neighbourhood key (part of a)
    ax_k = fig.add_subplot(gtop[1, 0])
    ax_k.axis("off")
    names = [f"{k}  {comps.loc[k, 'neighbourhood']}" for k in comps.index]
    per = int(np.ceil(len(names) / 2))
    for i_, nm_ in enumerate(names):
        ax_k.text((i_ // per) * 0.5, 1 - (i_ % per) / per, nm_, fontsize=5.2, color=INK2, va="top",
                  transform=ax_k.transAxes)

    # b  validation
    ax_b = fig.add_subplot(gtop[0, 1])
    srcs = [("UniProt (cross-fitted)", "UniProt"), ("HPA imaging (Enhanced/Supported)", "HPA"),
            ("Human Cell Map v1", "Human\nCell Map")]
    tiers = [("High", DARK), ("Medium", MID), ("Low", LIGHT)]
    x = np.arange(len(srcs))
    for j_, (tier, c_) in enumerate(tiers):
        v = [val[(val.subset == tier) & (val.source == s_)] for s_, _ in srcs]
        ag = [r.agreement.iloc[0] * 100 for r in v]
        bl = [r.permuted_baseline.iloc[0] * 100 for r in v]
        xs = x + (j_ - 1) * 0.27
        ax_b.bar(xs, ag, 0.25, color=c_, lw=0, label=tier)
        ax_b.hlines(bl, xs - 0.12, xs + 0.12, color=INK, lw=0.8)
        if tier == "High":
            for xi, a_ in zip(xs, ag):
                ax_b.text(xi, a_ + 1.5, f"{a_:.0f}", ha="center", va="bottom", fontsize=5.5, color=INK)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels([s_[1] for s_ in srcs])
    ax_b.set_ylim(0, 100)
    ax_b.set_ylabel("Agreement with reference (%)")
    h, l = ax_b.get_legend_handles_labels()
    ax_b.legend(h + [plt.Line2D([], [], color=INK, lw=0.8)], l + ["Permuted"], **{**nm.KEY, "ncol": 4})
    nm.clean(ax_b)

    # c  coverage
    ax_c = fig.add_subplot(gtop[1, 1])
    hm = pred[pred.confidence.isin(["High", "Medium"])]
    is_t = lambda q: q.astype(str) == "True"
    cov = pd.Series({"Mapped": len(t), "High or medium": len(hm),
                     "Not in Human Cell Map": int((~is_t(hm.in_HumanCellMap)).sum()) if "in_HumanCellMap" in hm else 0,
                     "Integration only": int(ni[ni.needs_integration & ni.confidence.isin(["High", "Medium"])].shape[0]),
                     "No UniProt location": int(is_t(hm.no_UniProt_location).sum()),
                     "Poorly characterised": int(is_t(hm.poorly_characterised).sum())})
    y = np.arange(len(cov))[::-1]
    ax_c.barh(y, cov.values / 1000, 0.66, color=[DARK, MID] + [LIGHT] * 4, lw=0)
    for yi, v in zip(y, cov.values):
        ax_c.text(v / 1000 + 0.12, yi, f"{v:,}", va="center", fontsize=5.5, color=INK)
    ax_c.set_yticks(y)
    ax_c.set_yticklabels(cov.index, fontsize=5.5)
    ax_c.set_xlim(0, cov.max() / 1000 * 1.3)
    ax_c.set_ylim(-0.6, len(cov) - 0.4)
    ax_c.set_xlabel("Proteins (×1,000)")
    nm.clean(ax_c)

    # d  disease enrichment
    ax_d = fig.add_subplot(gbot[0])
    e = enr[enr.significant.astype(str) == "True"]
    e = e[e.family.isin(["Mendelian: disease group", "Cancer"])]
    e = e.sort_values("adj_odds_ratio", ascending=False).drop_duplicates("gene_set").head(9).iloc[::-1]
    yy = np.arange(len(e))
    ax_d.barh(yy, np.log2(e.adj_odds_ratio), 0.62, color=[DARK if f.startswith("Mendelian") else LIGHT
                                                          for f in e.family], lw=0)
    for yi, (_, r) in zip(yy, e.iterrows()):
        ax_d.text(np.log2(r.adj_odds_ratio) + 0.08, yi, f"{r.adj_odds_ratio:.1f}", va="center", fontsize=5.5,
                  color=INK)
    ax_d.set_yticks(yy)
    ax_d.set_yticklabels([f"{DZ.get(g, g)}\n→ {short_unit(u)}" for g, u in zip(e.gene_set, e.unit)], fontsize=5,
                         linespacing=1.05)
    ax_d.set_xlabel("Adjusted odds ratio (log2)")
    ax_d.set_xlim(0, np.log2(e.adj_odds_ratio).max() * 1.25)
    ax_d.set_ylim(-0.6, len(e) - 0.4)
    ax_d.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=DARK, label="Mendelian"),
                         plt.Rectangle((0, 0), 1, 1, color=LIGHT, label="Cancer")], **{**nm.KEY, "ncol": 2})
    nm.clean(ax_d)

    # e  prediction AUC (Mendelian disease groups)
    ax_e = fig.add_subplot(gbot[1])
    a = auc[auc.family == "Mendelian: disease group"].sort_values("auc_map")
    yy = np.arange(len(a))
    sig = a.auc_map > a.auc_null_95
    ax_e.barh(yy, a.auc_map - 0.5, 0.62, left=0.5, color=[DARK if s_ else GREY for s_ in sig], lw=0)
    ax_e.scatter(a.auc_null_95, yy, marker="|", s=22, color=INK, lw=0.8, zorder=3)
    ax_e.axvline(0.5, color=nm.GREY_D, lw=0.5)
    ax_e.set_yticks(yy)
    ax_e.set_yticklabels([f"{DZ.get(g, g)} ({n})" for g, n in zip(a.gene_set, a.n_genes)], fontsize=5.3)
    ax_e.set_xlim(0.4, 0.95)
    ax_e.set_ylim(-0.6, len(a) - 0.4)
    ax_e.set_xlabel("ROC AUC from map neighbours")
    nm.clean(ax_e)

    # f  novel candidates
    ax_f = fig.add_subplot(gbot[2])
    ax_f.axis("off")
    yt, rows_out = 1.0, []
    for dz in CAND:
        c = pd.read_csv(f"{DIS}/candidates/candidates_{dz.replace(' ', '_')}.tsv", sep="\t")
        c = c[c.novel.astype(str) == "True"].sort_values("rank").head(6)
        ax_f.text(-0.05, yt, dz, fontsize=6, fontweight="bold", color=INK, transform=ax_f.transAxes, va="top")
        yt -= 0.07
        for _, r in c.iterrows():
            star = "*" if str(r.ClinVar_PLP_same_disease) == "True" else ""
            near = ", ".join(str(r.known_disease_neighbours).split(", ")[:3])
            ax_f.text(-0.05, yt, f"{r.protein}{star}", fontsize=5.5, color=INK, transform=ax_f.transAxes, va="top")
            ax_f.text(0.3, yt, near, fontsize=5, color=INK2, transform=ax_f.transAxes, va="top")
            rows_out.append(dict(disease=dz, protein=r.protein, rank=r["rank"], score=r.score, nearest_known=near,
                                 clinvar_same_disease=star == "*"))
            yt -= 0.062
        yt -= 0.05

    for ax, ch, dx, dy in ((ax_a, "a", -0.02, 0.01), (ax_b, "b", -0.07, 0.015), (ax_c, "c", -0.17, 0.01),
                           (ax_d, "d", -0.19, 0.03), (ax_e, "e", -0.2, 0.03), (ax_f, "f", -0.04, 0.03)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)

    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/Fig5_main.{ext}", dpi=300)
    nm.save_panels(fig, {"a": [ax_a, ax_k], "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f},
                   f"{FIG}/Fig5_panels", "Fig5")
    with pd.ExcelWriter(f"{FIG}/Fig5_main_source_data.xlsx") as xw:
        t.to_excel(xw, sheet_name="a_map")
        val.to_excel(xw, sheet_name="b_validation", index=False)
        cov.to_frame("proteins").to_excel(xw, sheet_name="c_coverage")
        e.to_excel(xw, sheet_name="d_enrichment", index=False)
        a.to_excel(xw, sheet_name="e_auc", index=False)
        pd.DataFrame(rows_out).to_excel(xw, sheet_name="f_candidates", index=False)
    print(cov.to_string())
    print(e[["gene_set", "unit", "adj_odds_ratio"]].to_string(index=False))
    print(f"{FIG}/Fig5_main.pdf/.png")


if __name__ == "__main__":
    import sys
    if "--force" not in sys.argv:
        sys.exit("Fig. 5 was re-composed (2026-11-14): map -> fig5_map_validation.py, disease -> fig6_applications.py. Use --force to draw the old figure.")
    main()
