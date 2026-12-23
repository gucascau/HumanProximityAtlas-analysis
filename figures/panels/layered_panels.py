#!/usr/bin/env python3
"""Panel functions for the layer-ordered main figures (2026-11-14):
  Fig. 5  proximity map and its validation  (old Fig. 5a-c + old Fig. 6a-d)
  Fig. 6  applications: disease + WT1 query (old Fig. 5d-f + old Fig. 7a-d; the WT1 network moved to Supp. Fig. 11)
Each function draws one panel into the given axes and returns its source data. Drawing code copied unchanged from
fig5_main.py, fig6_main.py and fig7_wt1.py (Nature Methods style, figures/nm_style.py).
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import importlib.util
import os
import re

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, HERE)                                       # fig7_wt1 imports fig6_main by name


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f6 = _load("fig6_main_mod", f"{HERE}/fig6_main.py")             # constants, panel_a (temporal design), box, arrow
f5 = _load("fig5_main_mod", f"{HERE}/fig5_main.py")             # CCOL, DZ, CAND, short_unit, fg
f7 = _load("fig7_wt1_mod", f"{HERE}/fig7_wt1.py")               # nb_colours, short, panel_a (WT1 workflow)
nm = f6.nm
B = _HPA_ROOT + "/Results/BaitInteractomes"
IN, FIG = f"{B}/integrated", f"{B}/figures"
PM, DIS, TH, WQ = f"{IN}/proximity_map", f"{IN}/disease", f"{IN}/temporal_holdout", f"{IN}/wt1_query"
INK, INK2, GREY, GREY_D = nm.INK, nm.INK2, nm.GREY, nm.GREY_D
DARK, MID, LIGHT = nm.NAVY[3], nm.NAVY[2], nm.NAVY[1]
ORANGE = f6.ORANGE


# ------------------------------------------------------------------------------------------- map (old Fig. 5a-c)
def map_tsne(ax_a, ax_k):
    pred = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    tsne = pd.read_csv(f"{PM}/tsne_coordinates.tsv", sep="\t", index_col=0)
    comps = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t").set_index("component")
    t = tsne.join(pred[["component", "predicted_compartment", "confidence"]], how="inner")
    t["disp"] = t.predicted_compartment.map(lambda c: f5.fg.DISPLAY.get(c, c))
    order = [c for c in f5.CCOL if c in set(t.disp)] + [c for c in sorted(set(t.disp)) if c not in f5.CCOL]
    col = lambda c: f5.CCOL.get(c, "#d3d1c7")  # noqa: E731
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
    hand = [Line2D([], [], marker="o", ls="", ms=3.2, color=col(c)) for c in order]
    ax_a.legend(hand, [f"{c} ({(t.disp == c).sum():,})" for c in order], fontsize=5.5, frameon=False,
                loc="upper left", handletextpad=0.2, borderaxespad=0, labelspacing=0.35)
    ax_k.axis("off")
    names = [f"{k}  {comps.loc[k, 'neighbourhood']}" for k in comps.index]
    per = int(np.ceil(len(names) / 2))
    for i_, nm_ in enumerate(names):
        ax_k.text((i_ // per) * 0.5, 1 - (i_ % per) / per, nm_, fontsize=5.2, color=INK2, va="top",
                  transform=ax_k.transAxes)
    return t


def map_validation(ax):
    val = pd.read_csv(f"{PM}/validation.tsv", sep="\t")
    srcs = [("UniProt (cross-fitted)", "UniProt"), ("HPA imaging (Enhanced/Supported)", "HPA"),
            ("Human Cell Map v1", "Human\nCell Map")]
    x = np.arange(len(srcs))
    for j_, (tier, c_) in enumerate([("High", DARK), ("Medium", MID), ("Low", LIGHT)]):
        v = [val[(val.subset == tier) & (val.source == s_)] for s_, _ in srcs]
        ag = [r.agreement.iloc[0] * 100 for r in v]
        bl = [r.permuted_baseline.iloc[0] * 100 for r in v]
        xs = x + (j_ - 1) * 0.27
        ax.bar(xs, ag, 0.25, color=c_, lw=0, label=tier)
        ax.hlines(bl, xs - 0.12, xs + 0.12, color=INK, lw=0.8)
        if tier == "High":
            for xi, a_ in zip(xs, ag):
                ax.text(xi, a_ + 1.5, f"{a_:.0f}", ha="center", va="bottom", fontsize=5.5, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([s_[1] for s_ in srcs])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Agreement with reference (%)")
    h, l = ax.get_legend_handles_labels()
    ax.legend(h + [Line2D([], [], color=INK, lw=0.8)], l + ["Permuted"], **{**nm.KEY, "ncol": 4})
    nm.clean(ax)
    return val


def map_coverage(ax):
    pred = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t")
    ni = pd.read_csv(f"{PM}/integration_gain/proteins_needing_integration.tsv", sep="\t")
    hm = pred[pred.confidence.isin(["High", "Medium"])]
    is_t = lambda q: q.astype(str) == "True"  # noqa: E731
    cov = pd.Series({"Mapped": len(pred), "High or medium": len(hm),
                     "Not in Human Cell Map": int((~is_t(hm.in_HumanCellMap)).sum()),
                     "Integration only": int(ni[ni.needs_integration & ni.confidence.isin(["High", "Medium"])].shape[0]),
                     "No UniProt location": int(is_t(hm.no_UniProt_location).sum()),
                     "Poorly characterised": int(is_t(hm.poorly_characterised).sum())})
    y = np.arange(len(cov))[::-1]
    ax.barh(y, cov.values / 1000, 0.66, color=[DARK, MID] + [LIGHT] * 4, lw=0)
    for yi, v in zip(y, cov.values):
        ax.text(v / 1000 + 0.12, yi, f"{v:,}", va="center", fontsize=5.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(cov.index, fontsize=5.5)
    ax.set_xlim(0, cov.max() / 1000 * 1.3)
    ax.set_ylim(-0.6, len(cov) - 0.4)
    ax.set_xlabel("Proteins (×1,000)")
    nm.clean(ax)
    return cov.to_frame("proteins")


# ------------------------------------------------------------------------------- temporal hold-out (old Fig. 6a-d)
def holdout_design(ax):
    dates = pd.read_csv(f"{TH}/project_dates.tsv", sep="\t")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    pub = set(summ.PXD_ID) - {"WT1Proximity"}
    yr = dates[dates.dataset.isin(pub)].assign(year=pd.to_datetime(dates.announce_date, errors="coerce").dt.year)
    yr = yr.dropna(subset=["year"])
    m = re.search(r"training map from (\d+) comparisons; test (\d+) comparisons.*\((\d+) baits never",
                  open(f"{TH}/summary.txt").readline())
    ntr, nte, nnew = (int(v) for v in m.groups())
    f6.panel_a(ax, ntr, nte, int((yr.year < 2023).sum()), int((yr.year >= 2023).sum()), nnew)
    return yr


def holdout_scatter(ax):
    t1 = pd.read_csv(f"{TH}/test1_colabelling.tsv", sep="\t").set_index("subset")
    per = pd.read_csv(f"{TH}/per_comparison.tsv", sep="\t")
    q = per.dropna(subset=["bound_if_matched", "bound_if_not_matched"])
    above = q.bound_if_matched > q.bound_if_not_matched
    ax.scatter(q.bound_if_not_matched[~above] * 100, q.bound_if_matched[~above] * 100, s=6, color=GREY, lw=0)
    ax.scatter(q.bound_if_not_matched[above] * 100, q.bound_if_matched[above] * 100, s=6, color=DARK, lw=0, alpha=0.8)
    mx = np.nanpercentile(np.r_[q.bound_if_matched, q.bound_if_not_matched], 99) * 100 * 1.1
    ax.plot([0, mx], [0, mx], color=GREY_D, ls="--", lw=0.5)
    ax.set_xlim(0, mx)
    ax.set_ylim(0, max(mx, q.bound_if_matched.max() * 100 * 1.05))
    r = t1.loc["all predictions"]
    ax.text(0.97, 0.03, f"{above.mean():.0%} of {len(q)} above the diagonal\n"
            f"pooled {r.bound_if_matched:.1%} vs {r.bound_if_not_matched:.1%}", transform=ax.transAxes,
            va="bottom", ha="right", fontsize=5.2, color=INK2)
    ax.set_xlabel("Bound, compartment differs (%)")
    ax.set_ylabel("Bound, compartment matches (%)")
    nm.clean(ax)
    return q


def holdout_forest(ax):
    t1 = pd.read_csv(f"{TH}/test1_colabelling.tsv", sep="\t").set_index("subset")
    rows = [("all predictions", "All predictions"),
            ("High/Medium predictions", "High/medium confidence"),
            ("supported (UniProt or HCM), High/Medium", "– supported by UniProt or HCM"),
            ("new predictions, High/Medium", "– new (not UniProt or HCM)"),
            ("new: no UniProt location, High/Medium", "– – no UniProt location"),
            ("new: contradicts UniProt, High/Medium", "– – contradicts UniProt"),
            ("new baits only", "Baits never profiled before")]
    new_rows = {"new predictions, High/Medium", "new: no UniProt location, High/Medium",
                "new: contradicts UniProt, High/Medium"}
    y = np.arange(len(rows))[::-1]
    xr = np.ceil(max(t1.loc[k].OR_hi for k, _ in rows) * 2) / 2 + 0.1
    for yi, (k, lab) in zip(y, rows):
        rr = t1.loc[k]
        # orange = new assignments; otherwise navy if the CI excludes 1, grey if it does not
        col = ORANGE if k in new_rows else (DARK if rr.OR_lo > 1 or rr.OR_hi < 1 else GREY_D)
        ax.errorbar(rr.MH_odds_ratio, yi, xerr=[[rr.MH_odds_ratio - rr.OR_lo], [rr.OR_hi - rr.MH_odds_ratio]],
                    fmt="o", color=col, ms=3.2, lw=0.8, capsize=1.5)
        ax.text(xr + 0.32, yi, f"{rr.MH_odds_ratio:.2f}", va="center", ha="right", fontsize=5.2,
                color=ORANGE if k in new_rows else INK)
        ax.text(xr + 0.62, yi, f"{int(rr.n_comparisons)}", va="center", ha="right", fontsize=5.2, color=INK2)
    ax.text(xr + 0.32, len(rows) - 0.3, "OR", ha="right", fontsize=5.2, color=INK, fontweight="bold")
    ax.text(xr + 0.62, len(rows) - 0.3, "n", ha="right", fontsize=5.2, color=INK, fontweight="bold")
    ax.axvline(1, color=GREY_D, lw=0.5, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([lab for _, lab in rows], fontsize=5.5)
    ax.set_xlim(0.8, xr + 0.65)
    ax.set_ylim(-0.6, len(rows) - 0.1)
    ax.set_xticks(np.arange(1, xr, 0.5))
    ax.spines["bottom"].set_bounds(0.8, xr)
    ax.set_xlabel("Odds ratio (95% CI)" if os.environ.get("NMSTYLE") else
                  "Odds ratio, bound if compartment matches\n(Mantel–Haenszel, 95% CI)")
    nm.clean(ax)
    return t1.reset_index()


def holdout_new_baits(ax):
    t2 = pd.read_csv(f"{TH}/test2_bait_placement.tsv", sep="\t").set_index("reference")
    t2d = pd.read_csv(f"{TH}/test2_bait_placement_detail.tsv", sep="\t")
    dd = t2d[t2d.uniprot.notna()].copy()
    dd["hit"] = [p in str(u).split(";") for p, u in zip(dd.predicted, dd.uniprot)]
    order = [c for c in f6.CC if c in set(dd.predicted)] + [c for c in sorted(set(dd.predicted)) if c not in f6.CC]
    cnt = dd.groupby("predicted").hit.agg(["sum", "count"]).reindex(order)
    x = np.arange(len(order))
    cols = [f6.CC.get(c, GREY) for c in order]
    ax.bar(x, cnt["sum"], 0.62, color=cols, lw=0)
    ax.bar(x, cnt["count"] - cnt["sum"], 0.62, bottom=cnt["sum"], color="white", edgecolor=cols, lw=0.6,
           hatch="//////")
    for xi, (c, rr) in zip(x, cnt.iterrows()):
        ax.text(xi, rr["count"] + cnt["count"].max() * 0.015, f"{int(rr['sum'])}/{int(rr['count'])}", ha="center",
                va="bottom", fontsize=5.0, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([f6.SHORT.get(c, c) for c in order], fontsize=5.5, rotation=35, ha="right",
                       rotation_mode="anchor")
    ax.set_ylabel("New-bait comparisons")
    ax.set_ylim(0, cnt["count"].max() * 1.55)
    u, h = t2.loc["UniProt"], t2.loc["HPA imaging"]
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.02, 0.98, f"Correct vs UniProt {u.accuracy:.0%} (permuted {u.permuted_baseline:.0%})\n"
                f"Correct vs HPA {h.accuracy:.0%} (permuted {h.permuted_baseline:.0%})\n"
                f"{int(u.n_baits)} baits; P = {u.P_perm:.3f}", transform=ax.transAxes, ha="left", va="top",
                fontsize=5.2, color=INK2)
    ax.legend(handles=[Patch(fc=GREY_D, lw=0, label="In UniProt"),
                       Patch(fc="white", ec=GREY_D, hatch="//////", lw=0.6, label="Not in UniProt")],
              loc="upper left", bbox_to_anchor=(0.0, 0.80), fontsize=5.2, frameon=False, handlelength=1.0,
              borderaxespad=0.1)
    nm.clean(ax)
    return dd


# ------------------------------------------------------------------------------------- disease (old Fig. 5d-f)
def disease_enrichment(ax):
    enr = pd.read_csv(f"{DIS}/enrichment_components.tsv", sep="\t")
    e = enr[enr.significant.astype(str) == "True"]
    e = e[e.family.isin(["Mendelian: disease group", "Cancer"])]
    e = e.sort_values("adj_odds_ratio", ascending=False).drop_duplicates("gene_set").head(9).iloc[::-1]
    yy = np.arange(len(e))
    ax.barh(yy, np.log2(e.adj_odds_ratio), 0.62, color=[DARK if f.startswith("Mendelian") else LIGHT
                                                        for f in e.family], lw=0)
    for yi, (_, r) in zip(yy, e.iterrows()):
        ax.text(np.log2(r.adj_odds_ratio) + 0.08, yi, f"{r.adj_odds_ratio:.1f}", va="center", fontsize=5.5, color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels([f"{f5.DZ.get(g, g)}\n→ {f5.short_unit(u)}" for g, u in zip(e.gene_set, e.unit)], fontsize=5,
                       linespacing=1.05)
    ax.set_xlabel("Adjusted odds ratio (log2)")
    ax.set_xlim(0, np.log2(e.adj_odds_ratio).max() * 1.25)
    ax.set_ylim(-0.6, len(e) - 0.4)
    ax.legend(handles=[Patch(color=DARK, label="Mendelian"), Patch(color=LIGHT, label="Cancer")],
              **{**nm.KEY, "ncol": 2})
    nm.clean(ax)
    return e


def disease_auc(ax):
    auc = pd.read_csv(f"{DIS}/candidates/auc.tsv", sep="\t")
    a = auc[auc.family == "Mendelian: disease group"].sort_values("auc_map")
    yy = np.arange(len(a))
    sig = a.auc_map > a.auc_null_95
    ax.barh(yy, a.auc_map - 0.5, 0.62, left=0.5, color=[DARK if s_ else GREY for s_ in sig], lw=0)
    ax.scatter(a.auc_null_95, yy, marker="|", s=22, color=INK, lw=0.8, zorder=3)
    ax.axvline(0.5, color=GREY_D, lw=0.5)
    ax.set_yticks(yy)
    ax.set_yticklabels([f"{f5.DZ.get(g, g)} ({n})" for g, n in zip(a.gene_set, a.n_genes)], fontsize=5.3)
    ax.set_xlim(0.4, 0.95)
    ax.set_ylim(-0.6, len(a) - 0.4)
    ax.set_xlabel("ROC AUC from map neighbours")
    nm.clean(ax)
    return a


def disease_candidates(ax):
    ax.axis("off")
    yt, rows_out = 1.0, []
    for dz in f5.CAND:
        c = pd.read_csv(f"{DIS}/candidates/candidates_{dz.replace(' ', '_')}.tsv", sep="\t")
        c = c[c.novel.astype(str) == "True"].sort_values("rank").head(6)
        ax.text(-0.05, yt, dz, fontsize=6, fontweight="bold", color=INK, transform=ax.transAxes, va="top")
        yt -= 0.075
        for _, r in c.iterrows():
            star = "*" if str(r.get("ClinVar_PLP_same_disease", "")) == "True" else ""
            near = ", ".join(str(r.known_disease_neighbours).split(", ")[:3])
            ax.text(-0.05, yt, f"{r.protein}{star}", fontsize=5.5, color=INK, transform=ax.transAxes, va="top")
            ax.text(0.3, yt, near, fontsize=5, color=INK2, transform=ax.transAxes, va="top")
            rows_out.append(dict(disease=dz, protein=r.protein, rank=r["rank"], score=r.score, nearest_known=near,
                                 clinvar_same_disease=star == "*"))
            yt -= 0.066
        yt -= 0.05
    return pd.DataFrame(rows_out)


# ---------------------------------------------------------------------------------------- WT1 (old Fig. 7a-d)
def _wt1():
    enr = pd.read_csv(f"{WQ}/neighbourhood_enrichment.tsv", sep="\t")
    return enr, f7.nb_colours(enr)


def wt1_workflow(ax, outputs="Neighbourhoods (b)\nBait placement (c)\nNearest baits (d)\nPartner network (e)"):
    near = pd.read_csv(f"{WQ}/nearest_baits.tsv", sep="\t")
    wsum = open(f"{WQ}/summary.txt").read()
    ntest, ncall = (int(x) for x in re.search(r"WT1 -KTS: (\d+) tested, (\d+) called", wsum).groups())
    f7.panel_a(ax, ntest, ncall, near.bait.nunique(),
               outputs=outputs)
    return pd.DataFrame(dict(tested=[ntest], called=[ncall], other_baits=[near.bait.nunique()]))


def wt1_enrichment(ax):
    enr, NB = _wt1()
    wsum = open(f"{WQ}/summary.txt").read()
    kt, kc, fk, fo = re.search(r"'known_tested': (\d+), 'known_called': (\d+), 'frac_called_known': ([\d.]+), "
                               r"'frac_called_other': ([\d.]+)", wsum).groups()
    e = pd.concat([enr.head(6), enr.tail(3)]).drop_duplicates("neighbourhood")
    e = e.assign(fold=e.fold.clip(lower=1 / 16))      # 0 called: drawn at the floor, labelled 0x
    y = np.arange(len(e))[::-1]
    ax.barh(y, np.log2(e.fold), 0.62, color=[NB.get(n, f7.OTHER) for n in e.neighbourhood], lw=0)
    for yi, r in zip(y, e.itertuples()):
        star = "***" if r.FDR < 0.001 else "**" if r.FDR < 0.01 else "*" if r.FDR < 0.05 else ""
        xx = np.log2(r.fold)
        ax.text(xx + (0.1 if xx >= 0 else -0.1), yi, f"{0 if r.fold <= 1 / 16 else r.fold:.1f}× {star}", va="center",
                ha="left" if xx >= 0 else "right", fontsize=5.0, color=INK2)
    ax.axvline(0, color=GREY_D, lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([f7.short(n) for n in e.neighbourhood], fontsize=5.5)
    ax.set_xlim(min(np.log2(e.fold).min() - 1.6, -1), max(np.log2(e.fold).max() + 1.6, 1))
    ax.set_xlabel("WT1 partners vs tested proteins (log2 fold)")
    ax.text(0.02, 0.99, f"Known WT1 interactors:\n{kc} of {kt} tested called\n({float(fk):.0%} vs {float(fo):.0%} "
            f"of others)", transform=ax.transAxes, fontsize=5.0, color=INK2, va="top")
    nm.clean(ax)
    return enr


def wt1_placement(ax):
    _, NB = _wt1()
    place = pd.read_csv(f"{WQ}/bait_placement.tsv", sep="\t")
    p = place.head(4).iloc[::-1]
    ax.barh(np.arange(len(p)), p.share * 100, 0.62, color=[NB.get(n, f7.OTHER) for n in p.neighbourhood], lw=0)
    for yi, v in enumerate(p.share):
        ax.text(v * 100 + 1.5, yi, f"{v:.0%}", va="center", fontsize=5.0, color=INK2)
    ax.set_yticks(np.arange(len(p)))
    ax.set_yticklabels([f7.short(n) for n in p.neighbourhood], fontsize=5.5)
    ax.set_xlim(0, max(60, p.share.max() * 100 * 1.3))
    ax.set_xlabel("Share of WT1 bait profile (%)")
    nm.clean(ax)
    return place


def wt1_nearest(ax):
    near = pd.read_csv(f"{WQ}/nearest_baits.tsv", sep="\t")
    nn = near.head(10).iloc[::-1]
    tf = nn.function_class.fillna("").str.contains("Transcription") | nn.bait.str.contains("FOXO1")
    ax.barh(np.arange(len(nn)), nn.overlap, 0.62, color=[DARK if t else GREY for t in tf], lw=0)
    ax.set_yticks(np.arange(len(nn)))
    ax.set_yticklabels(nn.bait, fontsize=5.5)
    for yi, r in enumerate(nn.itertuples()):
        ax.text(r.overlap + nn.overlap.max() * 0.02, yi, f"{r.shared}", va="center", fontsize=5.0, color=INK2)
    ax.set_xlim(0, nn.overlap.max() * 1.3)
    ax.set_xlabel("Partner overlap with WT1")
    ax.legend(handles=[Patch(color=DARK, label="Transcription regulator"), Patch(color=GREY, label="Other bait")],
              **{**nm.KEY, "ncol": 1, "fontsize": 5.0})
    nm.clean(ax)
    return near


# ----------------------------------------- organelle-IP validation (Hein 2025; ED Fig. 8 b, d, g), for Fig. 5h-j
def _hein():
    import fig_hein2025_remodeling as fr
    import fig_hein2025_validation as fv
    import hein2025_validation as hv
    return fr, fv, hv


def hein_agreement(ax):
    fr, fv, hv = _hein()
    a1 = pd.read_csv(f"{hv.OUT}/A1_agreement_with_Hein_labels.tsv", sep="\t").set_index("atlas_confidence")
    tiers = ["High", "Medium", "Low"]
    x = np.arange(len(tiers))
    ax.bar(x - 0.19, a1.loc[tiers, "atlas_agrees_Hein_pct_same_set"], 0.36, color=DARK, lw=0, label="Atlas")
    ax.bar(x + 0.19, a1.loc[tiers, "UniProt_agrees_Hein_pct"], 0.36, color=GREY, lw=0, label="UniProt")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{t}\n({int(a1.loc[t, 'n_also_UniProt']):,})" for t in tiers])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Agrees with organelle-IP (%)")
    ax.set_xlabel("Atlas confidence (proteins)")
    ax.legend(**{**nm.KEY, "ncol": 2})
    nm.clean(ax)
    return a1.reset_index()


def hein_unannotated(ax, colour=None):
    fr, fv, hv = _hein()
    st = pd.read_csv(f"{FIG}/ED_hein2025_validation_stats.tsv", sep="\t")
    c3 = st[st.panel == "c"].copy()
    c3["tier"] = c3.test.str.replace("unannotated, ", "")
    c3 = c3.set_index("tier").loc[["High", "Medium", "High + Medium"]]
    x = np.arange(len(c3))
    ax.bar(x, 100 * c3.observed, 0.6, color=[colour] * 3 if colour else [DARK, MID, DARK], lw=0)
    ax.scatter(x, 100 * c3.expected, marker="_", s=110, color=INK, lw=1.0, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{'Both' if '+' in t else t}\n({int(r.n)})" for t, r in c3.iterrows()])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Agrees with organelle-IP (%)")
    ax.set_xlabel("No UniProt location (proteins)")
    ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Expected (permuted)")], **{**nm.KEY, "ncol": 1})
    nm.clean(ax)
    return c3.reset_index()


def hein_relocation(ax):
    fr, fv, hv = _hein()
    st = pd.read_csv(f"{FIG}/ED_hein2025_validation_stats.tsv", sep="\t")
    names = ["Atlas top", "Atlas top two", "Atlas runner-up", "UniProt locations", "HPA locations"]
    d = st[st.panel == "d"].set_index("test").loc[names]
    x = np.arange(len(names))
    ax.bar(x, 100 * d.observed, 0.62, color=[DARK, DARK, MID, GREY, GREY], lw=0)
    ax.scatter(x, 100 * d.expected, marker="_", s=110, color=INK, lw=1.0, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(["Top", "Top\ntwo", "Runner-\nup", "UniProt", "HPA"])
    ax.text(1, -0.27, "Atlas", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.5, color=INK2)
    ax.set_ylim(0, 100)
    ax.set_ylabel(f"Destination predicted (%; n = {int(d.n.iloc[0])})")
    ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Expected (permuted)")], **{**nm.KEY, "ncol": 1})
    nm.clean(ax)
    return d.reset_index()


def hein_umaps(ax_l, ax_r):
    """Fig. 5h: the organelle-IP map of uninfected HEK293T (Hein 2025) coloured by the authors' labels (left) and by
    the atlas compartment of the same proteins (right; high/medium confidence; grey, not in the atlas or low)."""
    fr, fv, hv = _hein()
    atlas, inf, _ = fr.load()
    a1 = pd.read_csv(f"{hv.OUT}/A1_agreement_with_Hein_labels.tsv", sep="\t").set_index("atlas_confidence")
    hm = atlas[atlas.confidence.isin(["High", "Medium"])].predicted_compartment
    m = inf.join(hm.rename("atlas_comp"), how="left")
    m["hein"] = m.low_resolution_annotation_uninfected.map(hv.LOWRES2COARSE)
    for ax, col, title in ((ax_l, "hein", "Organelle-IP labels"), (ax_r, "atlas_comp", "Atlas compartments")):
        ax.scatter(m.UMAP_uninf_1, m.UMAP_uninf_2, s=0.25, color="#e4e2dc", lw=0, rasterized=True)
        for c in [fr.CYTO, fr.NUC, fr.NO, fr.PM, fr.ER, fr.MITO, fr.CSK]:
            q = m[m[col] == c]
            ax.scatter(q.UMAP_uninf_1, q.UMAP_uninf_2, s=0.6, color=fr.CCOL[c], lw=0, rasterized=True)
        ax.set_title(title, fontsize=6, color=INK, pad=2)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_aspect("equal", adjustable="box")
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax_r.text(1.0, -0.04, f"Agreement with organelle-IP labels:\n{a1.loc['High', 'atlas_agrees_Hein_pct']:.0f}% high, "
                  f"{a1.loc['High+Medium', 'atlas_agrees_Hein_pct']:.0f}% high + medium confidence",
                  transform=ax_r.transAxes, ha="right", va="top", fontsize=5.2, color=INK2)
    hs = [Patch(color=fr.CCOL[c], lw=0, label=fr.SHORT8[c]) for c in [fr.NUC, fr.NO, fr.CYTO, fr.PM, fr.ER, fr.MITO, fr.CSK]]
    ax_l.legend(handles=hs, loc="upper left", bbox_to_anchor=(-0.02, -0.02), ncol=4, fontsize=5, frameon=False,
                handlelength=0.8, handleheight=0.8, columnspacing=0.8, handletextpad=0.3, borderaxespad=0)
    return m[["UMAP_uninf_1", "UMAP_uninf_2", "hein", "atlas_comp"]].reset_index()


# ------------------------------------------------- simplified temporal hold-out (Fig. 5d-f, layer order 2026-11-14)
def holdout_timeline(ax):
    """One-line design: map trained on data public before 2023 predicts later experiments."""
    m = re.search(r"training map from (\d+) comparisons; test (\d+) comparisons.*\((\d+) baits never",
                  open(f"{TH}/summary.txt").readline())
    ntr, nte, nnew = (int(v) for v in m.groups())
    _d = pd.read_csv(f"{TH}/project_dates.tsv", sep="\t")       # last announcement year among test projects
    y_end = int(pd.to_datetime(_d.announce_date, errors="coerce").dt.year.max())
    ax.axis("off")
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(0, 1)
    f6.box(ax, 0.005, 0.12, 0.36, 0.62, f"Map built from earlier studies\n{ntr} comparisons (before 2023)", nm.NAVY[0], DARK)
    f6.box(ax, 0.505, 0.12, 0.49, 0.62, f"Tested on later studies\n{nte} comparisons (2023–{y_end}), {nnew} new baits",
           "#fbe3d6", ORANGE)
    f6.arrow(ax, (0.37, 0.43), (0.5, 0.43))
    ax.text(0.435, 0.36, "predict", ha="center", va="top", fontsize=5.2, color=INK2)
    ax.plot([0.435, 0.435], [0.5, 0.92], color=INK2, lw=0.5, ls="--")
    ax.text(0.435, 0.94, "1 January 2023", ha="center", va="bottom", fontsize=5.2, color=INK2)
    return pd.DataFrame(dict(training=[ntr], test=[nte], new_baits=[nnew]))


def holdout_forest_simple(ax):
    """Do later baits bind the proteins the map assigns to their compartment? By relation to UniProt."""
    t1 = pd.read_csv(f"{TH}/test1_colabelling.tsv", sep="\t").set_index("subset")
    rows = [("all predictions", "All predictions"),
            ("supported (UniProt or HCM), High/Medium", "Agrees with UniProt or HCM"),
            ("new: no UniProt location, High/Medium", "Fills a gap (no UniProt location)"),
            ("new: contradicts UniProt, High/Medium", "Differs from UniProt"),
            ("new baits only", "Baits never profiled before")]
    y = np.arange(len(rows))[::-1]
    for yi, (k, lab) in zip(y, rows):
        r = t1.loc[k]
        sig = r.OR_lo > 1
        c = DARK if sig else GREY_D
        ax.errorbar(r.MH_odds_ratio, yi, xerr=[[r.MH_odds_ratio - r.OR_lo], [r.OR_hi - r.MH_odds_ratio]],
                    fmt="o", color=c, ms=3.6, lw=0.9, capsize=1.6)
        ax.text(3.08, yi, f"{r.MH_odds_ratio:.2f}", va="center", ha="left", fontsize=5.5,
                color=INK if sig else GREY_D, fontweight="bold" if sig else "normal")
    ax.axvline(1, color=GREY_D, lw=0.5, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([lab for _, lab in rows], fontsize=5.5)
    for tl, (k, _) in zip(ax.get_yticklabels(), rows):
        if t1.loc[k].OR_lo <= 1:
            tl.set_color(GREY_D)
    ax.set_xlim(0.8, 3.0)
    ax.set_xticks([1, 1.5, 2, 2.5, 3])
    ax.set_ylim(-0.6, len(rows) - 0.1)
    ax.set_xlabel("Later baits bind predicted proteins\nmore often (odds ratio, 95% CI)")
    nm.clean(ax)
    return t1.loc[[k for k, _ in rows]].reset_index()


def holdout_new_baits_simple(ax):
    """Baits never profiled before, placed in a compartment by the earlier map: correct vs permuted."""
    t2 = pd.read_csv(f"{TH}/test2_bait_placement.tsv", sep="\t").set_index("reference")
    refs = [("UniProt", "UniProt"), ("HPA imaging", "HPA")]
    x = np.arange(len(refs))
    acc = [t2.loc[r].accuracy * 100 for r, _ in refs]
    base = [t2.loc[r].permuted_baseline * 100 for r, _ in refs]
    ax.bar(x, acc, 0.55, color=DARK, lw=0)
    ax.hlines(base, x - 0.27, x + 0.27, color=INK, lw=1.0)
    for xi, a, b_ in zip(x, acc, base):
        ax.text(xi, a + 2, f"{a:.0f}%", ha="center", va="bottom", fontsize=5.8, color=INK, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\n({int(t2.loc[r].n_baits)} baits)" for r, lab in refs])
    ax.set_ylim(0, 100)
    ax.set_ylabel("New baits placed correctly (%)")
    ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Permuted")], **{**nm.KEY, "ncol": 1})
    nm.clean(ax)
    return t2.reset_index()
