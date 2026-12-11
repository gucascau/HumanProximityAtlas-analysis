#!/usr/bin/env python3
"""Supplementary Fig. 6 - construction, stability and validation of the proximity map (main Fig. 5).

 a  Choice of the number of neighbourhoods k: agreement with UniProt (cross-fitted) and HPA imaging, and stability of
    the assignment across refits on 80% of baits (adjusted Rand index), against k (k_sweep.tsv). Dashed line, k used.
 b  Each of the 20 neighbourhoods: % of 100 refits on 80% of baits in which it is recovered (best-matching component,
    cosine >= 0.7), coloured by compartment; number = median cosine to the map component (stability/component_recovery).
 c  Protein-level stability by confidence tier: fraction of refits in which the protein keeps its compartment
    (stability/prey_stability). Box = IQR, whiskers 5-95th percentiles.
 d  Validation by subset (High + Medium confidence): agreement with UniProt (cross-fitted), HPA immunofluorescence
    (enhanced / supported) and the Human Cell Map, against a permutation baseline (predictions shuffled within the
    subset; computed exactly as sum over compartments of P(predicted = c) x P(c in the reference set)). Subsets: all;
    not in the Human Cell Map; placed only by combining projects; poorly characterised; no UniProt location; and the
    map rebuilt without the Human Cell Map projects (PXD015530/31).
Inputs: integrated/proximity_map/{k_sweep.tsv, stability/, protein_localization_predictions.tsv,
        integration_gain/proteins_needing_integration.tsv, sensitivity_without_HCM_projects/}
Output: Results/BaitInteractomes/figures/SuppFig_map_construction.{pdf,png} + _source_data.xlsx
Usage: python3 ed_map_construction.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proximity_map import coarse_set  # noqa: E402

B = _HPA_ROOT
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
BLUE, DARK, ORANGE, GREEN, GREY = "#2a78d6", "#184f95", "#eb6834", "#1baf7a", "#b4b2a9"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
CC = {"Mitochondrion": "#eb6834", "ER / nuclear envelope": "#1baf7a", "Plasma membrane / junction": "#eda100",
      "Cytoskeleton / centrosome": "#e87ba4", "Cytosol / RNA granules": "#6250d6", "Nucleus": "#2a78d6",
      "Nucleolus": "#008300"}
REFS = [("UniProt", "agrees_uniprot", "uniprot_coarse", DARK), ("HPA (E/S)", "agrees_HPA_enhanced_supported", "HPA_location",
                                                                  GREEN),
        ("Human Cell Map", "agrees_HCM", "HCM_localization", ORANGE)]
K_USED = 20


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.4, length=2, width=0.5)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)


def truth_sets(d, col):
    if col == "uniprot_coarse":
        return [set(str(t).split(";")) if isinstance(t, str) and t else set() for t in d[col]]
    if col == "HPA_location":
        ok = d.HPA_reliability.isin(["Enhanced", "Supported"])
        return [coarse_set(t) if o else set() for t, o in zip(d[col], ok)]
    return [coarse_set(t) for t in d[col]]


def agree_with_baseline(d, agree_col, truth_col):
    """Observed agreement (mean of the map's agrees_* column) and exact permutation baseline."""
    obs = d[agree_col].dropna()
    if len(obs) < 10:
        return np.nan, np.nan, len(obs)
    sub = d.loc[obs.index]
    sets = truth_sets(sub, truth_col)
    f_pred = sub.predicted_compartment.value_counts(normalize=True)
    base = sum(f * np.mean([c in s for s in sets]) for c, f in f_pred.items())
    return obs.astype(float).mean(), base, len(obs)


def main():
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    ks = pd.read_csv(f"{PM}/k_sweep.tsv", sep="\t")
    rec = pd.read_csv(f"{PM}/stability/component_recovery.tsv", sep="\t")
    ps = pd.read_csv(f"{PM}/stability/prey_stability.tsv", sep="\t")
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t")
    ni = pd.read_csv(f"{PM}/integration_gain/proteins_needing_integration.tsv", sep="\t").set_index("prey")
    nh = pd.read_csv(f"{PM}/sensitivity_without_HCM_projects/protein_localization_predictions.tsv", sep="\t")

    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=1.45, left=0.08, right=0.98, top=0.95, bottom=0.1,
                          width_ratios=[1, 1.35, 0.9], height_ratios=[1, 1.05])

    # a  choice of k
    ax = fig.add_subplot(gs[0, 0])
    for col, lab, c in (("uniprot_crossfit", "agreement with UniProt", DARK), ("hpa", "agreement with HPA", GREEN),
                        ("stability_ARI", "stability (ARI, refits)", ORANGE)):
        ax.plot(ks.k, ks[col], "-o", color=c, ms=2.8, lw=1.1, label=lab)
    ax.axvline(K_USED, color=MUTED, ls="--", lw=0.6)
    ax.text(K_USED + 0.6, 1.03, "k used", fontsize=4.8, color=INK2)
    ax.set_xticks(ks.k)
    ax.set_ylim(0.4, 1.05)
    ax.set_xlabel("Number of neighbourhoods (k)", fontsize=5.6, color=INK2)
    ax.set_ylabel("Agreement or stability", fontsize=5.6, color=INK2)
    ax.legend(fontsize=4.6, frameon=False, loc="lower left")
    ax.set_title("a  Choice of k", **TL)
    style(ax)

    # b  neighbourhood recovery
    ax = fig.add_subplot(gs[0, 1:])
    r = rec.sort_values(["recovery_rate", "median_cosine"])
    y = np.arange(len(r))
    ax.barh(y, r.recovery_rate * 100, 0.7, color=[CC.get(c, GREY) for c in r.compartment], lw=0)
    for yi, (rr, mc) in zip(y, zip(r.recovery_rate, r.median_cosine)):
        ax.text(rr * 100 + 1, yi, f"{mc:.2f}", va="center", fontsize=4.5, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{n.replace(', channel baits', '')} ({c})" for n, c in zip(r.neighbourhood, r.component)],
                       fontsize=4.5)
    ax.set_xlim(0, 150)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Refits on 80% of baits in which the neighbourhood is recovered (%; cosine ≥ 0.7)\n"
                  "label: median cosine to the map component", fontsize=5.4, color=INK2)
    seen = list(dict.fromkeys(r.compartment[::-1]))
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=CC.get(c, GREY), label=c) for c in seen], fontsize=4.5, frameon=False,
              loc="lower right", title="compartment", title_fontsize=4.6, borderaxespad=0.2)
    ax.set_title(f"b  Recovery of the {len(r)} neighbourhoods", **TL)
    style(ax, "x")

    # c  protein stability by tier
    ax = fig.add_subplot(gs[1, 0])
    tiers = ["High", "Medium", "Low"]
    data = [ps.loc[ps.confidence == t, "compartment_stability"].dropna().values * 100 for t in tiers]
    bp = ax.boxplot(data, positions=range(3), widths=0.55, whis=(5, 95), showfliers=False, patch_artist=True,
                    medianprops=dict(color=INK, lw=0.9), whiskerprops=dict(color=MUTED, lw=0.5),
                    capprops=dict(color=MUTED, lw=0.5), boxprops=dict(lw=0))
    for patch, c in zip(bp["boxes"], [DARK, "#5b8fd0", "#b3cbea"]):
        patch.set_facecolor(c)
    for i, dd in enumerate(data):
        ax.text(i, 104, f"{np.median(dd):.0f}%\n(n={len(dd):,})", ha="center", fontsize=4.4, color=INK2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(tiers, fontsize=5.4)
    ax.set_ylim(0, 118)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Confidence tier", fontsize=5.6, color=INK2)
    ax.set_ylabel("Refits keeping the protein's compartment (%)", fontsize=5.6, color=INK2)
    ax.set_title("c  Protein-level stability", **TL)
    ax.text(0.5, 1.0, "median (n proteins)", transform=ax.transAxes, ha="center", fontsize=4.4, color=MUTED)
    style(ax)

    # d  validation by subset
    hm = d[d.confidence.isin(["High", "Medium"])].set_index("protein")
    hm["needs_integration"] = ni.needs_integration.reindex(hm.index).fillna(False).astype(bool)
    nhm = nh[nh.confidence.isin(["High", "Medium"])].set_index("protein")
    subsets = [("all", hm), ("not in Human Cell Map", hm[~hm.in_HumanCellMap]),
               ("placed only by integration", hm[hm.needs_integration]),
               ("poorly characterised", hm[hm.poorly_characterised]),
               ("no UniProt location", hm[hm.no_UniProt_location]),
               ("map without HCM data", nhm)]
    rows = []
    for name, sd in subsets:
        for ref, acol, tcol, _ in REFS:
            o, b, n = agree_with_baseline(sd, acol, tcol)
            rows.append(dict(subset=name, reference=ref, n=n, agreement=o, baseline=b))
    vt = pd.DataFrame(rows)
    ax = fig.add_subplot(gs[1, 1:])
    xs = np.arange(len(subsets))
    for j, (ref, _, _, c) in enumerate(REFS):
        q = vt[vt.reference == ref].set_index("subset").reindex([s for s, _ in subsets])
        x = xs + (j - 1) * 0.26
        ax.bar(x, q.agreement * 100, 0.24, color=c, label=ref, lw=0)
        ax.hlines(q.baseline * 100, x - 0.12, x + 0.12, color=INK, lw=1.0)
        for xi, (a_, n_) in zip(x, zip(q.agreement, q.n)):
            if pd.notna(a_):
                ax.text(xi, a_ * 100 + 1.5, f"{a_ * 100:.0f}", ha="center", fontsize=4.2, color=INK)
                ax.text(xi, 2, f"{n_:,}", ha="center", fontsize=3.6, color="white", rotation=90, va="bottom")
            else:
                ax.text(xi, 2, "n/a", ha="center", fontsize=3.8, color=INK2, rotation=90, va="bottom")
    ax.set_xticks(xs)
    ax.set_xticklabels([s for s, _ in subsets], fontsize=5.0, rotation=20, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 115)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Agreement, High + Medium (%)", fontsize=5.6, color=INK2)
    ax.legend(fontsize=4.6, frameon=False, loc="upper right", ncol=3, bbox_to_anchor=(1.0, 1.02))
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        ax.text(0.01, 0.92, "black lines: permuted baseline; white numbers: proteins with a reference annotation",
                transform=ax.transAxes, fontsize=4.5, color=INK2, va="top")
    ax.set_title("d  Validation by subset", **TL)
    style(ax)

    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_map_construction.{ext}", dpi=300)
    with pd.ExcelWriter(f"{FIG}/SuppFig_map_construction_source_data.xlsx") as xw:
        ks.to_excel(xw, sheet_name="a_k_sweep", index=False)
        rec.to_excel(xw, sheet_name="b_recovery", index=False)
        ps.groupby("confidence").compartment_stability.describe().to_excel(xw, sheet_name="c_protein_stability")
        vt.to_excel(xw, sheet_name="d_validation_by_subset", index=False)
    print(vt.round(3).to_string(index=False))
    print(ks.round(3).to_string(index=False))
    print(f"{FIG}/SuppFig_map_construction.png")


if __name__ == "__main__":
    if "--force" not in sys.argv:
        sys.exit(f"SUPERSEDED by supp_map_nm.py (Nature Methods style, 2026-11-13); run with --force to redraw the old pages")
    main()
