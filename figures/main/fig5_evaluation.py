#!/usr/bin/env python3
"""Main Fig. 5 (2026-11-16 restructure) - independent evaluations assess spatial assignments and their limits.
 a  temporal hold-out design: training atlas (pre-2023) -> rebuilt map -> tests 1-3 on later comparisons
 b  test 1 by type of prediction (Mantel-Haenszel odds ratio, 95% CI; n comparisons): all, High/Medium, supported by
    UniProt or HCM, new (orange), no UniProt location, contradicts UniProt (orange), baits never profiled before
 c  test 2: new baits placed in their UniProt / HPA compartment, vs permuted (per-compartment: Supplementary Fig. 7c)
Panels a,b = former Fig. 6a,c (2026-11-14; layered_panels.holdout_design/holdout_forest); c = holdout_new_baits_simple.
 d  organelle-IP map (Hein et al. 2025, UMAP) coloured by the authors' labels and by atlas compartments
 e  organelle-IP agreement by atlas confidence, with UniProt on the same proteins
 f  organelle-IP agreement for proteins without a UniProt location, vs permuted
 g  HPA immunofluorescence and OpenCell live-cell imaging by confidence tier, all assignments vs new assignments
    (compartment supported by neither UniProt nor the Human Cell Map); dash = permuted baseline within tier and group
Panels a-e from layered_panels.py (former Fig. 5d-h); f from hpa_concordance / opencell_validation outputs (HPA new
assignments computed here with the same rule: all reliability grades, 500 permutations within tier).
Output: Results/BaitInteractomes/figures/Fig5_evaluation.{pdf,png}, _source_data.xlsx, Fig5_evaluation_panels/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import layered_panels as lp  # noqa: E402
import proximity_map as pm  # noqa: E402

nm = lp.nm
IN = pm.IN
TIERS = ["High", "Medium", "Low"]
ORANGE = "#D55E00"
RNG = np.random.default_rng(5)


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def hpa_table():
    """HPA agreement by tier for all and new assignments (all reliability grades), permuted within tier/group."""
    p = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t")
    p = p[p.confidence.isin(TIERS)].copy()
    p["hpa"] = p.HPA_location.map(pm.coarse_set)
    p = p[p.hpa.map(len) > 0]
    p["new"] = ~((p.agrees_uniprot == True) | (p.agrees_HCM == True))  # noqa: E712
    rows = []
    for grp, m in (("all", np.ones(len(p), bool)), ("new assignments", p.new.values)):
        for t in TIERS:
            s = p[m & (p.confidence == t).values]
            pred, ref = s.predicted_compartment.values, s.hpa.values
            k = int(sum(a in b for a, b in zip(pred, ref)))
            n = len(s)
            base = np.mean([np.mean([a in b for a, b in zip(RNG.permutation(pred), ref)]) for _ in range(500)])
            lo, hi = wilson(k, n)
            rows.append(dict(reference="HPA", group=grp, confidence=t, n=n, agreement=k / n, lo=lo, hi=hi,
                             baseline=base))
    return pd.DataFrame(rows)


def imaging_panel(axes):
    h = hpa_table()
    o = pd.read_csv(f"{IN}/opencell_validation/by_confidence.tsv", sep="\t")
    o = o[(o.opencell_grades == "all grades") & o.group.isin(["all", "new assignments"])].assign(reference="OpenCell")
    tab = pd.concat([h, o[h.columns]], ignore_index=True)
    for ax, ref in zip(axes, ["HPA", "OpenCell"]):
        x = np.arange(3)
        for grp, off, col, lab in (("all", -0.14, nm.NAVY[3], "All assignments"),
                                   ("new assignments", 0.14, ORANGE, "New assignments")):
            d = tab[(tab.reference == ref) & (tab.group == grp)].set_index("confidence").loc[TIERS]
            ax.errorbar(x + off, d.agreement * 100, yerr=[(d.agreement - d.lo) * 100, (d.hi - d.agreement) * 100],
                        fmt="o", color=col, ms=3.2, lw=0.8, capsize=0, label=lab)
            ax.hlines(d.baseline * 100, x + off - 0.11, x + off + 0.11, color=nm.INK, lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(TIERS, fontsize=5.5)
        ax.set_xlim(-0.5, 2.5)
        ax.set_ylim(0, 100)
        ax.text(0.5, 1.02, f"{ref} imaging", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8,
                color=nm.INK)
        ax.set_xlabel("Confidence", fontsize=5.8)
        nm.clean(ax)
    axes[0].set_ylabel("Agrees with imaging (%)")
    axes[1].set_yticklabels([])
    from matplotlib.lines import Line2D
    h_, l_ = axes[0].get_legend_handles_labels()
    h_.append(Line2D([], [], color=nm.INK, lw=0.8))
    l_.append("Permuted baseline")
    axes[1].legend(h_, l_, fontsize=5.0, frameon=False, loc="center left", bbox_to_anchor=(1.03, 0.5),
                   handletextpad=0.3, handlelength=1.0, borderaxespad=0.0)
    return tab


def main():
    K = 0.92 if os.environ.get("NMSTYLE") else 1.0   # compact layout in the NMstyle pilot
    H = 232 * K
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, H * nm.MM))
    A = lambda x0, top, w, bot: fig.add_axes([x0, 1 - bot * K / H, w, (bot - top) * K / H])  # noqa: E731
    ax_a = A(0.10, 4, 0.80, 50)
    ax_b = A(0.21, 62, 0.46, 110)
    ax_c = A(0.81, 64, 0.17, 108)
    ax_d = [A(0.03, 128, 0.28, 168), A(0.33, 128, 0.28, 168)]
    ax_e = A(0.74, 132, 0.24, 168)
    ax_f = A(0.07, 188, 0.24, 222)
    ax_g = [A(0.44, 188, 0.19, 222), A(0.655, 188, 0.19, 222)]
    src = {"a_design": lp.holdout_design(ax_a), "b_test1": lp.holdout_forest(ax_b),
           "c_new_baits": lp.holdout_new_baits_simple(ax_c), "d_organelleIP_maps": lp.hein_umaps(*ax_d),
           "e_organelleIP_by_tier": lp.hein_agreement(ax_e), "f_organelleIP_no_UniProt": lp.hein_unannotated(ax_f, colour="#d3d1c7"),
           "g_imaging_by_tier": imaging_panel(ax_g)}
    for ax, ch, dx, dy in ((ax_a, "a", -0.07, 0.0), (ax_b, "b", -0.17, 0.02), (ax_c, "c", -0.07, 0.02),
                           (ax_d[0], "d", -0.02, 0.0), (ax_e, "e", -0.065, 0.02), (ax_f, "f", -0.065, 0.02),
                           (ax_g[0], "g", -0.065, 0.02)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/Fig5_evaluation.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f, "g": ax_g},
                   f"{lp.FIG}/Fig5_evaluation_panels", "Fig5")
    with pd.ExcelWriter(f"{lp.FIG}/Fig5_evaluation_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=False)
    print(f"{lp.FIG}/Fig5_evaluation.pdf")


if __name__ == "__main__":
    main()
