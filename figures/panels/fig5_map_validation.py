#!/usr/bin/env python3
"""Main Fig. 5 (layer order, 2026-11-14) - the proximity map and its validation.
 a  proximity map (t-SNE of NMF weights) coloured by compartment, with the 20 neighbourhoods (key below)
 b  agreement with UniProt (cross-fitted), HPA imaging and the Human Cell Map by confidence tier vs permuted
 c  coverage: mapped, high/medium, not in the Human Cell Map, integration only, no UniProt location, poorly characterised
 d  temporal hold-out design (map rebuilt from pre-2023 data, tested on later comparisons)
 e  test 1 per comparison: bound when the predicted compartment matches vs differs
 f  test 1 by type of prediction (Mantel-Haenszel odds ratio, 95% CI); predictions contradicting UniProt do not replicate
 g  test 2: baits never profiled before, placed by the training map
Panels from layered_panels.py (old Fig. 5a-c and old Fig. 6a-d). h,i: organelle-IP map (Hein 2025) coloured by the authors' labels and by atlas compartments; proteins without a
UniProt location vs chance (Extended Data Fig. 8a,d). Old 6e-g (HPA by tier, STRING, AlphaFold) are in
Supplementary Fig. 7 (SuppFig_validation).
Output: Results/BaitInteractomes/figures/Fig5_main.{pdf,png}, Fig5_panels/, Fig5_main_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import layered_panels as lp  # noqa: E402

nm = lp.nm


def main():
    H = 222                                              # figure height (mm)
    yb = lambda top, bot: (1 - bot / H, (bot - top) / H)  # noqa: E731  (mm from top -> axes bottom, height)
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, H * nm.MM))
    g = fig.add_gridspec(2, 2, left=0.03, right=0.98, top=1 - 5 / H, bottom=1 - 88 / H, width_ratios=[2.05, 1],
                         height_ratios=[1.6, 0.62], wspace=0.28, hspace=0.22)
    ax_a, ax_k, ax_b, ax_c = (fig.add_subplot(g[0, 0]), fig.add_subplot(g[1, 0]), fig.add_subplot(g[0, 1]),
                              fig.add_subplot(g[1, 1]))
    ax_d = fig.add_axes([0.03, yb(100, 113)[0], 0.94, yb(100, 113)[1]])
    ax_e = fig.add_axes([0.25, yb(123, 152)[0], 0.38, yb(123, 152)[1]])
    ax_f = fig.add_axes([0.82, yb(123, 152)[0], 0.16, yb(123, 152)[1]])
    ax_h = fig.add_axes([0.03, yb(170, 210)[0], 0.28, yb(170, 210)[1]])
    ax_h2 = fig.add_axes([0.33, yb(170, 210)[0], 0.28, yb(170, 210)[1]])
    ax_i = fig.add_axes([0.73, yb(176, 204)[0], 0.255, yb(176, 204)[1]])
    src = {"a_map": lp.map_tsne(ax_a, ax_k), "b_validation": lp.map_validation(ax_b), "c_coverage": lp.map_coverage(ax_c),
           "d_design": lp.holdout_timeline(ax_d), "e_test1": lp.holdout_forest_simple(ax_e),
           "f_new_baits": lp.holdout_new_baits_simple(ax_f),
           "g_organelleIP_maps": lp.hein_umaps(ax_h, ax_h2), "h_organelleIP_no_UniProt": lp.hein_unannotated(ax_i)}
    for ax, ch, dx, dy in ((ax_a, "a", -0.02, 0.008), (ax_b, "b", -0.07, 0.012), (ax_c, "c", -0.17, 0.008),
                           (ax_d, "d", -0.0, 0.005), (ax_e, "e", -0.22, 0.02), (ax_f, "f", -0.07, 0.02),
                           (ax_h, "g", -0.02, 0.0), (ax_i, "h", -0.065, 0.02)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/Fig5_main.{ext}", dpi=300)
    import glob
    for f in glob.glob(f"{lp.FIG}/Fig5_panels/Fig5*"):
        os.remove(f)
    nm.save_panels(fig, {"a": [ax_a, ax_k], "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f,
                         "g": [ax_h, ax_h2], "h": ax_i}, f"{lp.FIG}/Fig5_panels", "Fig5")
    with pd.ExcelWriter(f"{lp.FIG}/Fig5_main_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=k in ("a_map", "c_coverage"))
    print(f"{lp.FIG}/Fig5_main.pdf")


if __name__ == "__main__":
    main()
