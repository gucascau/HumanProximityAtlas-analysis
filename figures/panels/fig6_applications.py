#!/usr/bin/env python3
"""Main Fig. 6 (layer order, 2026-11-14) - applications: disease genes and querying new data.
 a  disease gene sets concentrate in neighbourhoods (strongest adjusted odds ratio per Mendelian disease group / cancer set)
 b  map neighbours predict disease genes (ROC AUC; tick = 95th percentile of bait-count-matched random sets)
 c  top candidates outside known disease complexes, with their closest known disease genes on the map
 d  WT1 query workflow (map rebuilt without WT1)
 e  WT1 partners by held-out neighbourhood
 f  WT1 bait placed on the held-out map
 g  nearest atlas baits by partner overlap
Panels from layered_panels.py (old Fig. 5d-f and old Fig. 7a-d); the WT1 partner network (old Fig. 7e) is
Supplementary Fig. 11 (SuppFig_wt1_network).
Output: Results/BaitInteractomes/figures/Fig6_main.{pdf,png}, Fig6_panels/, Fig6_main_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import layered_panels as lp  # noqa: E402

nm = lp.nm


def main():
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 200 * nm.MM))
    g1 = fig.add_gridspec(1, 3, left=0.235, right=0.95, top=0.95, bottom=0.6, width_ratios=[0.7, 0.7, 1.25],
                          wspace=1.3)
    ax_a, ax_b, ax_c = (fig.add_subplot(g1[i]) for i in range(3))
    ax_d = fig.add_axes([0.04, 0.42, 0.935, 0.1])
    g3 = fig.add_gridspec(1, 3, left=0.2, right=0.985, top=0.33, bottom=0.07, width_ratios=[1.1, 0.8, 0.7],
                          wspace=0.95)
    ax_e, ax_f, ax_g = (fig.add_subplot(g3[i]) for i in range(3))
    src = {"a_enrichment": lp.disease_enrichment(ax_a), "b_auc": lp.disease_auc(ax_b),
           "c_candidates": lp.disease_candidates(ax_c), "d_wt1_workflow": lp.wt1_workflow(ax_d),
           "e_wt1_neighbourhoods": lp.wt1_enrichment(ax_e), "f_wt1_placement": lp.wt1_placement(ax_f),
           "g_wt1_nearest_baits": lp.wt1_nearest(ax_g)}
    for ax, ch, dx, dy in ((ax_a, "a", -0.225, 0.03), (ax_b, "b", -0.2, 0.03), (ax_c, "c", -0.04, 0.03),
                           (ax_d, "d", -0.03, 0.012), (ax_e, "e", -0.165, 0.035), (ax_f, "f", -0.17, 0.035),
                           (ax_g, "g", -0.09, 0.035)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/Fig6_main.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f, "g": ax_g},
                   f"{lp.FIG}/Fig6_panels", "Fig6")
    with pd.ExcelWriter(f"{lp.FIG}/Fig6_main_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k, index=False)
    print(f"{lp.FIG}/Fig6_main.pdf")


if __name__ == "__main__":
    main()
