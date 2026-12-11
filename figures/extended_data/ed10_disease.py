#!/usr/bin/env python3
"""Extended Data Fig. 10 (2026-11-16 restructure) - disease genes converge on proximity neighbourhoods.
 a  disease gene sets concentrate in neighbourhoods (strongest adjusted odds ratio per Mendelian group / cancer set)
 b  map neighbours predict disease genes (ROC AUC; tick = 95th percentile of bait-count-matched random sets)
 c  top candidates outside known disease complexes, with their closest known disease genes on the map
Panels from layered_panels.py (former Fig. 6a-c).
Output: Results/BaitInteractomes/figures/ED_disease.{pdf,png}, _source_data.xlsx, ED_disease_panels/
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
    fig = plt.figure(figsize=(183 * nm.MM, 82 * nm.MM))
    g = fig.add_gridspec(1, 3, left=0.235, right=0.95, top=0.92, bottom=0.13, width_ratios=[0.7, 0.7, 1.25],
                         wspace=1.3)
    ax_a, ax_b, ax_c = (fig.add_subplot(g[i]) for i in range(3))
    src = {"a_enrichment": lp.disease_enrichment(ax_a), "b_auc": lp.disease_auc(ax_b),
           "c_candidates": lp.disease_candidates(ax_c)}
    for ax, ch, dx, dy in ((ax_a, "a", -0.225, 0.04), (ax_b, "b", -0.2, 0.04), (ax_c, "c", -0.04, 0.04)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/ED_disease.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c}, f"{lp.FIG}/ED_disease_panels", "ED10")
    with pd.ExcelWriter(f"{lp.FIG}/ED_disease_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k, index=False)
    print(f"{lp.FIG}/ED_disease.pdf")


if __name__ == "__main__":
    main()
