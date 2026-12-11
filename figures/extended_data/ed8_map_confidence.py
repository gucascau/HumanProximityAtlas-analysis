#!/usr/bin/env python3
"""Extended Data Fig. 8 (2026-11-16 restructure) - confidence of map assignments and further integration analyses.
 a  agreement with UniProt (cross-fitted), HPA imaging and the Human Cell Map by confidence tier vs permuted
 b  coverage: mapped, high/medium, not in the Human Cell Map, integration only, no UniProt location, poorly characterised
 c  temporal transfer: maps trained on pre-2023 projects, integrated vs best single project, predicting later baits
 d  integration-only proteins (no single project binds them with >= 2 baits): integrated vs best-single-project
    prediction on the same proteins (Human Cell Map, HPA)
 e  size-matched maps (2026-12-10): many studies vs few large studies at the same bait number (NMF): proteins placed
    and paired agreement difference (size_matched_benchmark.py part B)
c and d swapped on 2026-12-10 so that panels follow first citation in the Results.
Panels: layered_panels.map_validation / map_coverage (former Fig. 5b,c); integration_panels (former ED Fig. 9c,e).
Output: Results/BaitInteractomes/figures/ED_map_confidence.{pdf,png}, _source_data.xlsx, ED_map_confidence_panels/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import integration_panels as ip  # noqa: E402
import layered_panels as lp  # noqa: E402

nm = lp.nm


def main():
    H = 170
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, H * nm.MM))
    A = lambda x0, top, w, bot: fig.add_axes([x0, 1 - bot / H, w, (bot - top) / H])  # noqa: E731
    ax_a = A(0.07, 8, 0.36, 52)
    ax_b = A(0.68, 10, 0.29, 50)
    ax_c = A(0.12, 70, 0.33, 108)
    ax_d = [A(0.60, 70, 0.17, 108), A(0.81, 70, 0.17, 108)]
    ax_e = [A(0.07, 126, 0.36, 160), A(0.60, 126, 0.37, 160)]
    src = {"a_validation_by_tier": lp.map_validation(ax_a), "b_coverage": lp.map_coverage(ax_b),
           "c_temporal_transfer": ip.temporal(ax_c), "d_integration_only": ip.integration_only(ax_d),
           "e_size_matched": ip.size_matched(ax_e)}
    ax_d[1].set_ylabel("")
    for ax, ch, dx, dy in ((ax_a, "a", -0.06, 0.02), (ax_b, "b", -0.17, 0.02), (ax_c, "c", -0.11, 0.02),
                           (ax_d[0], "d", -0.06, 0.02), (ax_e[0], "e", -0.06, 0.02)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/ED_map_confidence.{ext}", dpi=300)
    nm.save_panels(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e}, f"{lp.FIG}/ED_map_confidence_panels", "ED8")
    with pd.ExcelWriter(f"{lp.FIG}/ED_map_confidence_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=k == "b_coverage")
    print(f"{lp.FIG}/ED_map_confidence.pdf; integration-only proteins: {ip.n_integration_only()}")


if __name__ == "__main__":
    main()
