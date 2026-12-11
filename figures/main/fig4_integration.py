#!/usr/bin/env python3
"""Main Fig. 4 (2026-11-16 restructure) - cross-study integration improves spatial mapping and expands coverage.
 a  integrated proximity map: t-SNE of 7,023 proteins coloured by compartment; numbers = the 20 neighbourhoods (key)
 b  benchmark design: Human Cell Map projects excluded; the same matrix for every method; references
 c  integrated minus best-single-project agreement on the same proteins (Human Cell Map, HPA)
 d  coverage and agreement as projects accumulate (random subsets)
 e  NMF versus simpler methods on the same matrix: agreement above chance against coverage; diamonds = NMF tiers
 f  Human Cell Map versus the atlas against HPA imaging: shared proteins, atlas High + Medium, proteins the Human Cell
    Map does not localize
Panels: layered_panels.map_tsne (former Fig. 5a), integration_panels (former Extended Data Fig. 9a,f,d,b,g).
Output: Results/BaitInteractomes/figures/Fig4_integration.{pdf,png}, _source_data.xlsx, Fig4_integration_panels/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import integration_panels as ip  # noqa: E402
import layered_panels as lp  # noqa: E402

nm = lp.nm


def main():
    K = 0.92 if os.environ.get("NMSTYLE") else 1.0   # compact layout in the NMstyle pilot
    H = 236 * K
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, H * nm.MM))
    A = lambda x0, top, w, bot: fig.add_axes([x0, 1 - bot * K / H, w, (bot - top) * K / H])  # noqa: E731
    ax_a = A(0.01, 4, 0.60, 84)
    ax_k = A(0.63, 8, 0.36, 82)
    ax_b = A(0.03, 93, 0.94, 113)
    ax_c = A(0.15, 128, 0.30, 172)
    ax_d = A(0.58, 128, 0.40, 172)
    ax_e = [A(0.075, 188, 0.20, 218), A(0.34, 188, 0.20, 218)]
    ax_f = A(0.67, 188, 0.32, 218)

    src = {"a_map": lp.map_tsne(ax_a, ax_k)}
    # single-column neighbourhood key (the two-column key of the former Fig. 5 does not fit beside the map)
    ax_k.cla()
    ax_k.axis("off")
    comps = pd.read_csv(f"{lp.PM}/nmf_components.tsv", sep="\t").set_index("component")
    for i, k in enumerate(comps.index):
        ax_k.text(0, 1 - i / len(comps), f"{k:>2}  {comps.loc[k, 'neighbourhood']}", fontsize=5.2, color=lp.INK2,
                  va="top", transform=ax_k.transAxes)
    src["b_design"] = ip.design(ax_b)
    src["c_integration_gain"] = ip.gain(ax_c)
    src["d_adding_projects"] = ip.subsampling(ax_d)
    src["e_methods"] = ip.curves(ax_e, legend_ax=ax_e[0], legend_anchor=(-0.05, -0.34))
    src["f_hcm_vs_atlas"] = ip.hcm_vs_atlas(ax_f)

    for ax, ch, dx, dy in ((ax_a, "a", -0.0, 0.0), (ax_b, "b", -0.02, 0.006), (ax_c, "c", -0.13, 0.02),
                           (ax_d, "d", -0.07, 0.02), (ax_e[0], "e", -0.065, 0.015), (ax_f, "f", -0.06, 0.015)):
        nm.letter(fig, ax, ch, dx=dx, dy=dy)
    for ext in ("pdf", "png"):
        fig.savefig(f"{lp.FIG}/Fig4_integration.{ext}", dpi=300)
    nm.save_panels(fig, {"a": [ax_a, ax_k], "b": ax_b, "c": ax_c, "d": ax_d, "e": ax_e, "f": ax_f},
                   f"{lp.FIG}/Fig4_integration_panels", "Fig4")
    with pd.ExcelWriter(f"{lp.FIG}/Fig4_integration_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=k == "a_map")
    print(f"{lp.FIG}/Fig4_integration.pdf")


if __name__ == "__main__":
    main()
