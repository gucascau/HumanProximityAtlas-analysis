#!/usr/bin/env python
"""Extended Data figure (merged): orthogonal validation of the proximity atlas with HEK293T organelle-IP proteomics
and coronavirus-induced relocalisation (Hein, Peng et al., Cell 2025). Nature Methods style.

 a  the authors' uninfected organelle map, one mini-map per atlas compartment (High/Medium confidence) + the authors'
    labels as reference; under each map, % of those proteins with the matching organelle-IP label
 b  agreement with the organelle-IP labels by atlas confidence; UniProt on the same proteins. Source data also give the
    High/Medium proteins whose atlas compartment differs from UniProt: organelle-IP label = UniProt vs = atlas
 c  pair similarity: AUROC of organelle-IP profile correlation for same-group pairs (CORUM = positive control)
 d  proteins without a UniProt location: agreement vs label-permutation chance
 e  trajectories of confirmed relocations (uninfected -> infected map position), coloured by atlas prediction
 f  Sankey of pre- -> post-infection compartment; ribbons by atlas prediction
 g  destination predicted (atlas top / top two / runner-up; UniProt, HPA) vs expected (permuted within origin)
Inputs: hein2025_validation.py outputs, ED_hein2025_validation_stats.tsv (fig_hein2025_validation.py),
        Hein Supplementary Table 7, proximity_map outputs
Output: Results/BaitInteractomes/figures/ED_hein2025.{pdf,png} + ED_hein2025_source_data.xlsx
Usage: python -I fig_ED_hein2025.py   (run fig_hein2025_validation.py first)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig_hein2025_remodeling as fr  # noqa: E402
import fig_hein2025_validation as fv  # noqa: E402
import hein2025_validation as hv  # noqa: E402

ed, NAVY, INK, INK2, MM, KEY = fv.ed, fv.NAVY, fv.INK, fv.INK2, fv.MM, fv.KEY
GREY, GREY_D, BG = fv.GREY, fv.GREY_D, fr.BG
CCOL, SHORT8, CSHORT = fr.CCOL, fr.SHORT8, fr.CSHORT
NUC, NO, CYTO, PM, ER, MITO, CSK = fr.NUC, fr.NO, fr.CYTO, fr.PM, fr.ER, fr.MITO, fr.CSK
C_TOP, C_RUN, C_NO = fr.C_TOP, fr.C_RUN, "#c9c8c2"
FIG = fv.FIG


def main():
    atlas, inf, mv = fr.load()
    st = pd.read_csv(f"{FIG}/ED_hein2025_validation_stats.tsv", sep="\t")
    a1 = pd.read_csv(f"{hv.OUT}/A1_agreement_with_Hein_labels.tsv", sep="\t").set_index("atlas_confidence")
    a2 = pd.read_csv(f"{hv.OUT}/A2_pair_similarity.tsv", sep="\t")
    hm = atlas[atlas.confidence.isin(["High", "Medium"])].predicted_compartment
    m = inf.join(hm.rename("atlas_comp"), how="left")
    m["hein"] = m.low_resolution_annotation_uninfected.map(hv.LOWRES2COARSE)
    match = {}
    for c in [NUC, NO, CYTO, PM, ER, MITO, CSK]:
        q = m[(m.atlas_comp == c) & m.hein.notna()]
        match[c] = (len(q), (q.hein == fv.fold(c)).mean())

    with plt.rc_context():
        ed.nm_rc()
        fig = plt.figure(figsize=(183 * MM, 200 * MM))
        gs = fig.add_gridspec(3, 3, hspace=0.55, wspace=0.62, left=0.075, right=0.975, top=0.95, bottom=0.05,
                              height_ratios=[1.15, 1, 1])

        # a  small multiples
        sub = gs[0, :].subgridspec(2, 4, wspace=0.05, hspace=0.42)
        axa = None
        for k, c in enumerate([NUC, NO, CYTO, PM, ER, MITO, CSK, "hein"]):
            ax = fig.add_subplot(sub[k // 4, k % 4])
            axa = axa or ax
            ax.scatter(m.UMAP_uninf_1, m.UMAP_uninf_2, s=0.15, color=BG, lw=0, rasterized=True)
            if c == "hein":
                for cc in [CYTO, NUC, PM, ER, MITO]:
                    q = m[m.hein == cc]
                    ax.scatter(q.UMAP_uninf_1, q.UMAP_uninf_2, s=0.25, color=CCOL[cc], lw=0, rasterized=True)
                ax.set_title("Organelle-IP labels\n(reference)", fontsize=5.5, pad=1.5, color=INK2, linespacing=1.15)
            else:
                q = m[m.atlas_comp == c]
                ax.scatter(q.UMAP_uninf_1, q.UMAP_uninf_2, s=0.6, color=CCOL[c], lw=0, rasterized=True)
                ax.set_title(f"{SHORT8[c]}\n({len(q):,})", fontsize=5.5, pad=1.5, color=INK, linespacing=1.15)
                ax.set_xlabel(f"{100 * match[c][1]:.0f}% match", fontsize=5.5, color=INK2, labelpad=1)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.set_aspect("equal", adjustable="box")

        # b  agreement by confidence
        axb = ax = fig.add_subplot(gs[1, 0])
        tiers = ["High", "Medium", "Low"]
        x = np.arange(len(tiers))
        ax.bar(x - 0.19, a1.loc[tiers, "atlas_agrees_Hein_pct_same_set"], 0.36, color=NAVY[3], lw=0, label="Atlas")
        ax.bar(x + 0.19, a1.loc[tiers, "UniProt_agrees_Hein_pct"], 0.36, color=GREY, lw=0, label="UniProt")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{t}\n({int(a1.loc[t, 'n_also_UniProt']):,})" for t in tiers])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Agreement with organelle-IP label (%)")
        ax.set_xlabel("Atlas confidence (n)")
        ax.legend(**{**KEY, "ncol": 2})
        ed.nm_style(ax)

        # c  pair AUROC
        axc = ax = fig.add_subplot(gs[1, 1])
        rows = [("CORUM complexes", a2[a2.labels.str.startswith("CORUM")].AUROC.iloc[0], GREY_D),
                ("Atlas neighbourhood", a2[a2.labels == "atlas_component"].AUROC.iloc[0], NAVY[3]),
                ("Atlas compartment", a2[(a2.labels == "atlas_compartment") &
                                         (a2.gene_set == "single UniProt class")].AUROC.iloc[0], NAVY[2]),
                ("UniProt compartment", a2[a2.labels == "uniprot_compartment"].AUROC.iloc[0], GREY)]
        y = np.arange(len(rows))[::-1]
        ax.barh(y, [r[1] - 0.5 for r in rows], left=0.5, color=[r[2] for r in rows], height=0.62, lw=0)
        for yi, r in zip(y, rows):
            ax.text(r[1] + 0.008, yi, f"{r[1]:.2f}", va="center", fontsize=5.5, color=INK)
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows])
        ax.set_xlim(0.5, 0.9)
        ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
        ax.set_xlabel("AUROC, same-group pairs\n(organelle-IP profile similarity)")
        ed.nm_style(ax)

        # d  unannotated proteins
        axd = ax = fig.add_subplot(gs[1, 2])
        c3 = st[st.panel == "c"].copy()
        c3["tier"] = c3.test.str.replace("unannotated, ", "")
        c3 = c3.set_index("tier").loc[["High", "Medium", "High + Medium"]]
        x = np.arange(len(c3))
        ax.bar(x, 100 * c3.observed, 0.6, color=[NAVY[3], NAVY[2], NAVY[3]], lw=0)
        ax.scatter(x, 100 * c3.expected, marker="_", s=110, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{'Both' if '+' in t else t}\n({int(r.n)})" for t, r in c3.iterrows()])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Agreement with organelle-IP label (%)")
        ax.set_xlabel("Atlas confidence (n), no UniProt location")
        ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Expected (permuted)")], **{**KEY, "ncol": 1})
        ed.nm_style(ax)

        # e  trajectories
        axe = ax = fig.add_subplot(gs[2, 0])
        ax.scatter(inf.UMAP_uninf_1, inf.UMAP_uninf_2, s=0.4, color=BG, lw=0, rasterized=True)
        for kind, col, z in [("none", C_NO, 2), ("runner", C_RUN, 3), ("top", C_TOP, 4)]:
            for _, r in mv[mv.pred == kind].iterrows():
                ax.add_patch(FancyArrowPatch((r.UMAP_uninf_1, r.UMAP_uninf_2), (r.UMAP_inf_1, r.UMAP_inf_2),
                                             arrowstyle="-|>", mutation_scale=4, lw=0.6 if kind == "top" else 0.4,
                                             color=col, zorder=z, shrinkA=0, shrinkB=0))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP 1 (uninfected → infected)")
        ax.set_ylabel("UMAP 2")
        ax.set_aspect("equal", adjustable="datalim")
        ed.nm_style(ax)
        ax.legend(handles=[Line2D([], [], color=C_TOP, lw=1, label="Atlas top"),
                           Line2D([], [], color=C_RUN, lw=1, label="Atlas runner-up"),
                           Line2D([], [], color=C_NO, lw=1, label="Not predicted")],
                  **{**KEY, "ncol": 3, "fontsize": 5, "columnspacing": 0.7})

        # f  Sankey
        axf = fig.add_subplot(gs[2, 1])
        fr.sankey(axf, mv)
        axf.legend(handles=[Patch(color=C_TOP, lw=0, label="Atlas top"), Patch(color=C_RUN, lw=0, label="Runner-up"),
                            Patch(color=fr.C_NO, lw=0, label="Not predicted")],
                   **{**KEY, "ncol": 3, "fontsize": 5, "columnspacing": 0.7})

        # g  quantification
        axg = ax = fig.add_subplot(gs[2, 2])
        names = ["Atlas top", "Atlas top two", "Atlas runner-up", "UniProt locations", "HPA locations"]
        d = st[st.panel == "d"].set_index("test").loc[names]
        x = np.arange(len(names))
        ax.bar(x, 100 * d.observed, 0.62, color=[NAVY[3], NAVY[3], NAVY[2], GREY, GREY], lw=0)
        ax.scatter(x, 100 * d.expected, marker="_", s=110, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(["Top", "Top\ntwo", "Runner-\nup", "UniProt", "HPA"])
        ax.text(1, -0.2, "Atlas", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.5,
                color=INK2)
        ax.set_ylim(0, 100)
        ax.set_ylabel(f"Destination predicted (%; n = {len(mv)})")
        ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Expected (permuted)")], **{**KEY, "ncol": 1})
        ed.nm_style(ax)

        for axx, letter, dx, dy in [(axa, "a", -0.05, 0.035), (axb, "b", -0.065, 0.045), (axc, "c", -0.135, 0.045),
                                    (axd, "d", -0.065, 0.045), (axe, "e", -0.045, 0.045), (axf, "f", -0.02, 0.045),
                                    (axg, "g", -0.065, 0.045)]:
            bb = axx.get_position()
            fig.text(bb.x0 + dx, min(bb.y1 + dy, 0.985), letter, fontsize=8, fontweight="bold", va="bottom")
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/ED_hein2025.{ext}", dpi=300)
        plt.close(fig)

    ex = pd.read_excel(f"{FIG}/Fig_hein2025_remodeling_source_data.xlsx", sheet_name="f_examples", index_col=0)
    with pd.ExcelWriter(f"{FIG}/ED_hein2025_source_data.xlsx") as xw:
        pd.DataFrame([(SHORT8[c], n, p) for c, (n, p) in match.items()],
                     columns=["atlas_compartment", "n_with_label", "match_fraction"]).to_excel(
            xw, sheet_name="a_match", index=False)
        m[["atlas_comp", "hein", "UMAP_uninf_1", "UMAP_uninf_2"]].to_excel(xw, sheet_name="a_map")
        a1.to_excel(xw, sheet_name="b_agreement")
        a3 = pd.read_csv(f"{hv.OUT}/A3_summary.tsv", sep="\t")      # proteins whose atlas compartment differs from UniProt
        a3 = a3[a3.type == "differs_from_UniProt"][["type", "n", "n_with_Hein_label", "Hein_label_equals_UniProt",
                                                  "Hein_label_equals_atlas"]]
        a3.insert(0, "atlas_confidence", "High+Medium")
        a3["neither"] = a3.n_with_Hein_label - a3.Hein_label_equals_UniProt - a3.Hein_label_equals_atlas
        a3.to_excel(xw, sheet_name="b_atlas_vs_UniProt_conflicts", index=False)
        cf = pd.read_csv(f"{hv.OUT}/A3_atlas_vs_uniprot.tsv", sep="\t")
        cf = cf[(cf.type == "differs_from_UniProt") & cf.Hein_label.notna()]
        cf[["protein", "confidence", "atlas", "uniprot", "Hein_label"]].to_excel(
            xw, sheet_name="b_conflict_proteins", index=False)
        a2.to_excel(xw, sheet_name="c_pairs", index=False)
        st.to_excel(xw, sheet_name="d_g_statistics", index=False)
        mv[["predicted_compartment", "runner", "confidence", "from", "to", "pred", "UMAP_uninf_1", "UMAP_uninf_2",
            "UMAP_inf_1", "UMAP_inf_2", "subcellular_remodeling_score"]].to_excel(xw, sheet_name="e_g_relocations")
        ex.to_excel(xw, sheet_name="examples")
    print({SHORT8[c]: (n, round(100 * p, 1)) for c, (n, p) in match.items()})
    print(f"{FIG}/ED_hein2025.pdf")


if __name__ == "__main__":
    main()
