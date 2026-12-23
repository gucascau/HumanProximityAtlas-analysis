#!/usr/bin/env python3
"""Numbered figure set in the layer order (2026-11-14; restructured 2026-11-16: 6 main, 10 ED; Supp renumbered 2026-12-10: 14 Supp; spatial PXD078037 figure dropped): toolkit (Figs 1-3), then the atlas by layer
experiments -> calls -> organisation -> map -> applications. Copies each figure (pdf, png, source data, single-panel
folder) from figures/ to figures/submission/ under its manuscript number and writes FIGURE_INDEX.tsv / .md
(number, title, layer, source file, generating script, previous number).
The working files in figures/ keep their descriptive names; only the copies carry numbers.
Usage: python3 make_figure_set.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import glob
import os
import shutil

import pandas as pd

FIG = _HPA_ROOT + "/Results/BaitInteractomes/figures" + ("_NMstyle" if __import__("os").environ.get("NMSTYLE") else "")   # NMstyle pilot set
OUT = f"{FIG}/submission"

# (number, file stem, title, layer, script, previous number)
SET = [
    ("Fig1", "Fig1_main", "A single calibrated pipeline for reanalysing public proximity-labelling data", "toolkit",
     "figures/main/fig1_pipeline.py", "Fig. 1"),
    ("Fig2", "Fig2_main", "ProxLabToolkit controls false calls and is as accurate as the leading methods", "toolkit",
     "figures/main/fig2_calibration_accuracy.py", "Fig. 2 + Fig. 3 (merged 2026-11-16)"),
    ("Fig3", "Fig4_main", "Independent studies contain conserved spatial information", "2 calls + 3 organisation",
     "figures/main/fig3_conserved_spatial_information.py", "Fig. 4"),
    ("Fig4", "Fig4_integration", "Cross-study integration improves spatial mapping and expands coverage", "3 map",
     "figures/main/fig4_integration.py", "Fig. 5a + ED Fig. 9a,b,d,f,g"),
    ("Fig5", "Fig5_evaluation", "Independent evaluations assess spatial assignments and their limits", "3 map",
     "figures/main/fig5_evaluation.py", "old 6a,c (11-14) + Fig. 5f,g,h + imaging by tier (new)"),
    ("Fig6", "Fig6_wt1_portal", "The atlas places new experiments: hold-out performance and a worked example (WT1)",
     "4 applications", "figures/main/fig6_query_wt1.py", "Fig. 6d-g + WT1 network (old Supp. Fig. 12, redrawn)"),
    ("ExtendedData_Fig1", "ED_collection", "The reprocessed collection", "1 experiments",
     "figures/extended_data/ed1_ed2_collection_calibration.py", "ED Fig. 1"),
    ("ExtendedData_Fig2", "ED_calibration", "Calibration in detail", "toolkit", "figures/extended_data/ed1_ed2_collection_calibration.py",
     "ED Fig. 2"),
    ("ExtendedData_Fig3", "ED_comparable_accuracy", "Further accuracy comparisons on real and spike-in data", "toolkit",
     "figures/extended_data/ed3_accuracy.py", "ED Fig. 3"),
    ("ExtendedData_Fig4", "ED_qc_sensitivity", "The real-data benchmark does not depend on the toolkit-based QC",
     "toolkit", "figures/extended_data/ed4_qc_sensitivity.py", "ED Fig. 8"),
    ("ExtendedData_Fig5", "ED_atlas_validation", "The reanalysis agrees with the original studies and independent "
     "references", "2 calls", "figures/extended_data/ed5_ed7_atlas_validation_organisation.py", "ED Fig. 4"),
    ("ExtendedData_Fig6", "ED_scoring_robustness", "The spatial result does not depend on the scoring method or the "
     "QC set", "2 calls", "figures/extended_data/ed6_scoring_robustness.py", "ED Fig. 7"),
    ("ExtendedData_Fig7", "ED_atlas_organisation", "Organisation of the atlas and sources of variation between studies",
     "3 organisation", "figures/extended_data/ed5_ed7_atlas_validation_organisation.py", "ED Fig. 5"),
    ("ExtendedData_Fig8", "ED_map_confidence", "Confidence of map assignments and further integration analyses",
     "3 map", "figures/extended_data/ed8_map_confidence.py", "Fig. 5b,c + ED Fig. 9c,e"),
    ("ExtendedData_Fig9", "ED_hein2025", "Orthogonal validation with organelle-IP proteomics and virus-induced "
     "relocalisation", "3 map", "figures/extended_data/ed9_organelle_ip.py", "ED Fig. 8"),
    ("ExtendedData_Fig10", "ED_disease", "Disease genes converge on proximity neighbourhoods", "4 applications",
     "figures/extended_data/ed10_disease.py", "Fig. 6a-c"),
    ("Supplementary_Fig1", "SuppFig_atlas_maps", "Maps of the atlas", "3 organisation",
     "figures/supplementary/supp1_2_3_atlas.py", "Supp. Fig. 1"),
    ("Supplementary_Fig2", "SuppFig_atlas_technology", "Labelling enzymes", "3 organisation",
     "figures/supplementary/supp1_2_3_atlas.py", "Supp. Fig. 2"),
    ("Supplementary_Fig3", "SuppFig_atlas_core", "Reproducible cores and broadly bound proteins", "3 organisation",
     "figures/supplementary/supp1_2_3_atlas.py", "Supp. Fig. 3"),
    ("Supplementary_Fig4", "SuppFig_map_neighbourhoods", "The 20 neighbourhoods of the proximity map", "3 map",
     "figures/supplementary/supp4_5_6_9_10_map_disease.py", "Supp. Fig. 4"),
    ("Supplementary_Fig5", "SuppFig_map_construction", "Construction, stability and validation of the map", "3 map",
     "figures/supplementary/supp4_5_6_9_10_map_disease.py", "Supp. Fig. 6"),
    ("Supplementary_Fig6", "SuppFig_map_examples", "Localizations of poorly characterised proteins", "3 map",
     "figures/supplementary/supp4_5_6_9_10_map_disease.py", "Supp. Fig. 5"),
    ("Supplementary_Fig7", "SuppFig_validation", "Independent validation: temporal hold-out, HPA, OpenCell, STRING",
     "3 map", "figures/supplementary/supp7_validation.py", "Supp. Fig. 9 (+ OpenCell g,h)"),
    ("Supplementary_Fig8", "SuppFig_graph_communities", "Graph-based communities reproduce the map neighbourhoods",
     "3 map", "figures/supplementary/supp8_graph_communities.py", "(new)"),
    ("Supplementary_Fig9", "SuppFig_disease_enrichment", "Disease gene sets across all neighbourhoods",
     "4 applications", "figures/supplementary/supp4_5_6_9_10_map_disease.py", "Supp. Fig. 8"),
    ("Supplementary_Fig10", "SuppFig_disease_prediction", "Prediction of disease genes from map neighbours",
     "4 applications", "figures/supplementary/supp4_5_6_9_10_map_disease.py", "Supp. Fig. 9"),
    ("Supplementary_Fig11", "SuppFig_tissue_application", "The atlas in the human pan-tissue and pan-cancer proteome (PXD063370)",
     "4 applications", "figures/supplementary/supp11_tissue_proteome.py", "Supp. Fig. 13 (renumbered 2026-12-10)"),
    ("Supplementary_Fig12", "SuppFig_query_benchmark", "Projecting new experiments into the atlas: project hold-out benchmark",
     "4 applications", "figures/supplementary/supp12_query_benchmark.py", "new (2026-12-08)"),
    ("Supplementary_Fig14", "SuppFig_wt1_query", "WT1 query: data quality and robustness", "4 applications",
     "figures/supplementary/supp14_wt1_query.py", "Supp. Fig. 11 (renumbered 2026-12-10; 13 -> 14 on 2026-12-22)"),
    ("Supplementary_Fig15", "SuppFig_wt1_ranking", "WT1 query: weak-component sensitivity and atlas-assisted candidate ranking",
     "4 applications", "figures/supplementary/supp15_wt1_ranking.py", "Supp. Fig. 12 (renumbered 2026-12-10; 14 -> 15 on 2026-12-22)"),
]


def main():
    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    rows = []
    for num, stem, title, layer, script, prev in SET:
        found = []
        for ext in ("pdf", "png"):
            f = f"{FIG}/{stem}.{ext}"
            if os.path.exists(f):
                shutil.copy2(f, f"{OUT}/{num}.{ext}")
                found.append(ext)
        for f in glob.glob(f"{FIG}/{stem}_source_data.*"):
            shutil.copy2(f, f"{OUT}/{num}_source_data{os.path.splitext(f)[1]}")
        pdir = f"{FIG}/{stem}_panels"
        if not os.path.isdir(pdir):
            pdir = f"{FIG}/{stem.replace('_main', '')}_panels"
        if os.path.isdir(pdir):
            dst = f"{OUT}/{num}_panels"
            os.makedirs(dst)
            for f in sorted(glob.glob(f"{pdir}/*")):
                ch = os.path.splitext(os.path.basename(f))[0].rsplit("_", 1)[-1][-1]   # panel letter
                shutil.copy2(f, f"{dst}/{num}{ch}{os.path.splitext(f)[1]}")
        if "pdf" not in found:
            print(f"MISSING {num}: {stem}.pdf")
        rows.append(dict(number=num, title=title, layer=layer, file=stem, script=script, previous=prev,
                         panels=os.path.isdir(f"{OUT}/{num}_panels")))
    idx = pd.DataFrame(rows)
    idx.to_csv(f"{OUT}/FIGURE_INDEX.tsv", sep="\t", index=False)
    with open(f"{OUT}/FIGURE_INDEX.md", "w") as fh:
        fh.write("# Figure index (layer order, 2026-11-14)\n\nToolkit (Figs 1-3), then the atlas by layer: "
                 "experiments -> calls -> organisation -> map -> applications.\n\n"
                 "| New number | Title | Layer | Working file | Previous number |\n|---|---|---|---|---|\n")
        for r in rows:
            fh.write(f"| {r['number'].replace('_', ' ')} | {r['title']} | {r['layer']} | `{r['file']}` | "
                     f"{r['previous']} |\n")
    print(idx[["number", "file", "previous", "panels"]].to_string(index=False))


if __name__ == "__main__":
    main()
