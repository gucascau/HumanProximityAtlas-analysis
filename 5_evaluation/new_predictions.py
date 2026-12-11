#!/usr/bin/env python3
"""New localization predictions of the Human Proximity Atlas: proteins whose assigned compartment is supported neither
by UniProt (subcellular location) nor by the Human Cell Map (HCM). This is the same rule as the 'new predictions' of the
temporal hold-out (temporal_holdout.py, Fig. 5b) and the 'new assignments' of the imaging analysis (Fig. 5g), so ST6
lists the full-atlas members of that cohort (2026-11-23; previously UniProt + HPA, archived in
Results/BaitInteractomes/archive/2026-11-23_new_predictions_UniProt_HPA_rule/).

Definition
  assigned  confidence High / Medium / Low (the 233 proteins in low-specificity components have no prediction)
  new       predicted compartment not among the protein's UniProt compartments AND not among its HCM NMF compartments
            (coarse compartments, proximity_map.coarse_set); UniProt = full annotation, not cross-fitted
Classes (relative to UniProt; by definition HCM never agrees)
  no UniProt location  no UniProt subcellular location
  UniProt general only UniProt gives only a general location (e.g. "Membrane", "Secreted", "Endomembrane system")
                       that maps to no specific compartment - the atlas refines it
  contradicts UniProt  UniProt reports other compartments
Independent evidence (not used to build or name the map)
  HPA                  immunofluorescence, all reliability grades
  OpenCell             live-cell imaging, all annotation grades (opencell_validation/per_protein.tsv)
  organelle-IP         Hein et al. 2025 uninfected low-resolution label; atlas Nucleolus -> Nucleus,
                       Cytoskeleton -> Cytosol, Golgi -> Plasma membrane (the authors merge these classes)
  The HCM localization is kept as an information column (its projects are part of the atlas input).
Outputs: Results/BaitInteractomes/integrated/new_predictions/
  new_predictions.tsv (all), new_predictions.xlsx (sheets: all, High_Medium_supported, no_UniProt_location,
  UniProt_general_only), summary.txt
Usage: python3 new_predictions.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402

IN = pm.IN
OUT = f"{IN}/new_predictions"
TIERS = ["High", "Medium", "Low"]
FOLD = {"Nucleolus": "Nucleus", "Cytoskeleton / centrosome": "Cytosol / RNA granules",
        "Golgi": "Plasma membrane / junction"}


def sets(series):
    return series.map(lambda s: set(s.split(";")) if isinstance(s, str) and s else set())


def main():
    os.makedirs(OUT, exist_ok=True)
    p = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    p = p[p.confidence.isin(TIERS)].copy()
    up = sets(p.uniprot_coarse)
    hpa = p.HPA_location.map(pm.coarse_set)
    hcm = p.HCM_localization.map(pm.coarse_set)
    pred = p.predicted_compartment
    in_up = pd.Series([c in s for c, s in zip(pred, up)], index=p.index)
    in_hpa = pd.Series([c in s for c, s in zip(pred, hpa)], index=p.index)
    has_up, has_hpa = up.map(len) > 0, hpa.map(len) > 0
    in_hcm = pd.Series([c in s for c, s in zip(pred, hcm)], index=p.index)
    new = ~in_up & ~in_hcm
    up_text = p.uniprot_location.fillna("").str.replace("SUBCELLULAR LOCATION:", "").str.strip().str.len() > 0
    cls = np.select([~has_up & ~up_text, ~has_up & up_text], ["no UniProt location", "UniProt general only"],
                    default="contradicts UniProt")
    secreted = p.uniprot_location.fillna("").str.contains("Secreted")

    # independent support
    oc = pd.read_csv(f"{IN}/opencell_validation/per_protein.tsv", sep="\t", index_col=0)
    oc_sets = sets(oc.OpenCell_compartments).reindex(p.index)
    import fig_hein2025_remodeling as fr
    import hein2025_validation as hv
    _, inf, _ = fr.load()
    hein = inf.low_resolution_annotation_uninfected.map(hv.LOWRES2COARSE)
    hein = hein[~hein.index.duplicated()].reindex(p.index)

    def verdict(match, present):
        return np.where(~present, "", np.where(match, "agrees", "differs"))

    hcm_present = hcm.map(len) > 0
    hpa_match = in_hpa
    oc_present = oc_sets.map(lambda s: isinstance(s, set) and len(s) > 0)
    oc_match = pd.Series([isinstance(s, set) and c in s for c, s in zip(pred, oc_sets)], index=p.index)
    ip_present = hein.notna()
    ip_match = pd.Series([FOLD.get(c, c) == h for c, h in zip(pred, hein)], index=p.index)

    t = pd.DataFrame({
        "protein": p.index, "protein_name": p.protein_name, "predicted_compartment": pred,
        "neighbourhood": p.component_label, "confidence": p.confidence, "map_score": p.score.round(3),
        "reproducibility": p.reproducibility.round(2), "baits_binding": p.n_baits_binding,
        "projects_binding": p.n_projects_binding, "class": cls,
        "UniProt_location": p.uniprot_location.fillna(""), "UniProt_compartments": p.uniprot_coarse.fillna(""),
        "HPA_location": p.HPA_location.fillna(""), "HPA_reliability": p.HPA_reliability.fillna(""),
        "HPA": verdict(hpa_match, has_hpa),
        "HumanCellMap_localization": np.where(hcm_present, p.HCM_localization.fillna(""), "not localized"),
        "OpenCell": verdict(oc_match, oc_present),
        "OpenCell_compartments": oc.OpenCell_compartments.reindex(p.index).fillna(""),
        "organelle_IP": verdict(ip_match, ip_present), "organelle_IP_label": hein.fillna(""),
        "UniProt_secreted": secreted.values, "poorly_characterised": p.poorly_characterised, "nearest_neighbours": p.neighbours,
        "neighbour_function_suggestion": p.neighbour_function_suggestion}).reset_index(drop=True)
    t["n_independent_support"] = (t[["HPA", "OpenCell", "organelle_IP"]] == "agrees").sum(axis=1)
    t["n_independent_conflict"] = (t[["HPA", "OpenCell", "organelle_IP"]] == "differs").sum(axis=1)
    nw = t[new.values].copy()
    tier_rank = nw.confidence.map({"High": 0, "Medium": 1, "Low": 2})
    nw = nw.assign(_r=tier_rank).sort_values(["_r", "n_independent_support", "n_independent_conflict", "map_score"],
                                             ascending=[True, False, True, False]).drop(columns="_r")
    nw.to_csv(f"{OUT}/new_predictions.tsv", sep="\t", index=False)
    sup = nw[nw.confidence.isin(["High", "Medium"]) & (nw.n_independent_support > 0)]
    una = nw[nw["class"] == "no UniProt location"]
    with pd.ExcelWriter(f"{OUT}/new_predictions.xlsx") as xw:
        nw.to_excel(xw, sheet_name="all", index=False)
        sup.to_excel(xw, sheet_name="High_Medium_supported", index=False)
        una.to_excel(xw, sheet_name="no_UniProt_location", index=False)
        nw[nw["class"] == "UniProt general only"].to_excel(xw, sheet_name="UniProt_general_only", index=False)

    with open(f"{OUT}/summary.txt", "w") as fh:
        fh.write(f"assigned proteins: {len(t)}; new predictions (compartment in neither UniProt nor the Human Cell Map): {len(nw)} "
                 f"({len(nw) / len(t):.0%})\n\n")
        fh.write("by confidence and class:\n" + pd.crosstab(nw.confidence, nw["class"], margins=True)
                 .reindex(TIERS + ["All"]).to_string() + "\n\n")
        fh.write("by predicted compartment (High/Medium):\n" + nw[nw.confidence.isin(["High", "Medium"])]
                 .predicted_compartment.value_counts().to_string() + "\n\n")
        for col in ("HPA", "OpenCell", "organelle_IP"):
            v = nw[col].replace("", "not covered").value_counts()
            fh.write(f"{col}: " + ", ".join(f"{k} {n}" for k, n in v.items()) + "\n")
        fh.write(f"\nHigh/Medium new predictions with >= 1 independent agreement: {len(sup)}; with agreement and no "
                 f"conflict: {int((sup.n_independent_conflict == 0).sum())}\n")
        fh.write(f"no UniProt location: {len(una)}, of which High/Medium "
                 f"{int(una.confidence.isin(['High', 'Medium']).sum())}\n")
        gen = nw[nw["class"] == "UniProt general only"]
        fh.write(f"UniProt general location only (refined by the atlas): {len(gen)}, of which High/Medium "
                 f"{int(gen.confidence.isin(['High', 'Medium']).sum())}\n")
        fh.write(f"UniProt 'Secreted' proteins among new predictions: {int(nw.UniProt_secreted.sum())} "
                 f"(predicted intracellular compartments; ER/Golgi may reflect the secretory route)\n")
    print(open(f"{OUT}/summary.txt").read())


if __name__ == "__main__":
    main()
