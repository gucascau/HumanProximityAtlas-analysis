#!/usr/bin/env python3
"""Shortlist proteins for experimental validation of proximity-map localisations.

Eligible: High-confidence prediction (proximity_map.py), compartment reproduced in >= 90% of bait bootstraps, bound in
>= 3 projects, not a keratin (common contaminant), and no UniProt subcellular location or poorly characterised. The temporal hold-out showed that such
gap-filling predictions replicate in later, independent experiments, whereas predictions contradicting UniProt do not,
so contradicting cases are deliberately not prioritised.
Tiers
  A  no HPA imaging data       localisation unknown; the prediction is a genuine new claim
  B  HPA disagrees             map vs antibody imaging conflict; resolve with a tagged construct
  C  HPA agrees                independent positive controls for the same assay
Rank within tier: score x reproducibility, then projects binding. Marker suggestions per compartment for
co-staining.
Output: Results/BaitInteractomes/integrated/validation_candidates/validation_candidates.tsv (+ summary.txt)
Usage: python3 select_validation_candidates.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd

IN = _HPA_ROOT + "/Results/BaitInteractomes/integrated"
OUT = f"{IN}/validation_candidates"
MARKER = {"Mitochondrion": "TOMM20 / MitoTracker", "ER / nuclear envelope": "Calnexin / SEC61B",
          "Nucleolus": "Fibrillarin (FBL)", "Nucleus": "DAPI + SC35 (speckles) or PML as relevant",
          "Cytoskeleton / centrosome": "Pericentrin / gamma-tubulin; acetylated tubulin (cilia)",
          "Cytosol / RNA granules": "G3BP1 (stress granules, arsenite) / DCP1A (P-bodies)",
          "Plasma membrane / junction": "Na+/K+-ATPase / ZO-1", "Golgi": "GM130",
          "Endosome / lysosome / vesicle": "EEA1 / LAMP1"}


def main():
    os.makedirs(OUT, exist_ok=True)
    d = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t")
    c = d[(d.confidence == "High") & (d.no_UniProt_location | d.poorly_characterised) & (d.reproducibility >= 0.9)
          & (d.n_projects_binding >= 3) & ~d.protein.str.match(r"^KRT\d")].copy()   # keratins: contaminants
    c["tier"] = np.select([c.HPA_reliability.isna(), c.agrees_HPA.eq(False)], ["A: no HPA imaging", "B: HPA disagrees"],
                          "C: HPA agrees (control)")
    c["priority_score"] = (c.score * c.reproducibility).round(3)
    c["marker"] = c.predicted_compartment.map(MARKER)
    cols = ["tier", "protein", "protein_name", "predicted_compartment", "component_label", "score", "reproducibility",
            "n_baits_binding", "n_projects_binding", "in_HumanCellMap", "HPA_location", "HPA_reliability",
            "why_poorly_characterised", "neighbours", "marker", "priority_score"]
    c = c.sort_values(["tier", "priority_score", "n_projects_binding"], ascending=[True, False, False])[cols]
    c.to_csv(f"{OUT}/validation_candidates.tsv", sep="\t", index=False)
    with open(f"{OUT}/summary.txt", "w") as f:
        f.write(f"{len(c)} eligible proteins\n{c.tier.value_counts().to_string()}\n\n")
        for t, g in c.groupby("tier"):
            f.write(f"== {t}\n")
            f.write(g.head(12)[["protein", "predicted_compartment", "score", "reproducibility", "n_projects_binding",
                                "in_HumanCellMap", "HPA_location"]].to_string(index=False) + "\n\n")
    print(open(f"{OUT}/summary.txt").read())


if __name__ == "__main__":
    main()
