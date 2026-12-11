#!/usr/bin/env python3
"""Binding proteins shared across projects and baits, and bait-protein pairs reproduced across projects.

Input: integrated/network_support/binding_proteins_annotated.tsv.gz (binding = adj. P <= 0.05 and
logFC > 0.25 in the 698 QC-passing comparisons), integrated/long_results.tsv.gz (all tested proteins),
HumanCellMap_v1/crapome-matrix-v1.txt (86 negative-control BioID experiments).
1. protein_sharing.tsv   per binding protein: projects / bait genes / comparisons where it binds, how
                         many of each TESTED it (detectability), frac_projects = binding / tested
                         projects, frequency in the Human Cell Map controls, localization / function,
                         sharing_class by the share of ALL projects in which it binds: broad (>= 25 %),
                         common (>= 10 %), recurrent (>= 2 projects), project-specific (1 project)
2. reproducible_pairs.tsv  bait x binding protein found in >= 2 projects, with technologies, cell
                           lines (when known) and published support
Output: Results/BaitInteractomes/integrated/shared_binding/
PXD058982 re-deposits the raw files of PXD013527 and is counted as the same project.
Usage: python3 shared_binding_proteins.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/shared_binding"
CRAP = f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/crapome-matrix-v1.txt"
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
# re-depositions of the same raw files (identical run names) -> counted as one project
DUPLICATE_PROJECTS = {"PXD058982": "PXD013527"}


def main():
    os.makedirs(OUT, exist_ok=True)
    b = pd.read_csv(f"{IN}/network_support/binding_proteins_annotated.tsv.gz", sep="\t")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").set_index("comparison_id")
    b["technology"] = b.comparison_id.map(summ.technology)
    b["PXD"] = b.PXD.replace(DUPLICATE_PROJECTS)
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t", usecols=["comparison_id", "bait_gene", "prey"])
    long = long[long.prey != long.bait_gene]
    long["PXD"] = long.comparison_id.str.split("|").str[1].replace(DUPLICATE_PROJECTS)

    tested = long.groupby("prey").agg(n_projects_tested=("PXD", "nunique"), n_baits_tested=("bait_gene", "nunique"),
                                      n_comparisons_tested=("comparison_id", "nunique"))
    bound = b.groupby("prey").agg(n_projects_binding=("PXD", "nunique"), n_baits_binding=("bait_gene", "nunique"),
                                  n_comparisons_binding=("comparison_id", "nunique"),
                                  median_logFC=("max_logFC", "median"), median_Fused_Score=("Fused_Score", "median"),
                                  location_class=("location_class", "first"), function_class=("function_class", "first"),
                                  projects=("PXD", lambda x: ";".join(sorted(set(x)))))
    p = bound.join(tested)
    p["frac_projects"] = p.n_projects_binding / p.n_projects_tested
    p["frac_baits"] = p.n_baits_binding / p.n_baits_tested

    crap = pd.read_csv(CRAP, sep="\t")
    n_ctrl = crap.shape[1] - 4
    p["HCM_control_frequency"] = p.index.map(crap.groupby("GENE").NUM_EXPT.max() / n_ctrl)
    p["is_background_carboxylase"] = p.index.isin(BACKGROUND)
    n_proj = b.PXD.nunique()
    p["share_all_projects"] = p.n_projects_binding / n_proj
    p["sharing_class"] = np.select([p.share_all_projects >= 0.25, p.share_all_projects >= 0.10, p.n_projects_binding >= 2],
                                   ["broad", "common", "recurrent"], "project-specific")
    p = p.sort_values(["n_projects_binding", "frac_projects"], ascending=False)
    p.drop(columns="projects").to_csv(f"{OUT}/protein_sharing.tsv", sep="\t")

    # pairs reproduced across projects
    sup_cols = ["support_category", "supporting_sources", "n_sources"]
    pr = b.groupby(["bait_gene", "prey"]).agg(
        n_projects=("PXD", "nunique"), projects=("PXD", lambda x: ";".join(sorted(set(x)))),
        technologies=("technology", lambda x: ";".join(sorted(set(x.dropna())))),
        n_comparisons=("comparison_id", "nunique"), median_logFC=("max_logFC", "median"),
        max_Fused_Score=("Fused_Score", "max"), **{c: (c, "first") for c in sup_cols})
    pr = pr[pr.n_projects >= 2].join(p[["n_projects_binding", "sharing_class"]].rename(
        columns={"n_projects_binding": "prey_n_projects_binding", "sharing_class": "prey_sharing_class"}), on="prey")
    pr = pr.sort_values(["n_projects", "max_Fused_Score"], ascending=False)
    pr.to_csv(f"{OUT}/reproducible_pairs.tsv", sep="\t")

    print(f"binding proteins: {len(p)} across {n_proj} projects")
    print("sharing classes:", p.sharing_class.value_counts().to_dict())
    ok = p.HCM_control_frequency.notna()
    print(f"Spearman(n projects binding, HCM control frequency) = {spearmanr(p.n_projects_binding[ok], p.HCM_control_frequency[ok])[0]:.2f} "
          f"(n = {ok.sum()} proteins in the control matrix)")
    print("HCM control frequency by class (median):",
          p.groupby("sharing_class").HCM_control_frequency.median().round(3).to_dict())
    print("localization of broad proteins:", p[p.sharing_class == "broad"].location_class.value_counts().head(6).to_dict())
    print("function of broad proteins:", p[p.sharing_class == "broad"].function_class.value_counts().head(6).to_dict())
    cols = ["n_projects_binding", "share_all_projects", "n_projects_tested", "n_baits_binding", "HCM_control_frequency",
            "location_class"]
    with pd.option_context("display.width", 200):
        print("\nmost shared binding proteins:")
        print(p[cols].head(25).round(2).to_string())
        print(f"\npairs reproduced in >= 2 projects: {len(pr)} ({(pr.n_projects >= 3).sum()} in >= 3); "
              f"{pr.index.get_level_values('bait_gene').nunique()} bait genes; supported by a resource: "
              f"{(pr.n_sources > 0).mean():.0%}; prey broad: {(pr.prey_sharing_class == 'broad').mean():.0%}")
        print(pr[pr.prey_sharing_class != "broad"].reset_index()[
            ["bait_gene", "prey", "n_projects", "projects", "technologies", "support_category"]].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
