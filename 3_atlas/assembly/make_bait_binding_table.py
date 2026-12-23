#!/usr/bin/env python3
"""Final bait -> binding-protein tables after filtering.

Filters: QC-passing comparisons (qc_flag "ok", integrated/comparisons.tsv); binding protein =
FinaladjP_FisherCorrected <= ADJ_P and max_logFC > LOGFC, the bait itself excluded. Endogenously
biotinylated carboxylases are kept but flagged (is_background_carboxylase).

Every table carries the experiment of each comparison: PXD_ID, repository (+ MassIVE MSV ID),
technology (labelling-enzyme family: BioID / TurboID / APEX / AirID) and enzyme_detail, the bait
condition, the comparison, the control conditions, and (summaries only) the bait and control sample
names and how the controls were chosen.

Results/BaitInteractomes/integrated/tables/
  bait_binding_pairs.tsv.gz        one row per comparison x binding protein: bait and binding-protein
                                   annotation, logFC, P, adj. P, Fused_Score, Evidence, Confidence,
                                   n_baits_binding (how many bait genes bind this protein),
                                   is_representative (the gene-level comparison)
  bait_binding_summary.tsv         one row per comparison: n binding proteins, list by Fused_Score
  bait_binding_pairs_gene_level.tsv / bait_binding_summary_gene_level.tsv
                                   same, one representative comparison per bait gene
  Bait_binding_proteins.xlsx       README + summary sheets + gene-level pairs
Usage: python3 make_bait_binding_table.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import glob
import os
import sys

import pandas as pd

sys.path.insert(0, _CODE + "/1_reprocessing/public_projects")
from prepare_pl_toolkit import family  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/tables"
ADJ_P, LOGFC = 0.05, 0.25
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
PLT_CONTROLS = "ligase-containing controls (no-ligase controls excluded); the 6 acquired closest in time"


def tier_label(lab):
    """Project-level labelling method from the tier tables -> enzyme family."""
    for fam, key in (("TurboID", "Turbo"), ("APEX", "APEX"), ("AirID", "AirID"), ("BioID", "BioID")):
        if key.lower() in lab.lower():
            return fam if "/" not in lab or fam != "APEX" else lab
    return ""


def experiment_meta(comp):
    """Per comparison_id: repository, technology, bait condition, controls and sample names."""
    tiers = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in glob.glob(f"{_CODE}/1_reprocessing/public_projects/tier*_projects.tsv")])
    tiers = tiers.drop_duplicates("PXD").set_index("PXD").fillna("")
    tables = [(f"{B}/Results/ProxLabelTest/ProxLabToolkit/comparisons.tsv", "ProxLabelTest"),
              (f"{B}/Results/PLStream/ProxLabToolkit_comparisons.tsv", "PLStream"),
              (f"{B}/Results/PLStream/ProxLabToolkit_comparisons_extra.tsv", "PLStream_curated")]
    defs = pd.concat([pd.read_csv(f, sep="\t", dtype=str).assign(collection=c) for f, c in tables])
    defs["full_dataset"] = defs.dataset
    defs["dataset"] = defs.dataset.str.split("_").str[0]
    defs = defs.set_index(["collection", "dataset", "name"])
    ann_cache, rows = {}, []
    for r in comp.itertuples():
        pxd = r.dataset.split("_")[0]
        if r.collection == "WT1Proximity":   # in-house, unpublished (link_bait_results.WT1_COMPARISONS)
            g1 = [f"{r.bait_label}_{i}" for i in (1, 2, 3)]
            g2 = [f"Mock_Ind_{i}" for i in (1, 2, 3)]
            rows.append(dict(comparison_id=r.comparison_id, PXD_ID=pxd, repository="in-house (unpublished)",
                             MassIVE_ID="", technology="miniTurbo", enzyme_detail="miniTurbo (mock: miniTurbo-NLS)",
                             bait_condition=r.bait_label, control_conditions="Mock_Ind", n_bait_samples=3,
                             n_control_samples=3, bait_samples=",".join(g1), control_samples=",".join(g2),
                             control_selection="induced miniTurbo-NLS mock"))
            continue
        d = defs.loc[(r.collection, pxd, r.comparison)]
        g1 = [c[2:] if c.startswith("S_") else c for c in d.group1_cols.split(",")]
        g2 = [c[2:] if c.startswith("S_") else c for c in d.group2_cols.split(",")]
        t = tiers.loc[pxd] if pxd in tiers.index else None
        if r.collection == "ProxLabelTest":
            detail = r.enzyme if isinstance(r.enzyme, str) else ""
            tech = family(detail) or detail
            msv = d.full_dataset.split("_")[1] if "_MSV" in d.full_dataset else ""
            repo = "MassIVE" if msv else "ProteomeXchange (PXD only)"
            choice = PLT_CONTROLS
        else:
            if pxd not in ann_cache:
                f = f"{B}/Results/PLStream/{pxd}/toolkit/sample_annotation.tsv"
                ann_cache[pxd] = pd.read_csv(f, sep="\t", dtype=str).fillna("").set_index("run") \
                    if os.path.exists(f) else pd.DataFrame(columns=["enzyme"])
                ann_cache[pxd]["enzyme"] = ann_cache[pxd].get("enzyme", "")
            enz = sorted({e for e in ann_cache[pxd].enzyme.reindex(g1).fillna("") if e})
            detail = ";".join(enz) or (t.labeling if t is not None else "")
            tech = family(";".join(enz)) or (tier_label(t.labeling) if t is not None else "")
            repo, msv = (t.repository, t.MSV) if t is not None else ("", "")
            choice = d.control_choice
        rows.append(dict(comparison_id=r.comparison_id, PXD_ID=pxd, repository=repo, MassIVE_ID=msv,
                         technology=tech, enzyme_detail=detail, bait_condition=d.group1_name,
                         control_conditions=d.controls, n_bait_samples=len(g1), n_control_samples=len(g2),
                         bait_samples=",".join(g1), control_samples=",".join(g2), control_selection=choice))
    meta = pd.DataFrame(rows).set_index("comparison_id")
    # 2026-12-23: technology, enzyme detail and repository curated by the authors (Supplementary Table 1)
    import metadata_curation
    return metadata_curation.apply_to_comparisons(meta)


def main():
    os.makedirs(OUT, exist_ok=True)
    comp = pd.read_csv(f"{IN}/comparisons.tsv", sep="\t")
    rep = set(pd.read_csv(f"{IN}/gene_level/representative_comparisons.tsv", sep="\t").comparison_id)
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t")
    pairs = long[(long.FinaladjP_FisherCorrected <= ADJ_P) & (long.max_logFC > LOGFC) & (long.n_methods_hit >= MIN_METHODS) &
                 (long.prey != long.bait_gene)].copy()

    exp = experiment_meta(comp)
    meta = comp.set_index("comparison_id")[["collection", "comparison", "proteins_tested", "bait_rank"]].join(exp)
    pair_meta = ["collection", "PXD_ID", "technology", "bait_condition", "comparison", "control_conditions"]
    pairs = pairs.join(meta[pair_meta], on="comparison_id")
    pairs = pairs.join(ann[["function_class", "location_class"]].add_prefix("bait_"), on="bait_gene")
    pairs = pairs.join(ann[["function_class", "location_class", "protein_name"]].add_prefix("binding_"), on="prey")
    pairs["is_background_carboxylase"] = pairs.prey.isin(BACKGROUND)
    pairs["n_baits_binding"] = pairs.prey.map(pairs.groupby("prey").bait_gene.nunique())
    pairs["is_representative"] = pairs.comparison_id.isin(rep)
    pairs = pairs.rename(columns={"prey": "binding_protein", "max_logFC": "logFC",
                                  "FinalP_FisherCorrected": "P_value", "FinaladjP_FisherCorrected": "adj_P_value"})
    cols = ["bait_gene", "bait_function_class", "bait_location_class", "collection", "PXD_ID", "technology",
            "bait_condition", "comparison", "control_conditions", "comparison_id", "is_representative", "binding_protein", "binding_protein_name",
            "binding_function_class", "binding_location_class", "logFC", "P_value", "adj_P_value", "Fused_Score",
            "count_posterior", "intensity_posterior", "Evidence", "Confidence", "n_methods_tested", "n_methods_hit",
            "n_baits_binding", "is_background_carboxylase"]
    pairs = pairs[cols].sort_values(["bait_gene", "comparison_id", "Fused_Score", "adj_P_value"],
                                    ascending=[True, True, False, True])
    pairs.to_csv(f"{OUT}/bait_binding_pairs.tsv.gz", sep="\t", index=False)
    gl = pairs[pairs.is_representative].drop(columns="is_representative")
    gl.to_csv(f"{OUT}/bait_binding_pairs_gene_level.tsv", sep="\t", index=False)

    def summary(p, ids):
        g = p.groupby("comparison_id")
        order = ["collection", "PXD_ID", "repository", "MassIVE_ID", "technology", "enzyme_detail",
                 "bait_condition", "comparison", "control_conditions", "n_bait_samples", "n_control_samples",
                 "bait_samples", "control_samples", "control_selection", "proteins_tested", "bait_rank"]
        s = meta.loc[list(ids), order].copy()
        s.insert(0, "bait_gene", comp.set_index("comparison_id").bait_gene.reindex(s.index))
        s["bait_function_class"] = s.bait_gene.map(ann.function_class)
        s["bait_location_class"] = s.bait_gene.map(ann.location_class)
        s["n_binding_proteins"] = g.size().reindex(s.index).fillna(0).astype(int)
        s["n_high_confidence"] = g.Confidence.apply(lambda x: (x == "High").sum()).reindex(s.index).fillna(0).astype(int)
        s["n_excluding_background"] = p[~p.is_background_carboxylase].groupby("comparison_id").size() \
            .reindex(s.index).fillna(0).astype(int)
        s["binding_proteins_by_Fused_Score"] = g.binding_protein.apply(", ".join).reindex(s.index).fillna("")
        return s.reset_index().sort_values(["bait_gene", "comparison_id"])

    summ = summary(pairs, comp.comparison_id)
    summ.insert(1, "is_representative", summ.comparison_id.isin(rep))
    summ.to_csv(f"{OUT}/bait_binding_summary.tsv", sep="\t", index=False)
    summ_gl = summ[summ.is_representative].drop(columns="is_representative")
    summ_gl.to_csv(f"{OUT}/bait_binding_summary_gene_level.tsv", sep="\t", index=False)

    readme = pd.DataFrame({"item": [
        "Filters", "", "", "", "Sheets", "", "", "Columns", "", "", "", "", "", "Source"],
        "description": [
        "Each comparison: PXD_ID, repository, technology (labelling-enzyme family) + enzyme_detail, bait condition, comparison, control conditions; summaries also list bait/control sample names and how controls were chosen. Comparisons: 698 QC-passing bait-vs-control comparisons (bait enriched in its own comparison; < 50 % of tested proteins called).",
        f"Binding protein: consensus adjusted P (FinaladjP_FisherCorrected, BH) <= {ADJ_P} and logFC (max_logFC) > {LOGFC}.",
        "The bait itself is excluded from its own list.",
        "Endogenously biotinylated carboxylases (PC, PCCA, PCCB, MCCC1, MCCC2, ACACA, ACACB) are kept but flagged: PL background.",
        "Summary_gene_level: one row per bait gene (representative comparison: bait in its top 10, most binding proteins).",
        "Summary_all_comparisons: one row per comparison (some genes were profiled in several comparisons/projects).",
        "Pairs_gene_level: one row per bait gene x binding protein (all-comparison pairs: bait_binding_pairs.tsv.gz).",
        "logFC: largest |logFC| across Limma/ROTS/DEP/proDA/DEqMS/MSstats; P_value: correlation-corrected Fisher consensus.",
        "Fused_Score: dual-branch (spectral-count x intensity) confidence, 0-1.",
        "Evidence: Both / Intensity_only / Count_only / Neither (which branch supports the protein).",
        "Confidence: High (both branches), Standard (intensity consensus only), Count_only.",
        "n_baits_binding: number of bait genes that bind this protein (high = less specific).",
        "binding_function_class / location_class: primary UniProt-keyword class (see annotation/protein_function_classes.tsv).",
        "3_atlas/assembly/make_bait_binding_table.py; ProxLabToolkit results via integrate_ok_results.py."]})
    with pd.ExcelWriter(f"{OUT}/Bait_binding_proteins.xlsx", engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        summ_gl.to_excel(xw, sheet_name="Summary_gene_level", index=False)
        summ.to_excel(xw, sheet_name="Summary_all_comparisons", index=False)
        gl.to_excel(xw, sheet_name="Pairs_gene_level", index=False)

    print(f"all comparisons: {len(pairs)} pairs, {summ.bait_gene.nunique()} bait genes, "
          f"{pairs.binding_protein.nunique()} binding proteins")
    print(f"gene level: {len(gl)} pairs, {len(summ_gl)} bait genes, {gl.binding_protein.nunique()} binding proteins; "
          f"median {int(summ_gl.n_binding_proteins.median())} per bait; "
          f"{(summ_gl.n_binding_proteins == 0).sum()} baits with none")
    print("background carboxylase pairs flagged:", int(pairs.is_background_carboxylase.sum()))
    print("technology (gene level):", summ_gl.technology.replace("", "unknown").value_counts().to_dict())


if __name__ == "__main__":
    main()
