#!/usr/bin/env python3
"""Build the public release of the Human Proximity Atlas (v1.0) from the analysis workspace.

Four layers, each a folder of tab-separated tables with a data dictionary:
  1_experiments    projects, atlas comparisons, excluded comparisons, full per-comparison statistics
  2_calls          bait-protein calls (one row per comparison x protein) and unique bait gene-protein pairs with
                   prior evidence
  3_organisation   protein map (neighbourhood, compartment, confidence, prediction status, neighbours), the 20
                   neighbourhoods, bait clusters, compartment cores, broadly bound background proteins
  4_applications   disease enrichment, disease-gene prediction and candidates, wet-lab validation shortlist, WT1 query
                   example
plus Supplementary_Tables/ (the manuscript's Supplementary Tables 1-8, from make_supplementary_tables.py), data_dictionary.tsv,
MANIFEST.tsv (rows, columns, MD5, source, generating script), README.md and LICENSE.txt.

Call rule (ProxLabToolkit default, robust dependence correction): adjusted P <= 0.05, log2FC > 0.25 and >= 3 of the
intensity tests significant; the bait protein itself is not counted as a call. Atlas built 2026-11-13;
rebuilt 2026-12-22 without five comparisons that are not proximity labelling (3_atlas/assembly/apply_comparison_curation.py).
Inputs: Results/BaitInteractomes/integrated/ (analysis workspace), Results/Benchmark/all_comparisons.tsv
Output: Results/BaitInteractomes/release/HumanProximityAtlas_v1.0/
Usage: python3 make_release.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import hashlib
import importlib.util
import os
import shutil
from datetime import date

import numpy as np
import pandas as pd

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
S = f"{_CODE}"
VERSION = "1.0"
OUT = f"{B}/Results/BaitInteractomes/release/HumanProximityAtlas_v{VERSION}"
RULE = "adjusted P <= 0.05, log2 fold change > 0.25 and >= 3 intensity tests significant (ProxLabToolkit default)"
N_CALLS_EXPECTED = 157149   # 2026-12-22 rebuild without the 5 non-proximity-labelling comparisons (was 159,028)

DICT = []           # (file, column, description)
MANIFEST = []       # (file, layer, rows, columns, source, script)


def _cluster_names():
    spec = importlib.util.spec_from_file_location("cm", f"{S}/figures/panels/plot_fig1c_cluster_markers.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return dict(mod.CLUSTERS)


def write(df, rel, layer, cols, source, script):
    """Select/rename columns (cols: {new_name: (old_name or callable, description)}), write, document."""
    out = pd.DataFrame({new: (src(df) if callable(src) else df[src]) for new, (src, _) in cols.items()})
    path = f"{OUT}/{rel}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    out.to_csv(path, sep="\t", index=False, compression="gzip" if path.endswith(".gz") else None)
    for new, (_, desc) in cols.items():
        DICT.append((rel, new, desc))
    MANIFEST.append((rel, layer, len(out), out.shape[1], source, script))
    return out


def prior_class(s):
    m = {"1 Known physical (non-PL)": "known physical interaction", "2 Co-complex (CORUM)": "co-complex (CORUM)",
         "3 Known by proximity labelling": "reported by proximity labelling",
         "4 HumanCellMap same raw data only": "Human Cell Map (same raw data only)", "5 Novel": "no prior report"}
    return s.map(m).fillna("no prior report")


def main():
    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t", dtype=str).set_index("gene")
    acc = ann.uniprot

    # ------------------------------------------------------------------------------------------ 1 experiments
    proj = pd.read_csv(f"{IN}/tables/project_summary.tsv", sep="\t")
    # comparisons in the atlas = rows of bait_binding_summary (PXD058982, a re-deposit of PXD013527, passed QC but is
    # left out of the atlas; its QC-passing comparisons were reported as in the atlas until 2026-12-23)
    n_atlas = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").PXD_ID.value_counts()
    proj["comparisons_qc_pass"] = proj.PXD.map(n_atlas).fillna(0).astype(int)
    write(proj, "1_experiments/projects.tsv", 1, {
        "project": ("PXD", "ProteomeXchange (PXD) or MassIVE (MSV) identifier; WT1Proximity = this study"),
        "collection": ("collection", "Source collection of the raw data: PLStream (public), PLStream_curated, "
                                     "ProxLabelTest (public, curated by us), WT1Proximity (this study)"),
        "repository": ("repository", "Repository holding the raw data"),
        "MassIVE_id": ("MassIVE_ID", "MassIVE identifier, if any"),
        "pubmed_id": ("pmid", "PubMed ID of the original publication, if known"),
        "technology": ("technology", "Labelling enzyme (BioID, TurboID, miniTurbo, APEX, ...)"),
        "cell_line": ("cell_line", "Cell line(s) used"),
        "comparisons_analysed": ("comparisons_run", "Bait-vs-control comparisons analysed"),
        "comparisons_in_atlas": ("comparisons_qc_pass", "Comparisons passing QC (in the atlas)"),
        "bait_genes_in_atlas": ("bait_genes_qc_pass", "Bait genes with at least one comparison in the atlas"),
        "calls": ("binding_pairs", "Bait-protein calls contributed to the atlas"),
        "median_calls_per_comparison": ("median_binding_per_comparison", "Median calls per comparison"),
        "reference_support_odds_ratio": ("support_odds_ratio", "Odds ratio of published support, called vs tested "
                                                               "but not called pairs (ten reference resources)"),
        "recall_of_author_pairs": ("recall_vs_authors", "Fraction of author-reported pairs (BioGRID) recovered"),
        "reliability_tier": ("reliability_tier", "Project reliability tier (Tier 1 = highest)"),
        "tier_basis": ("tier_basis", "Evidence used to assign the tier"),
    }, "integrated/tables/project_summary.tsv", "make_project_summary.py")

    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    write(summ, "1_experiments/comparisons.tsv", 1, {
        "comparison_id": ("comparison_id", "Comparison identifier: bait gene|project|comparison"),
        "project": ("PXD_ID", "Project identifier"),
        "collection": ("collection", "Source collection"),
        "bait_gene": ("bait_gene", "HGNC symbol of the bait"),
        "bait_function_class": ("bait_function_class", "Functional class of the bait (UniProt-derived)"),
        "bait_location_class": ("bait_location_class", "Subcellular location class of the bait (UniProt)"),
        "technology": ("technology", "Labelling enzyme"),
        "enzyme_detail": ("enzyme_detail", "Enzyme construct details, where reported"),
        "bait_condition": ("bait_condition", "Bait condition (sample group) analysed"),
        "comparison": ("comparison", "Comparison label as analysed (bait vs control)"),
        "control_conditions": ("control_conditions", "Control condition(s)"),
        "control_selection": ("control_selection", "How the controls were chosen"),
        "n_bait_samples": ("n_bait_samples", "Bait replicates"),
        "n_control_samples": ("n_control_samples", "Control replicates"),
        "proteins_tested": ("proteins_tested", "Proteins tested in the comparison"),
        "bait_rank": ("bait_rank", "Rank of the bait protein among tested proteins by enrichment (QC)"),
        "calls": ("n_binding_proteins", "Proteins called (bait excluded)"),
        "calls_high_support": ("n_high_confidence", "Calls supported by both quantification branches"),
        "is_representative": ("is_representative", "Representative comparison of its bait gene in its project "
                                                   "(used where one comparison per bait gene is needed)"),
    }, "integrated/tables/bait_binding_summary.tsv", "make_bait_binding_table.py")

    allc = pd.read_csv(f"{B}/Results/Benchmark/all_comparisons.tsv", sep="\t")
    allc = allc[~allc.comparison_id.str.contains("PXD058982")]   # duplicate deposition, excluded throughout
    exc = allc[allc.set == "failed toolkit QC"].copy()
    import metadata_curation   # 2026-12-23: bait labels corrected by the authors ('_controls' etc. = not a bait run)
    fix = metadata_curation.excluded_bait_genes()
    exc["bait_gene"] = exc.comparison_id.map(fix).fillna(exc.bait_gene)
    reason = {"bait_not_enriched": "bait not among the called proteins", "high_frac_DEP": "> 50% of proteins called",
              "no_DEPs": "no proteins called"}
    # 2026-12-23: comparisons that are not proximity labelling (apply_comparison_curation.py) are listed with their reason
    bi = pd.read_csv(f"{B}/Results/BaitInteractomes/bait_index.tsv", sep="\t")
    bi = bi[bi.qc_flag == "not_proximity_labelling"]
    npl = pd.DataFrame({"comparison_id": bi.bait_gene + "|" + bi.dataset.str.split("_").str[0] + "|" + bi.comparison,
                        "collection": bi.collection, "bait_gene": bi.bait_gene,
                        "qc_toolkit": "not proximity labelling: " + bi.curation_note.astype(str),
                        "qc_raw": "not assessed", "n_bait_reps": bi.n_bait, "n_ctrl_reps": bi.n_ctrl})
    exc = pd.concat([exc, npl[~npl.comparison_id.isin(exc.comparison_id)]], ignore_index=True)
    write(exc, "1_experiments/comparisons_excluded.tsv", 1, {
        "comparison_id": ("comparison_id", "Comparison identifier"),
        "collection": ("collection", "Source collection"),
        "bait_gene": ("bait_gene", "Bait gene"),
        "qc_reason": (lambda d: d.qc_toolkit.map(reason).fillna(d.qc_toolkit), "Reason for exclusion (toolkit QC, or not a proximity-labelling comparison)"),
        "raw_intensity_qc": ("qc_raw", "Result of the method-independent raw-intensity QC"),
        "n_bait_samples": ("n_bait_reps", "Bait replicates"),
        "n_control_samples": ("n_ctrl_reps", "Control replicates"),
    }, "Results/Benchmark/all_comparisons.tsv", "qc_independent.py")

    lr = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t")
    called = ((lr.FinaladjP_FisherCorrected <= 0.05) & (lr.max_logFC > 0.25) & (lr.n_methods_hit >= 3)
              & (lr.prey != lr.bait_gene))
    assert called.sum() == N_CALLS_EXPECTED, f"call rule gives {called.sum()} calls, expected {N_CALLS_EXPECTED}"
    lr["called"] = called
    write(lr, "1_experiments/comparison_statistics.tsv.gz", 1, {
        "comparison_id": ("comparison_id", "Comparison identifier"),
        "bait_gene": ("bait_gene", "Bait gene"),
        "protein": ("prey", "Protein (gene symbol) tested"),
        "log2FC": ("max_logFC", "log2 fold change, bait vs control (largest of the intensity tests)"),
        "log2FC_count": ("count_logFC", "log2 fold change from the count branch"),
        "P": ("FinalP_FisherCorrected", "Combined P value (Fisher combination with robust dependence correction)"),
        "adj_P": ("FinaladjP_FisherCorrected", "Benjamini-Hochberg adjusted combined P value"),
        "n_tests": ("n_methods_tested", "Intensity tests run"),
        "n_tests_significant": ("n_methods_hit", "Intensity tests significant (vote)"),
        "count_posterior": ("count_posterior", "Posterior probability of enrichment, count branch"),
        "intensity_posterior": ("intensity_posterior", "Posterior probability of enrichment, intensity branch"),
        "fused_score": ("Fused_Score", "Fused interactome score (0-1) combining both branches"),
        "evidence": ("Evidence", "Branches supporting enrichment (Both, Intensity_only, ...)"),
        "called": ("called", f"Called by the atlas rule: {RULE}; bait itself excluded"),
    }, "integrated/long_results.tsv.gz", "integrate_ok_results.py")

    # ------------------------------------------------------------------------------------------ 2 calls
    calls = pd.read_csv(f"{IN}/tables/bait_binding_pairs.tsv.gz", sep="\t")
    assert len(calls) == N_CALLS_EXPECTED
    ps = pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t")
    ps["prior_evidence"] = prior_class(ps.support_category)
    calls = calls.merge(ps[["bait_gene", "prey", "prior_evidence"]].rename(columns={"prey": "binding_protein"}),
                        on=["bait_gene", "binding_protein"], how="left")
    calls["prior_evidence"] = calls.prior_evidence.fillna("no prior report")
    write(calls, "2_calls/calls.tsv.gz", 2, {
        "comparison_id": ("comparison_id", "Comparison identifier"),
        "project": ("PXD_ID", "Project identifier"),
        "collection": ("collection", "Source collection"),
        "technology": ("technology", "Labelling enzyme"),
        "bait_gene": ("bait_gene", "Bait gene"),
        "bait_condition": ("bait_condition", "Bait condition"),
        "protein": ("binding_protein", "Called protein (gene symbol)"),
        "uniprot": (lambda d: d.binding_protein.map(acc), "UniProt accession of the called protein"),
        "protein_name": ("binding_protein_name", "Protein name (UniProt)"),
        "protein_function_class": ("binding_function_class", "Functional class of the protein"),
        "protein_location_class": ("binding_location_class", "Location class of the protein (UniProt)"),
        "log2FC": ("logFC", "log2 fold change, bait vs control"),
        "P": ("P_value", "Combined P value"),
        "adj_P": ("adj_P_value", "Adjusted combined P value"),
        "fused_score": ("Fused_Score", "Fused interactome score (0-1)"),
        "evidence": ("Evidence", "Branches supporting enrichment"),
        "support_tier": ("Confidence", "High = supported by both quantification branches; Standard = intensity only"),
        "n_tests_significant": ("n_methods_hit", "Intensity tests significant (vote; >= 3 required)"),
        "n_baits_binding": ("n_baits_binding", "Atlas bait genes for which the protein is called"),
        "prior_evidence": ("prior_evidence", "Prior evidence for the bait gene-protein pair: known physical "
                                             "interaction, co-complex (CORUM), reported by proximity labelling, or no "
                                             "prior report"),
        "is_representative": ("is_representative", "From the representative comparison of the bait gene in the "
                                                   "project"),
        "is_background_carboxylase": ("is_background_carboxylase", "Endogenously biotinylated carboxylase "
                                                                   "(PC, PCCA/B, MCCC1/2, ACACA/B): background"),
    }, "integrated/tables/bait_binding_pairs.tsv.gz + network_support/pair_support.tsv.gz",
        "make_bait_binding_table.py, 3_atlas/network_comparison/annotate_binding_proteins.py")

    agg = calls.groupby(["bait_gene", "binding_protein"]).agg(max_fused=("Fused_Score", "max"),
                                                              high=("Confidence", lambda x: (x == "High").any()))
    ps = ps.join(agg, on=["bait_gene", "prey"])
    write(ps, "2_calls/pairs.tsv.gz", 2, {
        "bait_gene": ("bait_gene", "Bait gene"),
        "protein": ("prey", "Called protein (gene symbol)"),
        "uniprot": (lambda d: d.prey.map(acc), "UniProt accession"),
        "prior_evidence": ("prior_evidence", "Prior evidence for the pair (see calls.tsv.gz)"),
        "supporting_sources": ("supporting_sources", "Reference resources reporting the pair"),
        "n_sources": ("n_sources", "Number of reference resources reporting the pair"),
        "n_comparisons": ("n_comparisons", "Atlas comparisons in which the pair is called"),
        "n_projects": (lambda d: d.projects.fillna("").str.split(";").map(lambda x: len([y for y in x if y])),
                       "Projects in which the pair is called"),
        "projects": ("projects", "Projects in which the pair is called (;-separated)"),
        "max_fused_score": ("max_fused", "Highest fused score over the comparisons"),
        "any_high_support": ("high", "Called with High support tier in at least one comparison"),
        "BioGRID_physical": ("BioGRID_nonPL", "Reported in BioGRID by non-proximity physical methods"),
        "BioGRID_proximity": ("BioGRID_PL", "Reported in BioGRID by proximity labelling"),
        "BioPlex_293T": ("BioPlex_293T", "Reported in BioPlex 293T"),
        "BioPlex_HCT116": ("BioPlex_HCT116", "Reported in BioPlex HCT116"),
        "CORUM": ("CORUM", "Bait and protein share a CORUM complex"),
        "HuRI": ("HuRI", "Reported in HuRI (binary)"),
        "HumanCellMap": ("HumanCellMap", "Reported in the Human Cell Map (BioID)"),
        "IntAct_physical": ("IntAct_nonPL", "Reported in IntAct by non-proximity methods"),
        "IntAct_proximity": ("IntAct_PL", "Reported in IntAct by proximity labelling"),
    }, "integrated/network_support/pair_support.tsv.gz", "3_atlas/network_comparison/annotate_binding_proteins.py")

    # ------------------------------------------------------------------------------------------ 3 organisation
    pm = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t")
    ni = pd.read_csv(f"{IN}/proximity_map/integration_gain/proteins_needing_integration.tsv", sep="\t")
    pm["needs_integration"] = pm.protein.map(ni.set_index("prey").needs_integration).fillna(False).astype(bool)

    def status(d):
        s = np.select([d.confidence == "Not assigned", d.no_UniProt_location.astype(bool),
                       d.agrees_uniprot == True, d.agrees_uniprot == False],  # noqa: E712
                      ["not assigned (low-specificity neighbourhood)", "fills a gap (no UniProt location)",
                       "agrees with UniProt", "differs from UniProt"], "not evaluable")
        return pd.Series(s, index=d.index)
    write(pm, "3_organisation/protein_map.tsv", 3, {
        "protein": ("protein", "Protein (gene symbol)"),
        "uniprot": (lambda d: d.protein.map(acc), "UniProt accession"),
        "protein_name": ("protein_name", "Protein name (UniProt)"),
        "neighbourhood_id": ("component", "Neighbourhood (NMF component, 1-20)"),
        "neighbourhood": ("component_label", "Neighbourhood name"),
        "compartment": ("predicted_compartment", "Broader compartment of the neighbourhood"),
        "assignment_share": ("score", "Share of the protein's NMF weight in its top neighbourhood"),
        "second_neighbourhood": ("second_component_label", "Runner-up neighbourhood"),
        "second_share": ("second_score", "Share in the runner-up neighbourhood"),
        "reproducibility": ("reproducibility", "Fraction of refits on 80% of baits giving the same compartment"),
        "confidence": ("confidence", "High / Medium / Low / Not assigned (strength, coverage, reproducibility); "
                                     "evidence tiers, not probabilities"),
        "n_baits_binding": ("n_baits_binding", "Bait genes for which the protein is called"),
        "n_projects_binding": ("n_projects_binding", "Projects in which the protein is called"),
        "prediction_status": (status, "Relation to UniProt: agrees; differs (did not replicate in the temporal hold-out; "
                                      "treat with caution); fills a gap (no UniProt location; weaker positive trend in "
                                      "the hold-out, supported by organelle-IP); not evaluable; or not assigned"),
        "uniprot_location": ("uniprot_location", "UniProt subcellular location"),
        "HPA_location": ("HPA_location", "Human Protein Atlas immunofluorescence location"),
        "HPA_reliability": ("HPA_reliability", "HPA reliability grade"),
        "HumanCellMap_location": ("HCM_localization", "Human Cell Map localization"),
        "agrees_UniProt": ("agrees_uniprot", "Compartment agrees with UniProt (cross-fitted)"),
        "agrees_HPA": ("agrees_HPA", "Compartment agrees with HPA imaging"),
        "agrees_HumanCellMap": ("agrees_HCM", "Compartment agrees with the Human Cell Map"),
        "in_HumanCellMap": ("in_HumanCellMap", "Protein localized by the Human Cell Map"),
        "poorly_characterised": ("poorly_characterised", "UniProt annotation score <= 3 or uncharacterised name"),
        "needs_integration": ("needs_integration", "Placeable only by combining projects (no single project has "
                                                   ">= 2 binding baits)"),
        "nearest_neighbours": ("neighbours", "Ten nearest proteins in the map (cosine of bait profiles)"),
    }, "integrated/proximity_map/protein_localization_predictions.tsv", "proximity_map.py, integration_gain.py")

    comps = pd.read_csv(f"{IN}/proximity_map/nmf_components.tsv", sep="\t")
    rec = pd.read_csv(f"{IN}/proximity_map/stability/component_recovery.tsv", sep="\t").set_index("component")
    comps["recovery"] = comps.component.map(rec.recovery_rate)
    write(comps, "3_organisation/neighbourhoods.tsv", 3, {
        "neighbourhood_id": ("component", "Neighbourhood (NMF component)"),
        "neighbourhood": ("neighbourhood", "Curated name"),
        "compartment": ("compartment", "Broader compartment"),
        "n_proteins": ("n_preys", "Proteins assigned"),
        "top_GO_cellular_component": ("top_GO_CC", "Most enriched GO cellular-component term"),
        "GO_P": ("GO_P", "P value of that term"),
        "GO_term_2": ("GO_CC_2", "Second GO term"),
        "GO_term_3": ("GO_CC_3", "Third GO term"),
        "top_proteins": ("top_preys", "Highest-weighted proteins"),
        "top_baits": ("top_baits", "Highest-weighted baits"),
        "recovery_in_refits": ("recovery", "Fraction of 100 refits on 80% of baits recovering the neighbourhood"),
    }, "integrated/proximity_map/nmf_components.tsv", "proximity_map.py, nmf_stability.py")

    cl = pd.read_csv(f"{IN}/heatmap/bait_clusters.tsv", sep="\t")
    names = _cluster_names()
    write(cl, "3_organisation/bait_clusters.tsv", 3, {
        "bait_gene": ("bait_gene", "Bait gene"),
        "cluster": ("cluster", "Bait cluster (by labelling profile)"),
        "cluster_name": (lambda d: d.cluster.map(names), "Curated cluster name"),
        "bait_function_class": ("function_class", "Functional class of the bait"),
        "bait_location_class": ("location_class", "Location class of the bait (UniProt)"),
    }, "integrated/heatmap/bait_clusters.tsv", "bait_heatmaps.py, plot_fig1c_cluster_markers.py")

    core = pd.read_csv(f"{IN}/compartment_core/compartment_core_list.tsv", sep="\t")
    core = core[core.core]
    write(core, "3_organisation/compartment_cores.tsv", 3, {
        "compartment": ("compartment", "Bait compartment"),
        "protein": ("protein", "Core protein"),
        "uniprot": (lambda d: d.protein.map(acc), "UniProt accession"),
        "n_compartment_baits": ("n_compartment_baits", "Bait genes of the compartment"),
        "n_baits_binding": ("n_binding", "Of these, baits binding the protein"),
        "share_of_baits": ("share", "Share of the compartment's baits (quantified) binding the protein"),
        "share_other_compartments": ("share_other_compartments", "Share among baits of other compartments"),
        "n_projects": ("n_projects", "Projects supporting the membership"),
        "odds_ratio": ("odds_ratio", "Enrichment vs other compartments"),
        "adj_P": ("BH", "Benjamini-Hochberg adjusted P"),
        "protein_location": ("protein_location", "The protein's own location class (UniProt)"),
        "location_matches": ("protein_location_matches", "Protein location matches the compartment"),
    }, "integrated/compartment_core/compartment_core_list.tsv", "compartment_core_binding.py")

    sh = pd.read_csv(f"{IN}/shared_binding/protein_sharing.tsv", sep="\t")
    sh = sh[sh.sharing_class == "broad"].sort_values("share_all_projects", ascending=False)
    write(sh, "3_organisation/background_proteins.tsv", 3, {
        "protein": ("prey", "Protein called in >= 25% of projects regardless of bait (empirical background)"),
        "uniprot": (lambda d: d.prey.map(acc), "UniProt accession"),
        "share_of_projects": ("share_all_projects", "Share of all projects in which it is called"),
        "n_projects_binding": ("n_projects_binding", "Projects in which it is called"),
        "n_baits_binding": ("n_baits_binding", "Bait genes for which it is called"),
        "n_comparisons_binding": ("n_comparisons_binding", "Comparisons in which it is called"),
        "median_log2FC": ("median_logFC", "Median log2 fold change when called"),
        "HCM_control_frequency": ("HCM_control_frequency", "Frequency in Human Cell Map / CRAPome controls"),
        "is_background_carboxylase": ("is_background_carboxylase", "Endogenously biotinylated carboxylase"),
        "location_class": ("location_class", "Location class (UniProt)"),
        "function_class": ("function_class", "Functional class"),
    }, "integrated/shared_binding/protein_sharing.tsv", "shared_binding_proteins.py")

    # ------------------------------------------------------------------------------------------ 4 applications
    D = f"{IN}/disease"
    enr = pd.read_csv(f"{D}/enrichment_components.tsv", sep="\t")
    write(enr, "4_applications/disease_enrichment.tsv", 4, {
        "gene_set_family": ("family", "Gene-set family (OMIM, ClinVar, GWAS, cancer)"),
        "gene_set": ("gene_set", "Disease gene set"),
        "neighbourhood": ("unit", "Neighbourhood"),
        "n_neighbourhood": ("n_unit", "Proteins in the neighbourhood"),
        "n_gene_set": ("n_set", "Gene-set genes in the map"),
        "overlap": ("overlap", "Gene-set genes in the neighbourhood"),
        "expected": ("expected", "Expected overlap"),
        "odds_ratio": ("odds_ratio", "Odds ratio (Fisher)"),
        "P": ("P", "Fisher P"),
        "adj_odds_ratio": ("adj_odds_ratio", "Odds ratio adjusted for baits binding/quantifying and annotation "
                                             "score (logistic regression)"),
        "adj_P": ("adj_P", "P of the adjusted test"),
        "BH": ("BH", "Benjamini-Hochberg of P"),
        "significant": ("significant", "BH <= 0.05, adjusted P <= 0.05 and odds ratio > 1"),
        "genes": ("genes", "Overlapping genes"),
    }, "integrated/disease/enrichment_components.tsv", "disease_neighbourhood_enrichment.py")
    auc = pd.read_csv(f"{D}/candidates/auc.tsv", sep="\t")
    write(auc, "4_applications/disease_prediction_performance.tsv", 4, {
        "gene_set_family": ("family", "Gene-set family"), "gene_set": ("gene_set", "Disease class"),
        "n_genes": ("n_genes", "Known genes in the map"),
        "AUC_map_neighbours": ("auc_map", "ROC AUC of the neighbour score (25 nearest neighbours, own label excluded)"),
        "AUC_neighbourhood_only": ("auc_component", "ROC AUC of neighbourhood membership alone"),
        "AUC_bait_count": ("auc_bait_count", "ROC AUC of the number of baits binding (bias control)"),
        "AUC_random_mean": ("auc_null_mean", "Mean AUC of bait-count-matched random gene sets"),
        "AUC_random_95th": ("auc_null_95", "95th percentile of the random AUCs"),
        "P_random": ("P_null", "Empirical P vs random sets"),
    }, "integrated/disease/candidates/auc.tsv", "disease_candidate_prediction.py")
    cand = pd.read_csv(f"{D}/candidates/top_candidates.tsv", sep="\t")
    write(cand, "4_applications/disease_candidates.tsv", 4, {
        "disease_class": ("gene_set", "Disease class"), "rank": ("rank", "Rank among non-member proteins"),
        "protein": ("protein", "Candidate protein"), "uniprot": (lambda d: d.protein.map(acc), "UniProt accession"),
        "protein_name": ("protein_name", "Protein name"), "score": ("score", "Neighbour score"),
        "known_disease_neighbours": ("known_disease_neighbours", "Known disease genes among its map neighbours"),
        "neighbourhood": ("predicted_neighbourhood", "Map neighbourhood"),
        "confidence": ("confidence", "Map confidence"),
        "shares_CORUM_complex_with_known": ("shares_CORUM_complex_with_known", "Shares a CORUM complex with a known "
                                                                               "gene of the class"),
        "outside_known_complexes": ("novel", "Not a member of a known disease complex of the class"),
        "ClinVar_pathogenic_same_class": ("ClinVar_PLP_same_disease", "ClinVar pathogenic/likely pathogenic for the "
                                                                      "same class (not in the OMIM training set)"),
    }, "integrated/disease/candidates/top_candidates.tsv", "disease_candidate_prediction.py")
    cv = pd.read_csv(f"{D}/candidates/clinvar_validation.tsv", sep="\t")
    write(cv, "4_applications/disease_candidates_clinvar_check.tsv", 4,
          {c: (c, d) for c, d in [("gene_set", "Disease class"),
                                  ("top_candidates", "Top 1% candidates"),
                                  ("clinvar_only_in_top", "Of these, ClinVar pathogenic genes outside OMIM training"),
                                  ("P", "Fisher P vs other proteins"),
                                  ("q", "Benjamini-Hochberg adjusted P across the disease classes"),
                                  ("novel_candidates", "Top candidates outside known disease complexes"),
                                  ("clinvar_only_in_novel", "Of these, ClinVar-supported"),
                                  ("P_novel", "Fisher P, candidates outside known complexes"),
                                  ("q_novel", "Benjamini-Hochberg adjusted P_novel across the disease classes"),
                                  ("genes", "ClinVar-supported candidates"),
                                  ("genes_novel", "ClinVar-supported candidates outside known complexes")]},
          "integrated/disease/candidates/clinvar_validation.tsv", "disease_candidate_prediction.py")
    vc = pd.read_csv(f"{IN}/validation_candidates/validation_candidates.tsv", sep="\t")
    write(vc, "4_applications/validation_candidates.tsv", 4,
          {c: (c, d) for c, d in [("tier", "A: no HPA imaging; B: HPA disagrees; C: HPA agrees (positive control)"),
                                  ("protein", "Protein"), ("protein_name", "Protein name"),
                                  ("predicted_compartment", "Predicted compartment"),
                                  ("component_label", "Neighbourhood"), ("score", "Assignment share"),
                                  ("reproducibility", "Reproducibility in refits"),
                                  ("n_baits_binding", "Baits binding"), ("n_projects_binding", "Projects binding"),
                                  ("in_HumanCellMap", "Localized by the Human Cell Map"),
                                  ("HPA_location", "HPA location"), ("HPA_reliability", "HPA reliability"),
                                  ("why_poorly_characterised", "Reason it counts as poorly characterised"),
                                  ("neighbours", "Nearest map neighbours"),
                                  ("marker", "Suggested co-staining marker"), ("priority_score", "Ranking score")]},
          "integrated/validation_candidates/validation_candidates.tsv", "select_validation_candidates.py")
    wq = f"{IN}/wt1_query"
    for f, desc in [("neighbourhood_enrichment.tsv", "WT1 partners by held-out neighbourhood"),
                    ("bait_placement.tsv", "WT1 bait placed on the held-out map"),
                    ("nearest_baits.tsv", "Atlas baits closest to WT1"),
                    ("network_nodes.tsv", "High-confidence WT1 partners")]:
        d = pd.read_csv(f"{wq}/{f}", sep="\t")
        write(d, f"4_applications/wt1_query_example/{f}", 4, {c: (c, desc if i == 0 else "") for i, c in
                                                                enumerate(d.columns)},
              f"integrated/wt1_query/{f}", "wt1_query.py")

    # ------------------------------------------------------------------------------------------ docs, ST, manifest
    dd = pd.DataFrame(DICT, columns=["file", "column", "description"])
    dd.to_csv(f"{OUT}/data_dictionary.tsv", sep="\t", index=False)
    # manuscript Supplementary Tables 1-8 (numbered by first citation), built from the files just written
    import make_supplementary_tables as mst
    mst.OUT = f"{OUT}/Supplementary_Tables"
    if os.path.isdir(mst.OUT):
        shutil.rmtree(mst.OUT)
    for k in ("ST1", "ST2", "ST3", "ST4", "ST5", "ST6", "ST7", "ST8"):
        mst.TABLES[k]()

    man = pd.DataFrame(MANIFEST, columns=["file", "layer", "rows", "columns", "source", "script"])
    man["md5"] = [hashlib.md5(open(f"{OUT}/{f}", "rb").read()).hexdigest() for f in man.file]
    man.to_csv(f"{OUT}/MANIFEST.tsv", sep="\t", index=False)
    readme(man)
    open(f"{OUT}/LICENSE.txt", "w").write(
        "The Human Proximity Atlas data are released under the Creative Commons Attribution 4.0 International "
        "licence (CC BY 4.0): https://creativecommons.org/licenses/by/4.0/\n")
    print(man[["file", "rows", "columns"]].to_string(index=False))
    print(f"release written to {OUT}")


def readme(man):
    n = dict(zip(man.file, man.rows))
    txt = f"""# Human Proximity Atlas v{VERSION}

A reanalysis of public proximity-labelling proteomics (BioID, TurboID, miniTurbo, APEX) with ProxLabToolkit, integrated
into bait-protein calls, a protein proximity map and disease applications. Release built {date.today().isoformat()}.

**Call rule:** {RULE}. The bait protein itself is not counted. Statistics use ProxLabToolkit with the robust
dependence correction for the combined P value.

## Contents

| Layer | File | Rows | What it is |
|---|---|---|---|
| 1 Experiments | `1_experiments/projects.tsv` | {n['1_experiments/projects.tsv']:,} | Projects (data sets) analysed |
| | `1_experiments/comparisons.tsv` | {n['1_experiments/comparisons.tsv']:,} | Bait-vs-control comparisons in the atlas |
| | `1_experiments/comparisons_excluded.tsv` | {n['1_experiments/comparisons_excluded.tsv']:,} | Comparisons excluded by QC, with the reason |
| | `1_experiments/comparison_statistics.tsv.gz` | {n['1_experiments/comparison_statistics.tsv.gz']:,} | Every tested protein in every comparison, with statistics and the call |
| 2 Calls | `2_calls/calls.tsv.gz` | {n['2_calls/calls.tsv.gz']:,} | Calls: one row per comparison and called protein |
| | `2_calls/pairs.tsv.gz` | {n['2_calls/pairs.tsv.gz']:,} | Unique bait gene-protein pairs with prior evidence and reproducibility |
| 3 Organisation | `3_organisation/protein_map.tsv` | {n['3_organisation/protein_map.tsv']:,} | Neighbourhood, compartment, confidence and neighbours per protein |
| | `3_organisation/neighbourhoods.tsv` | {n['3_organisation/neighbourhoods.tsv']:,} | The map's neighbourhoods |
| | `3_organisation/bait_clusters.tsv` | {n['3_organisation/bait_clusters.tsv']:,} | Bait clusters by labelling profile |
| | `3_organisation/compartment_cores.tsv` | {n['3_organisation/compartment_cores.tsv']:,} | Compartment-associated core proteins |
| | `3_organisation/background_proteins.tsv` | {n['3_organisation/background_proteins.tsv']:,} | Broadly bound proteins: an empirical background list |
| 4 Applications | `4_applications/disease_*.tsv` | | Disease enrichment, prediction performance, candidates, ClinVar check |
| | `4_applications/validation_candidates.tsv` | {n['4_applications/validation_candidates.tsv']:,} | Shortlist for experimental validation |
| | `4_applications/wt1_query_example/` | | Worked example: interpreting a new data set (WT1) against the atlas |

`Supplementary_Tables/` holds the manuscript's Supplementary Tables 1-8 (.xlsx; README and column descriptions in each). `data_dictionary.tsv` describes
every column; `MANIFEST.tsv` lists rows, columns, MD5 checksum, source and generating script for each file.

## Identifiers
Proteins: HGNC gene symbol (`protein`, `bait_gene`) and UniProt accession (`uniprot`). Comparisons: `comparison_id`
= bait gene|project|comparison. Projects: ProteomeXchange (PXD) or MassIVE identifiers.

## Reading the protein map
`confidence` (High / Medium / Low) summarises assignment strength, bait and project coverage and reproducibility under
bait resampling; it is an evidence tier, not a probability. `prediction_status` relates each assignment to UniProt.
Assignments that **differ from UniProt** did not replicate as a class in a temporal hold-out test (later experiments
did not label these proteins preferentially), and organelle-IP proteomics sided with UniProt for most of them, so treat
them as hypotheses needing direct validation. Assignments that **fill a gap** (no UniProt location) showed a weaker
positive trend in the hold-out test and agreed with organelle-IP labels well above chance. Validation operates at the
compartment level; finer neighbourhood distinctions are not independently validated.

## Licence
Data: CC BY 4.0 (`LICENSE.txt`). Please cite the accompanying article.
"""
    open(f"{OUT}/README.md", "w").write(txt)


if __name__ == "__main__":
    main()
