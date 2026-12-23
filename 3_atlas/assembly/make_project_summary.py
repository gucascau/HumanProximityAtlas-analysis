#!/usr/bin/env python3
"""One row per project that went through ProxLabToolkit: repository, technology, cell line, publication,
comparisons run / passing QC, bait genes, binding pairs, published-support enrichment, recall vs the
authors, reliability tier.
Inputs: bait_index.tsv (all comparisons), integrated/tables/bait_binding_summary.tsv (QC-passing),
cell_condition_comparison/comparison_context.tsv, sensitivity/project_tiers.tsv,
author_comparison/author_comparison_by_project.tsv, Datasets/Annotations/project_pmids.tsv; curated values from
metadata_curation.py (2026-12-23) replace repository, MassIVE ID, PubMed ID, technology and cell line.
Output: Results/BaitInteractomes/integrated/tables/project_summary.{tsv,xlsx}
Usage: python3 make_project_summary.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import pandas as pd

B = _HPA_ROOT
BI = f"{B}/Results/BaitInteractomes"
IN = f"{BI}/integrated"
DUP = {"PXD058982": "PXD013527"}


def main():
    idx = pd.read_csv(f"{BI}/bait_index.tsv", sep="\t")
    idx["PXD"] = idx.dataset.str.split("_").str[0]
    idx = idx[idx.bait_gene != "_markers"]
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    ctx = pd.read_csv(f"{IN}/cell_condition_comparison/comparison_context.tsv", sep="\t")
    tiers = pd.read_csv(f"{IN}/sensitivity/project_tiers.tsv", sep="\t").set_index("project")
    auth = pd.read_csv(f"{IN}/author_comparison/author_comparison_by_project.tsv", sep="\t").set_index("PXD")
    pmf = f"{IN}/annotation/project_pmids_curated.tsv"   # 2026-12-23: authors' curated PMIDs (curate_project_pmids.py)
    pm = pd.read_csv(pmf if _os.path.exists(pmf) else f"{B}/Datasets/Annotations/project_pmids.tsv", sep="\t", dtype=str).set_index("PXD")

    run = idx.groupby("PXD").agg(collection=("collection", lambda x: ";".join(sorted(set(x)))),
                                 comparisons_run=("comparison", "size"),
                                 comparisons_done=("status", lambda x: (x == "DONE").sum()),
                                 comparisons_qc_pass=("qc_flag", lambda x: (x == "ok").sum()),
                                 bait_genes_run=("bait_gene", "nunique"),
                                 qc_flags=("qc_flag", lambda x: ";".join(f"{k}:{v}" for k, v in x.value_counts().items())))
    ok = summ.groupby("PXD_ID").agg(repository=("repository", "first"), MassIVE_ID=("MassIVE_ID", "first"),
                                    technology=("technology", lambda x: ";".join(sorted(set(x.dropna())))),
                                    bait_genes_qc_pass=("bait_gene", "nunique"),
                                    bait_genes=("bait_gene", lambda x: ",".join(sorted(set(x)))[:300]),
                                    binding_pairs=("n_binding_proteins", "sum"),
                                    median_binding_per_comparison=("n_binding_proteins", "median"))
    cl = ctx[ctx.cell_line != "unknown"].groupby("PXD_ID").agg(
        cell_line=("cell_line", lambda x: ";".join(sorted(set(x)))), cell_line_source=("cell_line_source", "first"))
    t = run.join(ok, how="left").join(cl, how="left")
    t["project_counted_as"] = [DUP.get(p, p) for p in t.index]
    t["pmid"] = t.index.map(pm.pmid)
    t["reliability_tier"] = t.project_counted_as.map(tiers.tier)
    t["tier_basis"] = t.project_counted_as.map(tiers.basis)
    t["support_odds_ratio"] = t.project_counted_as.map(tiers.support_odds_ratio)
    t["recall_vs_authors"] = t.index.map(auth.recall)
    t.loc[t.index.isin(DUP), "tier_basis"] = "re-deposit of " + t.loc[t.index.isin(DUP), "project_counted_as"]
    t.loc[t.comparisons_qc_pass == 0, "tier_basis"] = "no QC-passing comparison"
    # 2026-12-23: repository, MassIVE ID, PubMed ID, technology and cell line curated by the authors (Supplementary
    # Table 1, metadata_curation.py); they replace the derived values for every project, QC-passing or not.
    import metadata_curation
    cur = metadata_curation.projects()
    for col, src in (("repository", "repository"), ("MassIVE_ID", "MassIVE_id"), ("pmid", "pubmed_id"),
                     ("technology", "technology"), ("cell_line", "cell_line")):
        v = t.index.to_series().map(cur[src]).fillna("")
        t.loc[v != "", col] = v[v != ""]
        if col == "cell_line":
            t.loc[v != "", "cell_line_source"] = metadata_curation.SOURCE
    cols = ["collection", "repository", "MassIVE_ID", "pmid", "technology", "cell_line", "cell_line_source",
            "comparisons_run", "comparisons_done", "comparisons_qc_pass", "qc_flags", "bait_genes_run",
            "bait_genes_qc_pass", "binding_pairs", "median_binding_per_comparison", "support_odds_ratio",
            "recall_vs_authors", "reliability_tier", "tier_basis", "project_counted_as", "bait_genes"]
    t = t[cols].sort_values(["reliability_tier", "bait_genes_qc_pass"], ascending=[True, False], na_position="last")
    t.index.name = "PXD"
    t.to_csv(f"{IN}/tables/project_summary.tsv", sep="\t")
    with pd.ExcelWriter(f"{IN}/tables/project_summary.xlsx") as xw:
        t.to_excel(xw, sheet_name="projects")

    qc = t[t.comparisons_qc_pass > 0]
    print(f"projects run through ProxLabToolkit: {len(t)}; with >= 1 QC-passing comparison: {len(qc)} "
          f"(unique after duplicate: {qc.project_counted_as.nunique()}); none passing: {(t.comparisons_qc_pass == 0).sum()}")
    print("comparisons run / done / QC pass:", t.comparisons_run.sum(), t.comparisons_done.sum(), t.comparisons_qc_pass.sum())
    print("technology (QC-passing projects):", qc.technology.value_counts().to_dict())
    print("repository:", qc.repository.value_counts().to_dict())
    print("cell line known:", qc.cell_line.notna().sum(), "| PMID:", qc.pmid.notna().sum(),
          "| author comparison:", qc.recall_vs_authors.notna().sum())
    print("tiers:", qc.drop_duplicates("project_counted_as").reliability_tier.value_counts().sort_index().to_dict())
    print("bait genes per project: median", qc.bait_genes_qc_pass.median(), "| single-bait projects:",
          (qc.bait_genes_qc_pass == 1).sum(), "| >= 10 baits:", (qc.bait_genes_qc_pass >= 10).sum())
    print("no QC-passing comparison:", t.index[t.comparisons_qc_pass == 0].tolist())


if __name__ == "__main__":
    main()
