#!/usr/bin/env python3
"""Curated project and comparison metadata (2026-12-23), from the author-checked Supplementary Table 1
(ST1_projects_and_comparisons_QS.xlsx). Values here replace the automatically derived ones.

  curation/project_metadata.tsv      project: repository, MassIVE_id, pubmed_id, technology, cell_line (';' = several)
  curation/comparison_metadata.tsv   atlas comparison: technology (enzyme family), enzyme_detail
  curation/excluded_bait_genes.tsv   comparisons excluded by QC whose bait label was corrected ('_controls' etc. =
                                     not a bait comparison: control, marker, toxin or DNA-element runs)

Used by make_bait_binding_table.py (technology, enzyme_detail, repository), make_project_summary.py (all project
fields), compare_cell_conditions.py (cell line), curate_project_pmids.py (PubMed IDs) and make_release.py
(excluded-comparison bait labels).
"""
import os

import pandas as pd

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "curation")
SOURCE = "curated (Supplementary Table 1, 2026-12-23)"

# cell-line names of project_metadata.tsv -> the groups of compare_cell_conditions.py (close derivatives merged)
CELL_GROUP = {"HEK293": "HEK293", "HEK293T": "HEK293", "AD-293": "HEK293", "Flp-In T-REx 293": "HEK293",
              "BJ-5ta": "fibroblast", "primary human fibroblasts": "fibroblast",
              "iPSC-derived neurons (i3Neurons)": "iPSC-derived"}


def _read(name):
    return pd.read_csv(f"{D}/{name}", sep="\t", dtype=str, keep_default_na=False)


def projects():
    """DataFrame indexed by project with repository, MassIVE_id, pubmed_id, technology, cell_line ('' = unknown)."""
    return _read("project_metadata.tsv").set_index("project")


def comparisons():
    return _read("comparison_metadata.tsv").set_index("comparison_id")


def excluded_bait_genes():
    return _read("excluded_bait_genes.tsv").set_index("comparison_id").bait_gene


def cell_lines(project):
    """List of curated cell lines of a project ([] if unknown)."""
    p = projects()
    v = p.cell_line.get(project, "")
    return [x.strip() for x in v.split(";") if x.strip()]


def cell_group(name):
    return CELL_GROUP.get(name, name)


def apply_to_comparisons(meta):
    """meta indexed by comparison_id with technology, enzyme_detail, repository, MassIVE_ID, PXD_ID: curated values
    replace derived ones where a curated value exists. Returns a copy."""
    meta = meta.copy()
    c = comparisons()
    hit = meta.index.intersection(c.index)
    for col in ("technology", "enzyme_detail"):
        v = c.loc[hit, col]
        v = v[v != ""]
        meta.loc[v.index, col] = v
    p = projects()
    for col, src in (("repository", "repository"), ("MassIVE_ID", "MassIVE_id")):
        v = meta.PXD_ID.map(p[src]).fillna("")
        meta.loc[v != "", col] = v[v != ""]
    return meta
