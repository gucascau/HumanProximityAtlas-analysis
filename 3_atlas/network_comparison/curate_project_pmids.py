#!/usr/bin/env python3
"""Project PubMed IDs with the authors' curation applied (2026-12-23, metadata_curation.py / Supplementary Table 1).

Starts from Datasets/Annotations/project_pmids.tsv (collect_project_pmids.py: repository record, then Europe PMC),
replaces the PMID wherever the curated table gives one (source = curated), and recomputes the BioGRID 5.0.262
confirmation columns (physical interactions from that PMID involving one of the project's bait genes) for the
changed rows, exactly as collect_project_pmids.py does. No web access.
Output: Results/BaitInteractomes/integrated/annotation/project_pmids_curated.tsv (read by compare_to_authors.py)
Usage: python3 curate_project_pmids.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, "3_atlas/assembly")]
import os

import pandas as pd

import metadata_curation

B = _HPA_ROOT
SRC = f"{B}/Datasets/Annotations/project_pmids.tsv"
OUT = f"{B}/Results/BaitInteractomes/integrated/annotation/project_pmids_curated.tsv"
BG = f"{B}/Datasets/PublishedNetwork/BioGRID/BIOGRID-ORGANISM-Homo_sapiens-5.0.262.tab3.txt"


def main():
    pm = pd.read_csv(SRC, sep="\t", dtype=str, keep_default_na=False)
    cur = metadata_curation.projects().pubmed_id
    summ = pd.read_csv(f"{B}/Results/BaitInteractomes/integrated/tables/bait_binding_summary.tsv", sep="\t")
    baits = summ.groupby("PXD_ID").bait_gene.apply(set)
    new = pm.PXD.map(cur).fillna("")
    changed = (new != "") & (new != pm.pmid)
    print("curated PMIDs: replace", int(((pm.pmid != "") & changed).sum()), "| fill", int(((pm.pmid == "") & changed).sum()),
          "| unchanged", int(((new != "") & ~changed).sum()), "| no curated value", int((new == "").sum()))
    bg = pd.read_csv(BG, sep="\t", dtype=str, usecols=["Official Symbol Interactor A", "Official Symbol Interactor B",
                                                         "Experimental System", "Experimental System Type",
                                                         "Publication Source"])
    bg = bg[bg["Experimental System Type"] == "physical"]
    bg["pmid"] = bg["Publication Source"].str.replace("PUBMED:", "", regex=False)
    by_pmid = dict(tuple(bg.groupby("pmid")))
    for i in pm.index[changed]:
        old, p = pm.at[i, "pmid"], new[i]
        b = by_pmid.get(p, pd.DataFrame(columns=bg.columns))
        bs = baits.get(pm.at[i, "PXD"], set())
        hit = b[b["Official Symbol Interactor A"].isin(bs) | b["Official Symbol Interactor B"].isin(bs)]
        pm.loc[i, ["pmid", "source"]] = [p, f"{metadata_curation.SOURCE}; was {old or 'none'}"]
        pm.loc[i, ["n_bait_genes", "n_biogrid_records_pmid", "n_biogrid_bait_records"]] = \
            [str(len(bs)), str(len(b)), str(len(hit))]
        pm.at[i, "biogrid_systems"] = ";".join(sorted(set(hit["Experimental System"])))
        pm.at[i, "biogrid_baits_covered"] = str(len(bs & (set(hit["Official Symbol Interactor A"]) |
                                                          set(hit["Official Symbol Interactor B"]))))
        print(f"  {pm.at[i, 'PXD']}: {old or '-'} -> {p}; BioGRID records {len(b)}, with baits {len(hit)} "
              f"({pm.at[i, 'biogrid_systems']})")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    pm.to_csv(OUT, sep="\t", index=False)
    pl = pm.biogrid_systems.str.contains("Proximity Label-MS", na=False) & (pm.n_biogrid_bait_records.astype(int) > 0)
    print(f"written {OUT}: {len(pm)} projects, {int((pm.pmid != '').sum())} with PMID, {int(pl.sum())} with BioGRID "
          "'Proximity Label-MS' records for their baits (author comparison)")


if __name__ == "__main__":
    main()
