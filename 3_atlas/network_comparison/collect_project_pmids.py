#!/usr/bin/env python3
"""PubMed IDs of the publications behind the PLStream / ProxLabelTest projects with QC-passing comparisons.

Sources, in order:
  1 repository record (Datasets/Annotations/project_text/<PXD>.json): PRIDE 'references' (pubmedID, or a
    DOI resolved to a PMID via Europe PMC) or MassIVE/PROXI 'publications' (PubMed identifier)
  2 Europe PMC full-text search for the PXD (and MassIVE MSV) accession; earliest-published hit that is
    a research article
Confirmation: BioGRID 5.0.262 physical interactions from that PMID that involve one of the project's
bait genes (n_biogrid_bait_records); > 0 means BioGRID holds (part of) the authors' reported interactions.
Output: Datasets/Annotations/project_pmids.tsv
Usage: python3 collect_project_pmids.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import json
import time
import urllib.parse
import urllib.request

import pandas as pd

B = _HPA_ROOT
TEXT = f"{B}/Datasets/Annotations/project_text"
OUT = f"{B}/Datasets/Annotations/project_pmids.tsv"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=lite&pageSize=25&query="


def get_json(url):
    for a in range(3):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}),
                                                     timeout=60).read())
        except Exception:
            time.sleep(3 * (a + 1))
    return {}


def doi_to_pmid(doi):
    r = get_json(EPMC + urllib.parse.quote(f'DOI:"{doi}"'))
    hits = r.get("resultList", {}).get("result", [])
    return hits[0].get("pmid", "") if hits else ""


def from_record(pxd):
    d = json.load(open(f"{TEXT}/{pxd}.json")).get("raw", {})
    for ref in d.get("references", []) or []:
        pm = str(ref.get("pubmedID") or ref.get("pubmedId") or "")
        if pm and pm != "0":
            return pm, "PRIDE record"
        if ref.get("doi"):
            pm = doi_to_pmid(ref["doi"].rstrip("."))
            if pm:
                return pm, "PRIDE record (DOI)"
    for pub in d.get("publications", []) or []:
        for t in (pub if isinstance(pub, list) else [pub]):
            if isinstance(t, dict) and t.get("name") == "PubMed identifier" and str(t.get("value", "")).isdigit():
                return str(t["value"]), "MassIVE record"
    return "", ""


def from_epmc(ids):
    q = " OR ".join(f'"{i}"' for i in ids)
    hits = get_json(EPMC + urllib.parse.quote(q)).get("resultList", {}).get("result", [])
    hits = [h for h in hits if h.get("pmid") and "preprint" not in str(h.get("pubType", "")).lower()]
    if not hits:
        return "", ""
    hits.sort(key=lambda h: (h.get("firstPublicationDate") or h.get("pubYear") or "9999"))
    return hits[0]["pmid"], f"Europe PMC accession search ({len(hits)} hits)"


def main():
    summ = pd.read_csv(f"{B}/Results/BaitInteractomes/integrated/tables/bait_binding_summary.tsv", sep="\t")
    proj = summ.groupby("PXD_ID").agg(MSV=("MassIVE_ID", "first"), bait_genes=("bait_gene", lambda x: sorted(set(x))))
    bg = pd.read_csv(f"{B}/Datasets/PublishedNetwork/BioGRID/BIOGRID-ORGANISM-Homo_sapiens-5.0.262.tab3.txt", sep="\t",
                     dtype=str, usecols=["Official Symbol Interactor A", "Official Symbol Interactor B",
                                         "Experimental System", "Experimental System Type", "Publication Source"])
    bg = bg[bg["Experimental System Type"] == "physical"]
    bg["pmid"] = bg["Publication Source"].str.replace("PUBMED:", "", regex=False)
    by_pmid = dict(tuple(bg.groupby("pmid")))

    rows = []
    for pxd, r in proj.iterrows():
        pm, src = from_record(pxd)
        ids = [pxd] + ([r.MSV] if isinstance(r.MSV, str) and r.MSV.startswith("MSV") else [])
        pm2, src2 = from_epmc(ids)
        if not pm:
            pm, src = pm2, src2
        b = by_pmid.get(pm, pd.DataFrame(columns=bg.columns))
        baits = set(r.bait_genes)
        hit = b[b["Official Symbol Interactor A"].isin(baits) | b["Official Symbol Interactor B"].isin(baits)]
        rows.append(dict(PXD=pxd, MSV=r.MSV if isinstance(r.MSV, str) else "", pmid=pm, source=src,
                         epmc_pmid=pm2, epmc_agrees=(pm2 == pm) if pm2 else "",
                         n_bait_genes=len(baits), n_biogrid_records_pmid=len(b), n_biogrid_bait_records=len(hit),
                         biogrid_systems=";".join(sorted(set(hit["Experimental System"]))),
                         biogrid_baits_covered=len(baits & (set(hit["Official Symbol Interactor A"]) |
                                                            set(hit["Official Symbol Interactor B"])))))
        time.sleep(0.3)
    out = pd.DataFrame(rows)
    out.to_csv(OUT, sep="\t", index=False)
    print(f"projects: {len(out)}; with PMID: {(out.pmid != '').sum()} "
          f"({out.source.str.split(' ').str[0].value_counts().to_dict()}); "
          f"PMID in BioGRID with the project's baits: {(out.n_biogrid_bait_records > 0).sum()}")
    print(out.biogrid_systems.str.contains("Proximity Label-MS").sum(), "projects with BioGRID 'Proximity Label-MS' records")
    with pd.option_context("display.width", 220, "display.max_colwidth", 40):
        print(out[["PXD", "pmid", "source", "epmc_agrees", "n_bait_genes", "n_biogrid_bait_records",
                   "biogrid_baits_covered", "biogrid_systems"]].to_string(index=False))


if __name__ == "__main__":
    main()
