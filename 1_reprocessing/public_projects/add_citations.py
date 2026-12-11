#!/usr/bin/env python3
"""Add publication citations to Results/PLStream/PL_dataset_summary.tsv.

For each PXD:
  1. repository record: ProteomeCentral PROXI 'publications' (all repositories) and PRIDE 'references'
  2. otherwise Europe PMC: papers whose text cites the PXD accession (earliest hit = likely the
     original data paper; flagged as such because it may be a re-use paper)
Adds columns: citation, doi, pmid, citation_source. Results are cached in .citation_cache.json.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import json
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

OUT = _HPA_ROOT + "/Results/PLStream"
CACHE = f"{OUT}/.citation_cache.json"


def get_json(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception:
            time.sleep(5 * (i + 1))
    return None


def epmc(query):
    """First Europe PMC hit for a query, oldest first, as (citation, doi, pmid)."""
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=5&sort=P_PDATE_D%20asc&query="
           + urllib.parse.quote(query))
    d = get_json(url) or {}
    for h in d.get("resultList", {}).get("result", []):
        cit = f"{h.get('authorString', '').rstrip('.')}. {h.get('title', '').rstrip('.')}. " \
              f"{h.get('journalTitle', h.get('bookOrReportDetails', {}).get('publisher', ''))} " \
              f"({h.get('pubYear', '')})"
        if h.get("journalVolume"):
            cit += f" {h['journalVolume']}"
        if h.get("pageInfo"):
            cit += f":{h['pageInfo']}"
        return cit.strip(), h.get("doi", ""), h.get("pmid", "")
    return None


def lookup(pxd):
    # 1. ProteomeCentral record (covers PRIDE and MassIVE submissions)
    d = get_json(f"https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets/{pxd}") or {}
    pmids, dois, lines = [], [], []
    for pub in d.get("publications", []) or []:
        for ident in pub.get("identifiers", []) or []:
            acc, val = str(ident.get("accession", "")), str(ident.get("value", ""))
            if "pubmed" in acc.lower() or acc == "MS:1000879":
                pmids.append(re.sub(r"\D", "", val))
            elif "doi" in acc.lower() or acc == "MS:1001922":
                dois.append(val.replace("https://doi.org/", ""))
        for ref in pub.get("referenceLine", []) or [pub.get("referenceLine", "")]:
            if ref:
                lines.append(str(ref))
    # PRIDE's own record often has the full reference line
    if not pmids and not dois:
        p = get_json(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}") or {}
        for ref in p.get("references", []) or []:
            if ref.get("pubmedId") and str(ref["pubmedId"]) != "0":
                pmids.append(str(ref["pubmedId"]))
            if ref.get("doi"):
                dois.append(ref["doi"])
            if ref.get("referenceLine"):
                lines.append(ref["referenceLine"])
    pmids = [p for p in pmids if p and p != "0"]
    if pmids or dois:
        q = f"EXT_ID:{pmids[0]} AND SRC:MED" if pmids else f'DOI:"{dois[0]}"'
        hit = epmc(q)                                   # formatted citation from the identifier
        if hit:
            return dict(citation=hit[0], doi=hit[1] or (dois[0] if dois else ""),
                        pmid=hit[2] or (pmids[0] if pmids else ""), citation_source="repository record")
        return dict(citation=lines[0] if lines else "", doi=dois[0] if dois else "",
                    pmid=pmids[0] if pmids else "", citation_source="repository record")
    # 2. Europe PMC full-text mention of the accession
    hit = epmc(f'"{pxd}"')
    if hit:
        return dict(citation=hit[0], doi=hit[1], pmid=hit[2],
                    citation_source="Europe PMC (paper citing the accession; verify)")
    return dict(citation="no publication found", doi="", pmid="", citation_source="none")


def main():
    df = pd.read_csv(f"{OUT}/PL_dataset_summary.tsv", sep="\t")
    df = df.drop(columns=[c for c in ("citation", "doi", "pmid", "citation_source") if c in df], errors="ignore")
    try:
        cache = json.load(open(CACHE))
    except (OSError, ValueError):
        cache = {}
    todo = [p for p in df.PXD if p not in cache]
    with ThreadPoolExecutor(4) as ex:
        for p, r in zip(todo, ex.map(lookup, todo)):
            cache[p] = r
    json.dump(cache, open(CACHE, "w"))
    cit = pd.DataFrame.from_dict(cache, orient="index").rename_axis("PXD").reset_index()
    df = df.merge(cit, on="PXD", how="left")
    title_at = list(df.columns).index("title")              # put citation columns right after the title
    cols = list(df.columns[:title_at + 1]) + ["citation", "doi", "pmid", "citation_source"]
    df = df[cols + [c for c in df.columns if c not in cols]]
    df.to_csv(f"{OUT}/PL_dataset_summary.tsv", sep="\t", index=False)
    print(df.citation_source.value_counts().to_string())


if __name__ == "__main__":
    main()
