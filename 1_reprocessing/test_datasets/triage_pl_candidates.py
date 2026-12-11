#!/usr/bin/env python3
"""Metadata triage of human proximity-labeling candidates (no raw data downloaded).

For each label-free/DDA candidate with a named labeling method, fetch the project description
(ProteomeCentral PROXI) and raw file names (PRIDE API, or the GNPS2 MassIVE file cache), then flag:
  - hidden TMT / SILAC / DIA / site-level designs mentioned only in the description
  - control runs (file names or description: GFP, empty vector, BirA-only, mock, parental, no biotin ...)
  - replicate structure (R1/R2/R3, rep, BR ...)
and assign a tier:  A = controls + >=3 replicates evident,  B = plausible but needs a look,
C = likely unsuitable for ProxLabToolkit.
Output: Datasets/ProxLabelTest/human_PL_triage.tsv
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import json
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

BASE = _HPA_ROOT + "/Datasets/ProxLabelTest"
RAW_EXT = re.compile(r"\.(raw|wiff|d\.zip|d\.tar|d)$", re.I)
CTRL = re.compile(r"(?<![a-z])(e?gfp|ctrl|control|ctl|mock|empty|ev|bira|neg|parental|untrans\w*|"
                  r"nls|nes|no-?bio\w*|minus-?bio\w*|wo-?bio\w*|nobiotin|vector|only|naked|"
                  r"luc|mcherry|dsred|turbo-?only|apex-?only|wt-?ctrl)(?![a-z])", re.I)
REP = re.compile(r"(?<![a-z0-9])(r|rep|br|bio|replicate|n)[-_]?([1-9])(?![0-9])", re.I)
HIDDEN = {"TMT": r"\btmt|tandem mass tag|isobaric", "SILAC": r"silac|heavy (lysine|arginine)|stable isotope labeling by amino",
          "DIA": r"\bdia\b|data[- ]independent|swath|dia-nn|diann|spectronaut",
          "site-level": r"biotin(ylated)? peptide|biotinylation site|biosite|site-level|anti-biotin antibod"}


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(5 * (i + 1))
    return None


def proxi(pxd):
    """Description + MassIVE id from ProteomeCentral."""
    txt = get(f"https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets/{pxd}")
    if not txt:
        return "", None
    try:
        d = json.loads(txt)
    except ValueError:
        return "", None
    desc = " ".join(str(d.get(k, "")) for k in ("title", "description"))
    desc += " " + json.dumps(d.get("datasetSummary", "")) + " " + json.dumps(d.get("keywords", ""))
    msv = re.search(r"MSV\d{9}", json.dumps(d))
    return desc, msv.group(0) if msv else None


def raw_files(pxd, repo, msv):
    if repo == "PRIDE":
        txt = get(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}/files/all")
        if not txt:
            return None, ""
        try:
            files = [f["fileName"] for f in json.loads(txt)]
        except (ValueError, KeyError, TypeError):
            return None, ""
        detail = get(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pxd}") or ""
        try:
            d = json.loads(detail)
            extra = " ".join(str(d.get(k, "")) for k in ("projectDescription", "sampleProcessingProtocol",
                                                         "dataProcessingProtocol", "quantificationMethods"))
        except ValueError:
            extra = ""
        return files, extra
    if repo == "MassIVE" and msv:
        txt = get("https://datasetcache.gnps2.org/datasette/database/filename.csv?_stream=on&dataset__exact=" + msv)
        if not txt:
            return None, ""
        rows = txt.splitlines()[1:]
        return [r.split(",")[0].rsplit("/", 1)[-1] for r in rows if "/raw/" in r.lower() or RAW_EXT.search(r.split(",")[0])], ""
    return None, ""


def triage(row):
    pxd, repo = row.PXD, row.repository
    desc, msv = proxi(pxd)
    files, extra = raw_files(pxd, repo, msv)
    text = (desc + " " + extra).lower()
    hidden = [k for k, p in HIDDEN.items() if re.search(p, text)]
    out = dict(PXD=pxd, MSV=msv or "", hidden_design=",".join(hidden))
    if files is None:
        out.update(n_raw_listed=None, n_ctrl_files=None, ctrl_examples="", rep_levels=None,
                   desc_mentions_control=bool(re.search(r"control|gfp|empty vector|mock|bira alone|parental", text)))
        return out
    raws = [f for f in files if RAW_EXT.search(f)]
    ctrl = [f for f in raws if CTRL.search(re.sub(r"[_.]", "-", f))]
    reps = {m.group(2) for f in raws for m in REP.finditer(re.sub(r"\.(raw|wiff|d)$", "", f, flags=re.I))}
    out.update(n_raw_listed=len(raws), n_ctrl_files=len(ctrl), ctrl_examples=" | ".join(ctrl[:3]),
               rep_levels=len(reps),
               desc_mentions_control=bool(re.search(r"control|gfp|empty vector|mock|bira alone|parental", text)))
    return out


def tier(r):
    if r.hidden_design and any(h in r.hidden_design for h in ("TMT", "SILAC", "DIA", "site-level")):
        return "C", f"description indicates {r.hidden_design}"
    n = r.n_raw_listed if pd.notna(r.n_raw_listed) else r.n_raw_files
    if pd.notna(n) and n < 6:
        return "C", "fewer than 6 raw files"
    if pd.isna(r.n_raw_listed):
        return "B", "file list not retrievable automatically (check repository)"
    if r.n_ctrl_files >= 2 and (r.rep_levels or 0) >= 3:
        return "A", "control files + >=3 replicate levels in file names"
    if r.n_ctrl_files >= 2 or r.desc_mentions_control:
        return "B", "controls likely; replicate structure unclear from names"
    return "B", "no control evident from names/description; check"


def main():
    cand = pd.read_csv(f"{BASE}/human_PL_candidates.tsv", sep="\t")
    t = (cand.title.fillna("") + " " + cand.keywords.fillna("")).str.lower()
    cand = cand[(cand.labeling != "unspecified (proximity)") & (cand.quant == "LFQ/DDA (assumed)")
                & ~t.str.contains(r"biotinylation site|site-level|biotinylated peptide|biosite|spot-?bioid|crosslink|cross-link")]
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(triage, cand.itertuples()))
    df = cand.merge(pd.DataFrame(res), on="PXD")
    df[["tier", "tier_reason"]] = df.apply(lambda r: pd.Series(tier(r)), axis=1)
    df = df.sort_values(["tier", "announced"], ascending=[True, False])
    df.to_csv(f"{BASE}/human_PL_triage.tsv", sep="\t", index=False)
    print(df.tier.value_counts().sort_index().to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
