#!/usr/bin/env python3
"""Verify every PLStream project (tier A + B1-B5) from its output files, not only its STATUS.

A project passes when STATUS is DONE and: combined_protein.tsv has proteins, every experiment in
the manifest has a non-empty psm.tsv, combined_peptide.tsv and msstats*.csv(.gz) exist, and the
raw/mzML folder was cleaned up. DIA/FAIMS projects in excluded_projects.tsv are reported apart.
Output: Results/PLStream/PLStream_verification.tsv (+ summary on stdout)
Usage: python3 verify_projects.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import collections
import csv
import glob
import os

B = _HPA_ROOT
R, W, S = f"{B}/Results/PLStream", f"{B}/Datasets/PLStream", f"{_CODE}/1_reprocessing/public_projects"
excl = {r["PXD"]: r["reason"] for r in csv.DictReader(open(f"{S}/excluded_projects.tsv"), delimiter="\t")}

rows, seen = [], set()
for t in ["A", "B1", "B2", "B3", "B4", "B5"]:
    for r in csv.DictReader(open(f"{S}/tier{t}_projects.tsv"), delimiter="\t"):
        p = r["PXD"]
        if p in seen:
            continue
        seen.add(p)
        d = f"{R}/{p}"
        st = open(f"{d}/STATUS").read().rstrip("\n").split("\t") if os.path.exists(f"{d}/STATUS") else ["NONE"]
        nprot = sum(1 for _ in open(f"{d}/combined_protein.tsv")) - 1 if os.path.exists(f"{d}/combined_protein.tsv") else 0
        man = f"{d}/manifest.fp-manifest"
        exps = [l.split("\t")[1] for l in open(man)] if os.path.exists(man) else []
        psm = [e for e in exps if os.path.exists(f"{d}/{e}/psm.tsv") and os.path.getsize(f"{d}/{e}/psm.tsv") > 0]
        issues = []
        if st[0] == "DONE":
            if nprot <= 0:
                issues.append("no proteins")
            if not exps:
                issues.append("no manifest")
            elif len(psm) < len(exps):
                issues.append(f"psm {len(psm)}/{len(exps)}")
            if not os.path.exists(f"{d}/combined_peptide.tsv"):
                issues.append("no combined_peptide")
            if not glob.glob(f"{d}/msstats*.csv*"):
                issues.append("no msstats")
            if os.path.isdir(f"{W}/{p}"):
                issues.append("raw not cleaned")
        n_excl = sum(1 for _ in open(f"{d}/excluded_runs.txt")) if os.path.exists(f"{d}/excluded_runs.txt") else 0
        rows.append(dict(PXD=p, tier=t, repository=r["repository"], status=st[0],
                         excluded_project=excl.get(p, ""), proteins=nprot, runs=len(exps),
                         runs_with_psm=len(psm), runs_excluded=n_excl, issues=";".join(issues),
                         detail=st[2][:150] if len(st) > 2 else ""))

out = f"{R}/PLStream_verification.tsv"
with open(out, "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

def cat(r):
    if r["excluded_project"]:
        return f"excluded ({r['excluded_project']})"
    if r["status"] == "DONE":
        return "DONE, verified" if not r["issues"] else "DONE, issues"
    return r["status"]

c = collections.Counter(cat(r) for r in rows)
print(len(rows), "projects")
for k, v in c.most_common():
    print(f"  {k}: {v}")
for r in rows:
    if cat(r) == "DONE, issues":
        print("  issues:", r["PXD"], r["issues"])
    elif cat(r) not in ("DONE, verified",) and not r["excluded_project"]:
        print("  not done:", r["PXD"], r["tier"], r["status"], r["detail"])
done = [r for r in rows if r["status"] == "DONE"]
print(f"DONE projects: {len(done)}; runs searched: {sum(r['runs'] for r in done)}; "
      f"projects with runs left out: {sum(1 for r in done if r['runs_excluded'])} "
      f"({sum(r['runs_excluded'] for r in done)} runs)")
print("written:", out)
