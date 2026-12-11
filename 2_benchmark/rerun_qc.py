#!/usr/bin/env python3
"""Re-apply the atlas QC (link_bait_results.qc: no_DEPs | high_frac_DEP > 50 % | bait_not_enriched | ok) to every
comparison in bait_index.tsv using the impute_rule = "partial_mnar" rerun (Results/Rerun_partial_mnar/), and compare
with the original QC: which comparisons enter or leave the atlas, and how n_DEP and bait rank change.
Output: Results/Benchmark/rerun_partial_mnar/qc_comparison.tsv (+ printed summary)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

import pandas as pd

B = _HPA_ROOT
spec = importlib.util.spec_from_file_location("lbr", f"{_CODE}/3_atlas/assembly/link_bait_results.py")
lbr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lbr)
OUT = f"{B}/Results/Benchmark/rerun_partial_mnar"


def main():
    idx = pd.read_csv(f"{B}/Results/BaitInteractomes/bait_index.tsv", sep="\t", keep_default_na=False)
    rows = []
    for r in idx.to_dict("records"):
        new = dict(r, out_dir=r["out_dir"].replace(f"{B}/Results/", f"{B}/Results/Rerun_partial_mnar/", 1))
        q0, q1 = lbr.qc(r), lbr.qc(new)
        rows.append(dict(collection=r["collection"], dataset=r["dataset"], comparison=r["comparison"],
                         bait_gene=r["bait_gene"], qc_old=q0["qc_flag"], qc_new=q1["qc_flag"],
                         nDEP_old=q0["n_DEP"], nDEP_new=q1["n_DEP"], frac_old=q0["frac_DEP"], frac_new=q1["frac_DEP"],
                         rank_old=q0["bait_rank"], rank_new=q1["bait_rank"], status_new=q1["status"]))
    d = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    d.to_csv(f"{OUT}/qc_comparison.tsv", sep="\t", index=False)
    done = d[d.qc_old != "not_done"]
    print(f"comparisons: {len(d)}, originally done: {len(done)}, rerun done: {(done.status_new == 'DONE').sum()}")
    print("\nQC old (rows) x new (columns):")
    print(pd.crosstab(done.qc_old, done.qc_new, margins=True).to_string())
    pxd = done.dataset.str.split("_").str[0]
    for lbl, m in [("enter the atlas", (done.qc_old != "ok") & (done.qc_new == "ok")),
                   ("leave the atlas", (done.qc_old == "ok") & (done.qc_new != "ok"))]:
        x = done[m]
        print(f"\n{lbl}: {len(x)} comparisons, {x.bait_gene.nunique()} bait genes, {pxd[m].nunique()} projects")
        if len(x):
            print(x[["dataset", "comparison", "bait_gene", "qc_old", "qc_new", "nDEP_old", "nDEP_new",
                     "frac_old", "frac_new", "rank_old", "rank_new"]].to_string(index=False))
    both = done[(done.qc_old == "ok") & (done.qc_new == "ok")]
    n0, n1 = pd.to_numeric(both.nDEP_old), pd.to_numeric(both.nDEP_new)
    print(f"\nok in both ({len(both)}): DEPs per comparison median {n0.median():.0f} -> {n1.median():.0f}, "
          f"total {n0.sum()} -> {n1.sum()} ({(n1.sum() / n0.sum() - 1) * 100:+.1f} %)")
    okn = done[done.qc_new == "ok"]
    print(f"atlas size: {(done.qc_old == 'ok').sum()} -> {len(okn)} comparisons; bait genes "
          f"{done[done.qc_old == 'ok'].bait_gene.nunique()} -> {okn.bait_gene.nunique()}; projects "
          f"{pxd[done.qc_old == 'ok'].nunique()} -> {pxd[done.qc_new == 'ok'].nunique()} "
          f"(PXD058982 still included here; it is dropped downstream)")


if __name__ == "__main__":
    main()
