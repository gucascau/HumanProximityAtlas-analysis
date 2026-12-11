#!/usr/bin/env python3
"""Is the known-interaction benchmark biased toward SAINTexpress / CompPASS?

Many AP-MS interactions in BioGRID/IntAct ("Affinity Capture-MS") were scored with SAINT or CompPASS, and BioPlex
with CompPASS-Plus, so a tool that scores like them could look better for that reason alone. Here the physical
ground truth is split by how it was generated and the matched-false-positive comparison (cut-offs from
matched_fpr_benchmark.py, null splits) is repeated for each part:
  MS-scored     BioGRID Affinity Capture-MS / Co-fractionation / Cross-Linking-MS, BioPlex 293T + HCT116
  Independent   CORUM, HuRI (yeast two-hybrid), BioGRID non-MS low-throughput systems (co-IP/Western, two-hybrid,
                reconstituted complex, co-crystal structure, FRET, PCA, ...)
Proximity-labelling evidence (BioGRID Proximity Label-MS, IntAct PL, Human Cell Map) is excluded from both, as before.
IntAct is left out (its method field is too heterogeneous to split cleanly).
Output: Results/Benchmark/matched_fpr_by_source.tsv (+ per-comparison table), printed summary.
"""
import importlib.util
import os

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mf", f"{HERE}/matched_fpr_benchmark.py")
mf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mf)
bf = mf.bf
MS_SYSTEMS = {"Affinity Capture-MS", "Co-fractionation", "Cross-Linking-MS (XL-MS)", "Proximity Label-MS"}
TARGETS = [1, 5]


def main():
    thr = pd.read_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t")
    cut = {(r.method, r.target): r.cutoff for r in thr.itertuples()}
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    m, ens = bf.symbol_mapper()
    ref = bf.load_references(m, ens)
    rows = []
    for k, r in enumerate(real.itertuples()):
        d = bf.load_toolkit(r.out_dir, r.name)
        if d is None:
            continue
        d = d[(d.prey != r.bait_gene) & ~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
        pairs = pd.DataFrame({"bait_gene": r.bait_gene, "prey": d.prey, "PXD": r.comparison_id.split("|")[1]})
        pairs["bait_hgnc"], pairs["prey_hgnc"] = pairs.bait_gene.map(m), pairs.prey.map(m)
        sup = bf.support_columns(pairs, ref)
        systems = sup.BioGRID_systems.fillna("").str.split(";")
        bg_ms = systems.map(lambda s: any(x in MS_SYSTEMS - {"Proximity Label-MS"} for x in s)).values
        bg_ind = systems.map(lambda s: any(x and x not in MS_SYSTEMS and x != "Co-localization" for x in s)).values
        truth = {"MS-scored": bg_ms | (sup.BioPlex_293T | sup.BioPlex_HCT116).values,
                 "Independent": bg_ind | sup.CORUM.values | sup.HuRI.values,
                 "Independent, CORUM + HuRI only": (sup.CORUM | sup.HuRI).values}
        for meth, sc in mf.scores(d, bf.load_external("real", r.comparison_id)).items():
            row = dict(comparison_id=r.comparison_id, method=meth)
            for name, y in truth.items():
                y = y.astype(bool)
                row[f"n_true[{name}]"] = int(y.sum())
                for T in TARGETS:
                    c = (sc >= cut[(meth, T)]) & (sc > 0)
                    row[f"true_{T}[{name}]"] = int((c & y).sum())
                if 0 < y.sum() < len(y):
                    row[f"auc[{name}]"] = roc_auc_score(y, sc)
            rows.append(row)
        if k % 100 == 0:
            print(f"{k} comparisons", flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(f"{bf.BM}/matched_fpr_by_source_real.tsv", sep="\t", index=False)
    out = []
    for meth, g in res.groupby("method"):
        for name in ("MS-scored", "Independent", "Independent, CORUM + HuRI only"):
            out.append(dict(method=meth, truth=name, **{f"true_per_comparison_at_{T}": g[f"true_{T}[{name}]"].mean()
                                                        for T in TARGETS},
                            median_auc=g[f"auc[{name}]"].median()))
    out = pd.DataFrame(out)
    out.to_csv(f"{bf.BM}/matched_fpr_by_source.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    for name, g in out.groupby("truth", sort=False):
        print(f"\n== {name}")
        print(g.drop(columns="truth").sort_values("true_per_comparison_at_1", ascending=False).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
