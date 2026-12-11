#!/usr/bin/env python3
"""Perseus-style analysis (the common MaxQuant/Perseus BioID workflow) for every benchmark comparison.

Per comparison, on the same samples: log2 MaxLFQ intensity ('<sample> MaxLFQ Intensity'; 0 = missing); keep
proteins with >= min(2, group size) valid values in at least one group; impute missing values per sample from a
normal distribution shifted down by 1.8 SD with width 0.3 SD (Perseus defaults; seed 1); two-sample Student t-test
(bait vs control); Benjamini-Hochberg FDR. (Perseus' permutation FDR with s0 is approximated by BH; with 2-3
replicates per group the number of distinct permutations is too small for a permutation FDR.)
Output: Results/Benchmark/Perseus/{real,null}/<key>.tsv (prey, logFC, P, adjP)
Usage: python3 run_perseus_benchmark.py [real|null|rest|all]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

B = _HPA_ROOT
OUT = f"{B}/Results/Benchmark/Perseus"
SHIFT, WIDTH, SEED = 1.8, 0.3, 1


def analyse(cp, g1, g2):
    cols = [f"{s} MaxLFQ Intensity" for s in g1 + g2]
    x = cp[cols].astype(float).replace(0, np.nan)
    x = np.log2(x)
    x.index = cp["Gene"].fillna(cp["Protein ID"]).astype(str)
    x = x[~x.index.duplicated()]
    n1, n2 = len(g1), len(g2)
    v1, v2 = x.iloc[:, :n1].notna().sum(axis=1), x.iloc[:, n1:].notna().sum(axis=1)
    x = x[(v1 >= min(2, n1)) | (v2 >= min(2, n2))]
    rng = np.random.default_rng(SEED)
    for c in x.columns:
        col = x[c]
        mu, sd = col.mean(), col.std()
        miss = col.isna()
        x.loc[miss, c] = rng.normal(mu - SHIFT * sd, WIDTH * sd, miss.sum())
    a, b = x.iloc[:, :n1].values, x.iloc[:, n1:].values
    t, p = ttest_ind(a, b, axis=1, equal_var=True)
    p = np.nan_to_num(p, nan=1.0)
    return pd.DataFrame({"prey": x.index, "logFC": a.mean(axis=1) - b.mean(axis=1), "P": p,
                         "adjP": multipletests(p, method="fdr_bh")[1]})


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else "real"
    t = pd.read_csv(f"{B}/Results/Benchmark/{kind}.tsv", sep="\t").sort_values("inputs_dir")
    os.makedirs(f"{OUT}/{kind}", exist_ok=True)
    cur, cp = None, None
    for r in t.itertuples():
        key = r.comparison_id if kind in ("real", "rest", "all") else f"{r.dataset}|{r.name}"
        fn = f"{OUT}/{kind}/{re.sub(r'[^A-Za-z0-9_.-]+', '_', key)}.tsv"
        if os.path.exists(fn):
            continue
        if r.inputs_dir != cur:
            cp = pd.read_csv(f"{r.inputs_dir}/combined_protein.csv", low_memory=False)
            cur = r.inputs_dir
        try:
            analyse(cp, r.group1_cols.split(","), r.group2_cols.split(",")).to_csv(fn, sep="\t", index=False)
        except Exception as e:
            print(f"FAILED {key}: {e}", flush=True)
    print(f"{kind}: done")


if __name__ == "__main__":
    main()
