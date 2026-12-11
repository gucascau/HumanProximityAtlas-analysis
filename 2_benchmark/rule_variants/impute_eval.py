#!/usr/bin/env python3
"""Score the missing-value rules of impute_variants.R on the test subset (impute_test/impute_test.tsv).

Per rule: on the 40 spike-in splits, sensitivity and FDR at the toolkit's default call (adj. P <= 0.05, logFC > 0.25),
sensitivity by the spiked protein's control-run pattern (complete / some missing / all missing), and sensitivity at
matched error (cut-off = the (5 x n)-th highest score pooled over the 40 paired null splits run with the same rule);
on the 40 null splits, calls per split and % of splits with >= 1 call. SAINTexpress-int and the Perseus-style t-test
on the same splits are shown for reference. 'original' = the toolkit run already in the benchmark (sanity check:
'base' should reproduce it).
Output: Results/Benchmark/impute_test/impute_eval.tsv (+ printed tables)
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/../benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)
T = f"{bf.BM}/impute_test"
RULES = sys.argv[1:] or ["original", "base", "oc", "ocmaj", "ocmin"]
REF = ["SAINTexpress-int", "Perseus t-test"]


def ctrl_pattern(row, genes):
    cp = pd.read_csv(f"{row.inputs_dir}/combined_protein.csv", low_memory=False,
                     usecols=lambda c: c == "Gene" or c.endswith("MaxLFQ Intensity")).drop_duplicates("Gene")
    cp = cp.set_index("Gene")
    v = cp.reindex(genes)[[f"{x} MaxLFQ Intensity" for x in row.group2_cols.split(",")]].astype(float).fillna(0)
    nm = (v <= 0).sum(axis=1)
    return pd.Series(np.select([nm == 0, nm == v.shape[1]], ["complete", "all missing"], "some missing"), index=genes)


def load(rule, row):
    if rule == "original":
        return bf.load_toolkit(row.out_dir, row.name)
    return bf.load_toolkit(f"{T}/{rule}/{row.dataset}/{row.name}", row.name)


def main():
    t = pd.read_csv(f"{T}/impute_test.tsv", sep="\t", keep_default_na=False)
    sp, nu = t[t.kind == "spike"], t[t.kind == "null"]
    truth, pat = {}, {}
    for r in sp.itertuples():
        tr = pd.read_csv(f"{bf.BM}/spike/truth/{r.dataset}__{r.name}.tsv", sep="\t")
        truth[r.name] = set(tr.Gene)
        pat[r.name] = ctrl_pattern(r, tr.Gene.values)
    rows = []
    methods = [(rule, "ProxLabToolkit") for rule in RULES] + [("ref", m) for m in REF]
    for rule, meth in methods:
        nsc, ncalls, ok = [], [], True
        for r in nu.itertuples():
            d = load("original" if rule == "ref" else rule, r)
            if d is None:
                ok = False
                break
            d = d[~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
            ext = bf.load_external("null", f"{r.dataset}|{r.name}") if rule == "ref" else {}
            tb = bf.method_table(d, ext)[meth]
            nsc.append(np.nan_to_num(tb.score.values.astype(float)))
            ncalls.append(int(tb.call.sum()))
        if not ok:
            print(f"{rule}: incomplete, skipped")
            continue
        pooled = np.sort(np.concatenate(nsc))[::-1]
        cut5 = max(pooled[5 * len(nsc) - 1], np.nextafter(0, 1))
        agg = dict(tp=0, fp=0, calls=0, n=0, tp5=0, fp5=0)
        bypat = {}
        for r in sp.itertuples():
            d = load("original" if rule == "ref" else rule, r)
            if d is None:
                ok = False
                break
            d = d[~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
            ext = bf.load_external("spike", f"{r.dataset}|{r.name}") if rule == "ref" else {}
            tb = bf.method_table(d, ext)[meth]
            y = d.prey.isin(truth[r.name]).values
            c = tb.call.values.astype(bool)
            sc = np.nan_to_num(tb.score.values.astype(float))
            c5 = (sc >= cut5) & (sc > 0)
            agg["tp"] += (c & y).sum(); agg["fp"] += (c & ~y).sum(); agg["calls"] += c.sum(); agg["n"] += y.sum()
            agg["tp5"] += (c5 & y).sum(); agg["fp5"] += (c5 & ~y).sum()
            p = d.prey.map(pat[r.name]).values
            for k in ("complete", "some missing", "all missing"):
                m = y & (p == k)
                b = bypat.setdefault(k, [0, 0])
                b[0] += (c & m).sum(); b[1] += m.sum()
        if not ok:
            print(f"{rule}: incomplete, skipped")
            continue
        rows.append(dict(rule=rule, method=meth, sens=agg["tp"] / agg["n"], fdr=agg["fp"] / max(1, agg["calls"]),
                         calls_per_split=agg["calls"] / len(sp),
                         **{f"sens[{k}]": v[0] / max(1, v[1]) for k, v in bypat.items()},
                         sens_matched5=agg["tp5"] / agg["n"], fp_matched5=agg["fp5"] / len(sp),
                         null_calls_mean=np.mean(ncalls), null_calls_median=np.median(ncalls),
                         null_frac_any=np.mean(np.array(ncalls) > 0)))
    res = pd.DataFrame(rows)
    res.to_csv(f"{T}/impute_eval.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
