#!/usr/bin/env python3
"""Compare ProxLabToolkit with the original missing-value rule vs the rerun with impute_rule = "partial_mnar"
(Results/Rerun_partial_mnar/, from rerun_impute.R) on all null and spike-in splits.
Null splits: calls per split, % of splits with >= 1 call. Matched-error cut-offs = the (t x n)-th highest score pooled
over all null splits, per version (t = 1, 5 false calls per split). Spike-ins: sensitivity / FDR at the default call,
sensitivity at matched error, by planted log2FC and by the protein's control-run pattern; overall, on splits whose
null had <= 5 toolkit calls ("exchangeable controls"), and per dataset. Paired bootstrap over splits for the change.
SAINTexpress-int and the Perseus-style t-test are shown for reference (unchanged).
Output: Results/Benchmark/rerun_partial_mnar/{summary,by_fc,per_dataset,bootstrap}.tsv (+ printed)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/../benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)
B = _HPA_ROOT + "/Results"
OUT = f"{bf.BM}/rerun_partial_mnar"
VERS = {"original": lambda d: d, "partial_mnar": lambda d: d.replace(f"{B}/", f"{B}/Rerun_partial_mnar/", 1)}
REF = ["SAINTexpress-int", "Perseus t-test"]


def table(kind, row, ver):
    d = bf.load_toolkit(VERS[ver](row.out_dir), row.name)
    if d is None:
        return None, None
    d = d[~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
    ext = bf.load_external(kind, f"{row.dataset}|{row.name}") if ver == "original" else {}
    return d, bf.method_table(d, ext)


def ctrl_pattern(row, genes):
    cp = pd.read_csv(f"{row.inputs_dir}/combined_protein.csv", low_memory=False,
                     usecols=lambda c: c == "Gene" or c.endswith("MaxLFQ Intensity")).drop_duplicates("Gene").set_index("Gene")
    v = cp.reindex(genes)[[f"{x} MaxLFQ Intensity" for x in row.group2_cols.split(",")]].astype(float).fillna(0)
    nm = (v <= 0).sum(axis=1)
    return pd.Series(np.select([nm == 0, nm == v.shape[1]], ["complete", "all missing"], "some missing"), index=genes)


def main():
    os.makedirs(OUT, exist_ok=True)
    nu = pd.read_csv(f"{bf.BM}/null.tsv", sep="\t", keep_default_na=False)
    sp = pd.read_csv(f"{bf.BM}/spike.tsv", sep="\t", keep_default_na=False)
    methods = [("original", "ProxLabToolkit"), ("partial_mnar", "ProxLabToolkit")] + [("original", m) for m in REF]
    # null splits
    nulls = {}
    for r in nu.itertuples():
        for ver in VERS:
            d, tb = table("null", r, ver)
            if d is None:
                continue
            for v2, m in methods:
                if v2 == ver and m in tb:
                    nulls.setdefault((v2, m), {})[r.name] = (int(tb[m].call.sum()), np.nan_to_num(tb[m].score.values.astype(float)))
    ok_null = set.intersection(*[set(v) for v in nulls.values()])
    tk_null_calls = {k: v[0] for k, v in nulls[("original", "ProxLabToolkit")].items()}
    cuts = {}
    for key, v in nulls.items():
        pooled = np.sort(np.concatenate([v[n][1] for n in ok_null]))[::-1]
        cuts[key] = {t: max(pooled[t * len(ok_null) - 1], np.nextafter(0, 1)) for t in (1, 5)}
    # spike-ins
    rows = []
    for r in sp.itertuples():
        if r.source_null not in ok_null:
            continue
        tr = pd.read_csv(f"{bf.BM}/spike/truth/{r.dataset}__{r.name}.tsv", sep="\t")
        truth = dict(zip(tr.Gene, tr.log2FC))
        pat = ctrl_pattern(r, tr.Gene.values)
        got = {}
        for ver in VERS:
            d, tb = table("spike", r, ver)
            if d is not None:
                got[ver] = (d, tb)
        if len(got) < 2:
            continue
        for v2, m in methods:
            d, tb = got[v2]
            if m not in tb:
                continue
            y = d.prey.isin(truth).values
            c = tb[m].call.values.astype(bool)
            s = np.nan_to_num(tb[m].score.values.astype(float))
            fc = d.prey.map(truth).values
            p = d.prey.map(pat).values
            rec = dict(split=r.name, dataset=r.dataset, version=v2, method=m, n=int(y.sum()),
                       tp=int((c & y).sum()), fp=int((c & ~y).sum()),
                       null_calls_tk=tk_null_calls.get(r.source_null, np.nan))
            for t in (1, 5):
                ct = (s >= cuts[(v2, m)][t]) & (s > 0)
                rec[f"tp{t}"] = int((ct & y).sum())
                rec[f"fp{t}"] = int((ct & ~y).sum())
            for lv in (0.75, 1.0, 1.5, 2.0, 3.0):
                mk = y & (fc == lv)
                rec[f"tp_fc{lv}"], rec[f"n_fc{lv}"] = int((c & mk).sum()), int(mk.sum())
            for k in ("complete", "some missing", "all missing"):
                mk = y & (p == k)
                rec[f"tp_{k}"], rec[f"n_{k}"] = int((c & mk).sum()), int(mk.sum())
            rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/per_split.tsv", sep="\t", index=False)

    def summ(x):
        o = dict(splits=x.split.nunique(), sens=x.tp.sum() / x.n.sum(), fdr=x.fp.sum() / max(1, x.tp.sum() + x.fp.sum()),
                 sens_matched1=x.tp1.sum() / x.n.sum(), sens_matched5=x.tp5.sum() / x.n.sum())
        for k in ("complete", "some missing", "all missing"):
            o[f"sens[{k}]"] = x[f"tp_{k}"].sum() / max(1, x[f"n_{k}"].sum())
        return pd.Series(o)
    lab = df.version + " " + df.method
    out = []
    for subset, mask in [("all splits", df.split.notna()), ("exchangeable controls (null <= 5 toolkit calls)", df.null_calls_tk <= 5)]:
        s = df[mask].groupby(lab[mask]).apply(summ)
        for key in s.index:
            v, m = key.split(" ", 1)
            nc = [nulls[(v, m)][n][0] for n in ok_null]
            s.loc[key, "null_calls_mean"] = np.mean(nc)
            s.loc[key, "null_frac_any"] = np.mean(np.array(nc) > 0)
        s.insert(0, "subset", subset)
        out.append(s)
    res = pd.concat(out)
    res.to_csv(f"{OUT}/summary.tsv", sep="\t")
    fc = df.groupby(lab).apply(lambda x: pd.Series({lv: x[f"tp_fc{lv}"].sum() / max(1, x[f"n_fc{lv}"].sum())
                                                     for lv in (0.75, 1.0, 1.5, 2.0, 3.0)}))
    fc.to_csv(f"{OUT}/by_fc.tsv", sep="\t")
    tk = df[df.method == "ProxLabToolkit"]
    pdset = tk.groupby(["dataset", "version"]).apply(lambda x: pd.Series(dict(
        sens=x.tp.sum() / x.n.sum(), fdr=x.fp.sum() / max(1, x.tp.sum() + x.fp.sum()), sens5=x.tp5.sum() / x.n.sum()))).unstack()
    pdset.to_csv(f"{OUT}/per_dataset.tsv", sep="\t")
    # paired bootstrap over splits, toolkit new - old
    a = tk[tk.version == "original"].set_index("split").sort_index()
    b = tk[tk.version == "partial_mnar"].set_index("split").loc[a.index]
    def st(x, idx):
        x = x.iloc[idx]
        return np.array([x.tp.sum() / x.n.sum(), x.fp.sum() / max(1, x.tp.sum() + x.fp.sum()),
                         x.tp5.sum() / x.n.sum(), x.tp1.sum() / x.n.sum()])
    rng = np.random.default_rng(1)
    N = len(a)
    obs = st(b, np.arange(N)) - st(a, np.arange(N))
    bs = np.array([st(b, i) - st(a, i) for i in (rng.integers(N, size=N) for _ in range(2000))])
    nb = pd.DataFrame({"metric": ["sens_default", "fdr", "sens_matched5", "sens_matched1"], "diff": obs,
                       "lo": np.percentile(bs, 2.5, axis=0), "hi": np.percentile(bs, 97.5, axis=0)})
    nca = np.array([nulls[("original", "ProxLabToolkit")][n][0] for n in sorted(ok_null)])
    ncb = np.array([nulls[("partial_mnar", "ProxLabToolkit")][n][0] for n in sorted(ok_null)])
    d = ncb - nca
    bsn = [d[rng.integers(len(d), size=len(d))].mean() for _ in range(2000)]
    nb.loc[len(nb)] = ["null_calls_per_split", d.mean(), np.percentile(bsn, 2.5), np.percentile(bsn, 97.5)]
    nb.to_csv(f"{OUT}/bootstrap.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(res.round(3).to_string())
    print("\nby planted log2FC (default call)\n", fc.round(3).to_string())
    print("\npaired bootstrap, partial_mnar - original (toolkit)\n", nb.round(4).to_string(index=False))
    print(f"\nsplits: null {len(ok_null)}, spike {N}; spike splits with more TP: {(b.tp.values > a.tp.values).sum()}, "
          f"fewer: {(b.tp.values < a.tp.values).sum()}; null splits with more calls: {(d > 0).sum()}, fewer: {(d < 0).sum()}")
    ch = (pdset[("sens5", "partial_mnar")] - pdset[("sens5", "original")])
    print(f"datasets where matched sensitivity rose: {(ch > 0).sum()}, fell: {(ch < 0).sum()}, of {len(ch)}")


if __name__ == "__main__":
    main()
