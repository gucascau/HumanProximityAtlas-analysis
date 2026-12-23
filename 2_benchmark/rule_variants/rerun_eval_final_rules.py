#!/usr/bin/env python3
"""Missing-value rules under the final ProxLabToolkit statistics: the default rule (partial_mnar; published run,
Results/Rerun_robust/) vs the earlier mixed rule, kNN-only and MinProb-only imputation
(Results/Rerun_final_{mixed,knn,minprob}/, from rerun_impute_final.R), on all null and spike-in splits.
Null splits: calls per split, % of splits with >= 1 call. Matched-error cut-off = the (5 x n)-th highest score pooled
over the null splits, per rule. Spike-ins: sensitivity and pooled FDR at the default call, sensitivity at matched error,
overall and by the planted protein's control-run pattern (complete / some missing / all missing).
Paired bootstrap over splits (2,000 resamples) for the relative change of partial_mnar vs each alternative, oriented
so that positive = partial_mnar better.
Output: Results/Benchmark/rerun_final_rules/{per_split,null_per_split,summary,relative_change}.tsv (+ printed)
Usage: python3 rerun_eval_final_rules.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

os.environ["PL_TOOLKIT_RULE"] = "mixed"          # paths are mapped here, not inside benchmark_figure2.load_toolkit
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/../benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)
B = _HPA_ROOT + "/Results"
OUT = f"{bf.BM}/rerun_final_rules"
TREE = {"partial_mnar": "Rerun_robust", "mixed": "Rerun_final_mixed", "knn": "Rerun_final_knn",
        "minprob": "Rerun_final_minprob"}
TK = "ProxLabToolkit"
PATTERNS = ("complete", "some missing", "all missing")


def table(row, rule):
    d = bf.load_toolkit(row.out_dir.replace(f"{B}/", f"{B}/{TREE[rule]}/", 1), row.name)
    if d is None:
        return None, None
    d = d[~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
    tb = bf.method_table(d, {})
    return (d, tb[TK]) if TK in tb else (None, None)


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
    nulls = {r: {} for r in TREE}
    for row in nu.itertuples():
        for rule in TREE:
            d, t = table(row, rule)
            if d is not None:
                nulls[rule][row.name] = (int(t.call.sum()), np.nan_to_num(t.score.values.astype(float)))
    ok_null = sorted(set.intersection(*[set(v) for v in nulls.values()]))
    cut = {}
    for rule, v in nulls.items():
        pooled = np.sort(np.concatenate([v[n][1] for n in ok_null]))[::-1]
        cut[rule] = max(pooled[5 * len(ok_null) - 1], np.nextafter(0, 1))
    nps = pd.DataFrame({rule: [nulls[rule][n][0] for n in ok_null] for rule in TREE}, index=ok_null)
    nps.index.name = "null"
    nps.to_csv(f"{OUT}/null_per_split.tsv", sep="\t")

    rows = []
    for row in sp.itertuples():
        # every spike-in split is used, also when its source null split failed (SPIKE242; as in the published benchmark)
        got = {rule: table(row, rule) for rule in TREE}
        if any(g[0] is None for g in got.values()):
            continue
        tr = pd.read_csv(f"{bf.BM}/spike/truth/{row.dataset}__{row.name}.tsv", sep="\t")
        truth = set(tr.Gene)
        pat = ctrl_pattern(row, tr.Gene.values)
        for rule, (d, t) in got.items():
            y = d.prey.isin(truth).values
            c = t.call.values.astype(bool)
            s = np.nan_to_num(t.score.values.astype(float))
            c5 = (s >= cut[rule]) & (s > 0)
            p = d.prey.map(pat).values
            rec = dict(split=row.name, dataset=row.dataset, rule=rule, n=int(y.sum()), tp=int((c & y).sum()),
                       fp=int((c & ~y).sum()), tp5=int((c5 & y).sum()), fp5=int((c5 & ~y).sum()))
            for k in PATTERNS:
                mk = y & (p == k)
                rec[f"tp_{k}"], rec[f"n_{k}"] = int((c & mk).sum()), int(mk.sum())
            rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/per_split.tsv", sep="\t", index=False)

    def stats(x, nc):
        o = dict(sens_default=x.tp.sum() / x.n.sum(), fdr_pooled=x.fp.sum() / max(1, x.tp.sum() + x.fp.sum()),
                 sens_matched5=x.tp5.sum() / x.n.sum(), null_mean_calls=nc.mean(), null_frac_any=(nc > 0).mean())
        for k in PATTERNS:
            o[f"sens[{k}]"] = x[f"tp_{k}"].sum() / max(1, x[f"n_{k}"].sum())
        return o
    per = {rule: df[df.rule == rule].set_index("split").sort_index() for rule in TREE}
    idx = per["partial_mnar"].index
    per = {r: v.loc[idx] for r, v in per.items()}
    summ = pd.DataFrame({r: stats(per[r], nps[r].values) for r in TREE}).T
    summ.insert(0, "null_splits", len(ok_null))
    summ.insert(1, "spike_splits", len(idx))
    summ.to_csv(f"{OUT}/summary.tsv", sep="\t")

    better = dict(sens_default="high", sens_matched5="high", fdr_pooled="low", null_mean_calls="low")
    rng = np.random.default_rng(1)
    ns, nn = len(idx), len(ok_null)
    boots = [(rng.integers(0, ns, ns), rng.integers(0, nn, nn)) for _ in range(2000)]
    out = []
    for alt in ("mixed", "knn", "minprob"):
        def rel(i_s, i_n):
            a = stats(per[alt].iloc[i_s], nps[alt].values[i_n])
            b = stats(per["partial_mnar"].iloc[i_s], nps["partial_mnar"].values[i_n])
            return {m: ((b[m] - a[m]) / a[m] if better[m] == "high" else (a[m] - b[m]) / a[m]) if a[m] else np.nan
                    for m in better}
        est = rel(np.arange(ns), np.arange(nn))
        bs = pd.DataFrame([rel(i_s, i_n) for i_s, i_n in boots])
        for m in better:
            out.append(dict(comparison=f"partial_mnar vs {alt}", measure=m, better=better[m],
                            alternative=summ.loc[alt, m], partial_mnar=summ.loc["partial_mnar", m],
                            improvement=est[m], ci_lo=np.nanpercentile(bs[m], 2.5),
                            ci_hi=np.nanpercentile(bs[m], 97.5),
                            n_units=nn if m.startswith("null") else ns))
    rc = pd.DataFrame(out)
    rc.to_csv(f"{OUT}/relative_change.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(summ.round(4).to_string())
    print(rc.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
