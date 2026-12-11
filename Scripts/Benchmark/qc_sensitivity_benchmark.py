#!/usr/bin/env python3
"""Do the real-data benchmark rankings (Fig. 3) depend on the toolkit-based comparison QC?

The real-data benchmarks ran on the comparisons that passed the atlas QC, which uses ProxLabToolkit output. Here the
same metrics (matched_fpr_benchmark.py: calls at the null-matched cut-offs, which do not depend on the QC because they
come from the control-only null splits; localization-consistent and known physical calls; partial AUC; and calls at
each method's default threshold) are computed for every one of the 955 comparisons and summarised for three sets:
  toolkit QC   the 695 benchmark comparisons (the published Fig. 3 set)
  raw QC       comparisons passing the method-independent QC from raw intensities (qc_independent.py)
  all          all comparisons, no QC
Scores: per-comparison methods (SAINTexpress spc/int, Perseus) from Results/Benchmark/<method>/{real,rest}; multi-bait
methods (MiST, CompPASS, CRAPome, HGScore, SFINX), whose scores depend on the other baits of a project, rescored with
every bait of the project (Results/Benchmark/<method>/all) and used for all three sets so the sets are comparable.
Output: Results/Benchmark/qc_sensitivity/{per_comparison.tsv, summary.tsv, winrates.tsv, ranks.tsv, summary.txt}
Usage: python3 qc_sensitivity_benchmark.py
"""
import importlib.util
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import kendalltau
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

OUT = f"{bf.BM}/qc_sensitivity"
TARGETS = [1.0, 5.0]
PER_COMPARISON = {"SAINTexpress-spc", "SAINTexpress-int", "Perseus t-test"}
G = {}


def load_external(cid, in_real):
    out = {}
    for meth, sub in bf.EXTERNAL.items():
        kind = ("real" if in_real else "rest") if meth in PER_COMPARISON else "all"
        f = f"{bf.BM}/{sub}/{kind}/{bf.safe(cid)}.tsv"
        if os.path.exists(f):
            out[meth] = pd.read_csv(f, sep="\t")
    return out


def init():
    up, _, _ = bf.load_annotations()
    G["sets"] = {g: bf.coarse_set(t) - {bf.BROAD} for g, t in up.cc_text.items()}
    m, ens = bf.symbol_mapper()
    G["m"], G["ref"] = m, bf.load_references(m, ens)
    thr = pd.read_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t")
    G["cut"] = {(r.method, float(r.target)): float(r.cutoff) for r in thr.itertuples() if r.target in TARGETS}


def one(r):
    d = bf.load_toolkit(r["out_dir"], r["name"])
    if d is None:
        return []
    sets, m, ref, cut = G["sets"], G["m"], G["ref"], G["cut"]
    d = d[(d.prey != r["bait_gene"]) & ~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
    bset = sets.get(r["bait_gene"], set())
    loc = np.array([np.nan if not sets.get(p) or not bset else float(bool(sets[p] & bset)) for p in d.prey])
    pairs = pd.DataFrame({"bait_gene": r["bait_gene"], "prey": d.prey, "PXD": r["comparison_id"].split("|")[1]})
    pairs["bait_hgnc"], pairs["prey_hgnc"] = pairs.bait_gene.map(m), pairs.prey.map(m)
    sup = bf.support_columns(pairs, ref)
    phys = (sup.BioGRID_nonPL | sup.BioPlex_293T | sup.BioPlex_HCT116 | sup.CORUM | sup.HuRI
            | sup.IntAct_nonPL).values.astype(bool)
    ok = ~np.isnan(loc)
    locb = np.nan_to_num(loc).astype(bool)
    rows = []
    for meth, t in bf.method_table(d, load_external(r["comparison_id"], r["set"] == "passed toolkit QC")).items():
        if meth in bf.FIG_EXCLUDE or meth == bf.TK_SENS:   # q 0.10: same scores as the default at matched cut-offs
            continue
        sc = np.nan_to_num(t.score.values.astype(float), nan=0.0)
        dc = t.call.values.astype(bool)
        row = dict(comparison_id=r["comparison_id"], method=meth, default_calls=int(dc.sum()),
                   default_loc_true=int((dc & ok & locb).sum()), default_loc_annot=int((dc & ok).sum()),
                   default_phys_true=int((dc & phys).sum()))
        for T in TARGETS:
            if (meth, T) not in cut:
                continue
            c = (sc >= cut[(meth, T)]) & (sc > 0)
            row[f"calls_{T}"] = int(c.sum())
            row[f"loc_true_{T}"] = int((c & ok & locb).sum())
            row[f"loc_annot_{T}"] = int((c & ok).sum())
            row[f"phys_true_{T}"] = int((c & phys).sum())
        if ok.sum() > 20 and 0 < loc[ok].sum() < ok.sum():
            row["pauc_loc"] = roc_auc_score(loc[ok], sc[ok], max_fpr=0.1)
        if 0 < phys.sum() < len(phys):
            row["pauc_phys"] = roc_auc_score(phys, sc, max_fpr=0.1)
        rows.append(row)
    return rows


def summarise(res, label):
    srows, win = [], []
    for meth, g in res.groupby("method"):
        s = dict(set=label, method=meth, comparisons=g.comparison_id.nunique(),
                 default_median_calls=g.default_calls.median(),
                 default_precision_loc=g.default_loc_true.sum() / max(1, g.default_loc_annot.sum()),
                 default_precision_phys=g.default_phys_true.sum() / max(1, g.default_calls.sum()),
                 median_pauc_loc=g.pauc_loc.median(), median_pauc_phys=g.pauc_phys.median())
        for T in TARGETS:
            if f"calls_{T}" in g and g[f"calls_{T}"].notna().any():
                s[f"mean_loc_true_{T}"] = g[f"loc_true_{T}"].mean()
                s[f"mean_phys_true_{T}"] = g[f"phys_true_{T}"].mean()
                s[f"precision_loc_{T}"] = g[f"loc_true_{T}"].sum() / max(1, g[f"loc_annot_{T}"].sum())
        srows.append(s)
    a = res[res.method == "ProxLabToolkit"].set_index("comparison_id")
    for meth, g in res.groupby("method"):
        if meth == "ProxLabToolkit":
            continue
        b = g.set_index("comparison_id").reindex(a.index)
        for col in ("loc_true_1.0", "phys_true_1.0", "pauc_loc", "pauc_phys"):
            if col not in b:
                continue
            dlt = (a[col] - b[col]).dropna()
            if len(dlt):
                win.append(dict(set=label, method=meth, metric=col, n=len(dlt), toolkit_better=(dlt > 0).mean(),
                                equal=(dlt == 0).mean(), toolkit_worse=(dlt < 0).mean(),
                                median_difference=dlt.median()))
    return pd.DataFrame(srows), pd.DataFrame(win)


def main():
    os.makedirs(OUT, exist_ok=True)
    allc = pd.read_csv(f"{bf.BM}/all_comparisons.tsv", sep="\t")
    allc = allc[~allc.comparison_id.str.contains("PXD058982")]   # duplicate deposition, excluded throughout
    init()
    with Pool(10) as p:
        res = sum(p.map(one, allc.to_dict("records"), chunksize=4), [])
    res = pd.DataFrame(res)
    res.to_csv(f"{OUT}/per_comparison.tsv", sep="\t", index=False)
    sets = {"toolkit QC (Fig. 3)": set(allc.comparison_id[allc.set == "passed toolkit QC"]),
            "raw QC (method-independent)": set(allc.comparison_id[allc.qc_raw == "ok"]),
            "all comparisons (no QC)": set(allc.comparison_id),
            "failed toolkit QC only": set(allc.comparison_id[allc.set != "passed toolkit QC"])}
    summ, win = zip(*[summarise(res[res.comparison_id.isin(ids)], k) for k, ids in sets.items()])
    summ, win = pd.concat(summ), pd.concat(win)
    summ.to_csv(f"{OUT}/summary.tsv", sep="\t", index=False)
    win.to_csv(f"{OUT}/winrates.tsv", sep="\t", index=False)
    # rank agreement with the published set, per metric
    base = summ[summ.set == "toolkit QC (Fig. 3)"].set_index("method")
    rrows = []
    for k in sets:
        s = summ[summ.set == k].set_index("method")
        for col in ("mean_loc_true_1.0", "mean_phys_true_1.0", "median_pauc_loc", "median_pauc_phys",
                    "default_precision_loc"):
            j = base[col].dropna().index.intersection(s[col].dropna().index)
            tau = kendalltau(base.loc[j, col], s.loc[j, col])[0] if len(j) > 2 else np.nan
            rk = s.loc[j, col].rank(ascending=False)
            rrows.append(dict(set=k, metric=col, n_methods=len(j), kendall_tau_vs_fig3=tau,
                              toolkit_rank=rk.get("ProxLabToolkit", np.nan),
                              top3=", ".join(s.loc[j, col].sort_values(ascending=False).index[:3])))
    ranks = pd.DataFrame(rrows)
    ranks.to_csv(f"{OUT}/ranks.tsv", sep="\t", index=False)
    with open(f"{OUT}/summary.txt", "w") as f:
        pd.set_option("display.width", 250)
        for out in (None, f):
            p = (lambda *x: print(*x, file=out)) if out else print
            p({k: len(v) for k, v in sets.items()})
            p(summ.round(3).to_string(index=False))
            p(win.round(3).to_string(index=False))
            p(ranks.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
