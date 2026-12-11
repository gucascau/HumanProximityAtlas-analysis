#!/usr/bin/env python3
"""Score every method on the semi-synthetic spike-in comparisons (make_spikein.py): truth is known exactly.

Universe: proteins tested by ProxLabToolkit in that comparison (as in Fig. 2); spiked proteins outside it are
reported as coverage. Positives = spiked proteins; every other protein is a true negative.
Per method and comparison:
  default calls   each method's own threshold (as in Fig. 2): sensitivity = TP / spiked in universe, false
                  discovery proportion FDP = FP / calls
  matched error   the null-calibrated cut-offs of matched_fpr_benchmark.py (1 and 5 false calls per null split),
                  sensitivity at equal error; achieved false calls here are reported too
  threshold-free  ROC AUC and partial AUC (FPR <= 0.1)
  by fold change  sensitivity per spiked log2FC (0.75 ... 3), default calls and matched error 5
  by abundance    sensitivity per tertile of the spiked protein's control intensity (matched error 5)
Output: Results/Benchmark/spikein_{per_comparison,summary,by_fc}.tsv, figures/fig2_spikein.{pdf,png}
"""
import importlib.util
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mf", f"{HERE}/matched_fpr_benchmark.py")
mf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mf)
bf = mf.bf
TARGETS = [1, 5]
SP = f"{bf.BM}/spike"


def main():
    thr = pd.read_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t")
    cut = {(r.method, r.target): r.cutoff for r in thr.itertuples()}
    spike = pd.read_csv(f"{bf.BM}/spike.tsv", sep="\t")
    rows, fc_rows = [], []
    for s in spike.itertuples():
        d = bf.load_toolkit(s.out_dir, s.name)
        if d is None:
            continue
        d = d[~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
        tr = pd.read_csv(f"{SP}/truth/{s.dataset}__{s.name}.tsv", sep="\t")
        tr["tert"] = pd.qcut(tr.baseline_log2_lfq.rank(method="first"), 3, labels=["low", "mid", "high"])
        lfc = d.prey.map(tr.set_index("Gene").log2FC)
        tert = d.prey.map(tr.set_index("Gene").tert)
        y = lfc.notna().values
        key = f"{s.dataset}|{s.name}"
        ext = bf.load_external("spike", key)
        tabs = bf.method_table(d, ext)
        for m, t in tabs.items():
            if m in bf.NO_NULL:
                continue
            sc = np.nan_to_num(t.score.values.astype(float), nan=0.0)
            call = t.call.values.astype(bool)
            row = dict(key=key, method=m, n_spiked=len(tr), n_in_universe=int(y.sum()), n_tested=len(d),
                       calls=int(call.sum()), tp=int((call & y).sum()), fp=int((call & ~y).sum()),
                       has_external=(m in ext) if m in bf.EXTERNAL else True)
            row["sens"] = row["tp"] / max(1, y.sum())
            row["fdp"] = row["fp"] / row["calls"] if row["calls"] else 0.0
            for T in TARGETS:
                c = (sc >= cut[(m, T)]) & (sc > 0)
                row[f"sens_{T}"] = (c & y).sum() / max(1, y.sum())
                row[f"fp_{T}"] = int((c & ~y).sum())
            if 0 < y.sum() < len(y):
                row["auc"] = roc_auc_score(y, sc)
                row["pauc"] = roc_auc_score(y, sc, max_fpr=0.1)
            rows.append(row)
            c5 = (sc >= cut[(m, 5)]) & (sc > 0)
            for L in sorted(tr.log2FC.unique()):
                k = (lfc == L).values
                if k.any():
                    fc_rows.append(dict(key=key, method=m, stratum="log2FC", level=L, n=int(k.sum()),
                                        sens_default=(call & k).sum() / k.sum(), sens_5=(c5 & k).sum() / k.sum()))
            for L in ("low", "mid", "high"):
                k = (tert == L).values
                if k.any():
                    fc_rows.append(dict(key=key, method=m, stratum="abundance", level=L, n=int(k.sum()),
                                        sens_default=(call & k).sum() / k.sum(), sens_5=(c5 & k).sum() / k.sum()))
    res = pd.DataFrame(rows)
    res = res[res.has_external]
    res.to_csv(f"{bf.BM}/spikein_per_comparison.tsv", sep="\t", index=False)
    fc = pd.DataFrame(fc_rows)
    fc = fc.merge(res[["key", "method"]], on=["key", "method"])
    by_fc = fc.groupby(["method", "stratum", "level"])[["sens_default", "sens_5"]].mean().reset_index()
    by_fc.to_csv(f"{bf.BM}/spikein_by_fc.tsv", sep="\t", index=False)
    g = res.groupby("method")
    summ = pd.DataFrame({
        "comparisons": g.size(), "coverage": g.n_in_universe.mean() / g.n_spiked.mean(),
        "calls": g.calls.mean(), "sens_default": g.sens.mean(),
        "fdr_pooled": g.fp.sum() / g.calls.sum().clip(lower=1), "fdp_median": g.fdp.median(),
        "frac_fdp_over_10pct": g.fdp.apply(lambda x: (x > 0.10).mean()),
        "sens_1": g.sens_1.mean(), "fp_1": g.fp_1.mean(), "sens_5": g.sens_5.mean(), "fp_5": g.fp_5.mean(),
        "auc": g.auc.median(), "pauc": g.pauc.median()}).reset_index()
    summ = summ.sort_values("sens_5", ascending=False)
    summ.to_csv(f"{bf.BM}/spikein_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    print(by_fc.pivot_table(index="method", columns=["stratum", "level"], values="sens_5").round(2).to_string())
    print(by_fc.pivot_table(index="method", columns=["stratum", "level"], values="sens_default").round(2).to_string())
    plot(summ, by_fc)


def plot(summ, by_fc):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.linewidth": 0.5})
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
    meths = [m for m in bf.ORDER if m in set(summ.method) and m not in bf.FIG_EXCLUDE]
    s = summ.set_index("method").reindex(meths)
    ax = axs[0]
    for m in meths:
        hi = m.startswith("ProxLabToolkit")
        ax.scatter(s.loc[m, "fdr_pooled"], s.loc[m, "sens_default"], s=18 if hi else 9,
                   color=bf.COL.get(m, bf.GREY), zorder=3 if hi else 2, edgecolor="none")
        ax.annotate(m, (s.loc[m, "fdr_pooled"], s.loc[m, "sens_default"]), fontsize=4.3, xytext=(2, 1),
                    textcoords="offset points")
    ax.axvline(0.05, color="#bbb", lw=0.5, ls="--")
    ax.set_xlabel("False discovery rate at default threshold\n(spike-in truth)")
    ax.set_ylabel("Sensitivity at default threshold")
    ax = axs[1]
    for m in meths:
        g = by_fc[(by_fc.method == m) & (by_fc.stratum == "log2FC")].sort_values("level")
        hi = m.startswith("ProxLabToolkit")
        ax.plot(g.level, g.sens_5, marker="o", ms=3 if hi else 2, lw=1.6 if hi else 0.7,
                color=bf.COL.get(m, bf.GREY), label=m, zorder=3 if hi else 2)
    ax.set_xlabel("Spiked log2 fold change")
    ax.set_ylabel("Sensitivity at matched error\n(5 false calls per null split)")
    ax.legend(fontsize=4.2, frameon=False, loc="upper left")
    ax = axs[2]
    y = np.arange(len(meths))
    ax.barh(y, s.sens_5, color=[bf.COL.get(m, bf.GREY) for m in meths])
    ax.barh(y, s.sens_1, color="white", alpha=0.45)
    ax.set_yticks(y)
    ax.set_yticklabels(meths, fontsize=5)
    ax.invert_yaxis()
    ax.set_xlabel("Sensitivity at matched error\nbar: 5, light part: 1 false call per null split")
    for a in axs:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    for f in ("pdf", "png"):
        fig.savefig(f"{bf.FIG}/fig2_spikein.{f}", dpi=300)


if __name__ == "__main__":
    main()
