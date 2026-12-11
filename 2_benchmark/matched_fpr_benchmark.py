#!/usr/bin/env python3
"""Sensitivity at a matched false-positive rate.

Each method's default threshold differs, so raw call counts and precision are not comparable. Here every method gets
its own score cut-off, chosen on the 260 control-vs-control null splits so that it makes the same mean number of
false calls per null comparison (targets 0.5, 1, 2, 5, 10). Those cut-offs are then applied to the 695 real
comparisons, and we count how many calls agree with the bait's compartment (localization) or are known physical
interactions. At equal error, the method that recovers more true neighbours is more sensitive.

Scores are the same as in benchmark_figure2.py (higher = more confident): -log10(P) for logFC > 0 (else 0) for
P-based methods, Fused_Score for logFC > 0, SaintScore, MiST, CompPASS WD, CRAPome fold change, Perseus -log10(P).
HGScore and SFINX were not run on the null splits and are left out.
Cut-off for target T: the (T x n_null)-th largest score pooled over all null comparisons (each null comparison
weighted equally); with ties the achieved null rate is reported. A call needs score >= cut-off and score > 0.
Also: partial ROC AUC (FPR <= 0.1, McClish-standardized) per real comparison for both ground truths.
Output: Results/Benchmark/matched_fpr_{thresholds,real,summary}.tsv, figures/fig2_matched_fpr.{pdf,png}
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
spec = importlib.util.spec_from_file_location("bf", f"{HERE}/benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

TARGETS = [0.5, 1, 2, 5, 10]
MAIN = 1                                     # primary target, fixed before looking at results


def scores(d, s):
    return {m: np.nan_to_num(t.score.values.astype(float), nan=0.0)
            for m, t in bf.method_table(d, s).items() if m not in bf.NO_NULL}


def main():
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    null = pd.read_csv(f"{bf.BM}/null.tsv", sep="\t")
    up, _, _ = bf.load_annotations()
    sets = {g: bf.coarse_set(t) - {bf.BROAD} for g, t in up.cc_text.items()}
    m, ens = bf.symbol_mapper()
    ref = bf.load_references(m, ens)

    # ---- null scores
    nsc = {}
    for r in null.itertuples():
        d = bf.load_toolkit(r.out_dir, r.name)
        if d is None:
            continue
        d = d[~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
        for meth, sc in scores(d, bf.load_external("null", f"{r.dataset}|{r.name}")).items():
            nsc.setdefault(meth, []).append(sc)
    trows, cut = [], {}
    for meth, lst in nsc.items():
        n = len(lst)
        pooled = np.sort(np.concatenate(lst))[::-1]
        for T in TARGETS:
            k = int(round(T * n))
            t = pooled[k - 1] if k <= len(pooled) else 0.0
            t = max(t, np.nextafter(0, 1))   # a call always needs score > 0
            ach = np.mean([(x >= t).sum() for x in lst])
            frac = np.mean([(x >= t).any() for x in lst])
            cut[(meth, T)] = t
            trows.append(dict(method=meth, target=T, n_null=n, cutoff=t, achieved_mean_false=ach,
                              achieved_frac_any=frac))
    thr = pd.DataFrame(trows)
    thr.to_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t", index=False)
    print(thr[thr.target == MAIN].to_string(index=False), flush=True)

    # ---- real comparisons
    rows = []
    for k, r in enumerate(real.itertuples()):
        d = bf.load_toolkit(r.out_dir, r.name)
        if d is None:
            continue
        d = d[(d.prey != r.bait_gene) & ~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
        bset = sets.get(r.bait_gene, set())
        loc = np.array([np.nan if not sets.get(p) or not bset else float(bool(sets[p] & bset)) for p in d.prey])
        pairs = pd.DataFrame({"bait_gene": r.bait_gene, "prey": d.prey, "PXD": r.comparison_id.split("|")[1]})
        pairs["bait_hgnc"], pairs["prey_hgnc"] = pairs.bait_gene.map(m), pairs.prey.map(m)
        sup = bf.support_columns(pairs, ref)
        phys = (sup.BioGRID_nonPL | sup.BioPlex_293T | sup.BioPlex_HCT116 | sup.CORUM | sup.HuRI
                | sup.IntAct_nonPL).values.astype(bool)
        ok = ~np.isnan(loc)
        locb = np.nan_to_num(loc).astype(bool)
        for meth, sc in scores(d, bf.load_external("real", r.comparison_id)).items():
            row = dict(comparison_id=r.comparison_id, method=meth)
            for T in TARGETS:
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
        if k % 100 == 0:
            print(f"{k} comparisons", flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(f"{bf.BM}/matched_fpr_real.tsv", sep="\t", index=False)

    # ---- summary: per comparison means, and paired win rate of ProxLabToolkit vs each method at MAIN
    srows = []
    for meth, g in res.groupby("method"):
        for T in TARGETS:
            srows.append(dict(method=meth, target=T, mean_calls=g[f"calls_{T}"].mean(),
                              mean_loc_true=g[f"loc_true_{T}"].mean(), mean_phys_true=g[f"phys_true_{T}"].mean(),
                              precision_loc=g[f"loc_true_{T}"].sum() / max(1, g[f"loc_annot_{T}"].sum()),
                              precision_phys=g[f"phys_true_{T}"].sum() / max(1, g[f"calls_{T}"].sum()),
                              median_pauc_loc=g.pauc_loc.median(), median_pauc_phys=g.pauc_phys.median()))
    summ = pd.DataFrame(srows)
    ref_m = "ProxLabToolkit"
    a = res[res.method == ref_m].set_index("comparison_id")
    win = []
    for meth, g in res.groupby("method"):
        if meth == ref_m:
            continue
        b = g.set_index("comparison_id").reindex(a.index)
        for col in (f"loc_true_{MAIN}", f"phys_true_{MAIN}"):
            dlt = (a[col] - b[col]).dropna()
            win.append(dict(method=meth, metric=col, toolkit_more=(dlt > 0).mean(), equal=(dlt == 0).mean(),
                            toolkit_fewer=(dlt < 0).mean(), median_difference=dlt.median()))
    win = pd.DataFrame(win)
    summ.to_csv(f"{bf.BM}/matched_fpr_summary.tsv", sep="\t", index=False)
    win.to_csv(f"{bf.BM}/matched_fpr_winrates.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(summ[summ.target == MAIN].sort_values("mean_loc_true", ascending=False).round(3).to_string(index=False))
    print(win.round(3).to_string(index=False))
    plot(summ, thr)


def plot(summ, thr):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.linewidth": 0.5})
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), constrained_layout=True)
    meths = [mm for mm in bf.COL if mm in set(summ.method) and mm not in bf.FIG_EXCLUDE]
    for ax, col, lab in ((axs[0], "mean_loc_true", "Localization-consistent calls\nper comparison"),
                         (axs[1], "mean_phys_true", "Known physical interactions\nper comparison")):
        for mm in meths:
            g = summ[summ.method == mm].sort_values("target")
            hi = mm.startswith("ProxLabToolkit")
            ax.plot(g.target, g[col], marker="o", ms=2.5 if not hi else 3.5, lw=0.8 if not hi else 1.8,
                    color=bf.COL.get(mm, "#999"), label=mm, zorder=3 if hi else 2)
        ax.set_xscale("log")
        ax.set_xticks(TARGETS)
        ax.set_xticklabels([str(t) for t in TARGETS])
        ax.set_xlabel("Matched false calls per null comparison")
        ax.set_ylabel(lab)
        ax.axvline(MAIN, color="#bbb", lw=0.5, ls="--")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    g = summ[summ.target == MAIN].set_index("method").reindex(meths)
    y = np.arange(len(meths))
    axs[2].barh(y - 0.2, g.median_pauc_loc, 0.38, color=[bf.COL.get(mm, "#999") for mm in meths])
    axs[2].barh(y + 0.2, g.median_pauc_phys, 0.38, color=[bf.COL.get(mm, "#999") for mm in meths], alpha=0.45)
    axs[2].set_yticks(y)
    axs[2].set_yticklabels(meths, fontsize=5.2)
    axs[2].invert_yaxis()
    axs[2].axvline(0.5, color="#bbb", lw=0.5, ls="--")
    axs[2].set_xlim(0.45, max(0.65, np.nanmax(g[["median_pauc_loc", "median_pauc_phys"]].values) + 0.02))
    axs[2].set_xlabel("Median partial AUC (FPR <= 0.1)\ndark: localization, light: physical")
    for sp in ("top", "right"):
        axs[2].spines[sp].set_visible(False)
    axs[0].legend(fontsize=4.6, frameon=False, ncol=1, loc="upper left")
    for f in ("pdf", "png"):
        fig.savefig(f"{bf.FIG}/fig2_matched_fpr.{f}", dpi=300)


if __name__ == "__main__":
    main()
