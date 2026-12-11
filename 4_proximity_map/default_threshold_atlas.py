#!/usr/bin/env python3
"""Pooling at each method's default threshold (2026-12-07): does calibration matter when studies are pooled?

scoring_atlas_benchmark.py matched every method's null-call burden before building the atlas, which by design removes
the difference in calibration. Here each method is used as a user would, at its documented default call, so every
study enters the pool with whatever false-call burden the method gives it:
  ProxLabToolkit  adj. P <= 0.05, logFC > 0.25, >= 3 tests (as run_pl_dea())
  P-based methods adj. P <= 0.05, logFC > 0.25 (Limma, proDA, DEP, MSstats, DEqMS, ROTS)
  SAINTexpress    BFDR <= 0.05 (spectral counts; intensity)
(calls as benchmark_figure2.method_table; toolkit results PL_TOOLKIT_RULE=robust).
Everything else as scoring_atlas_benchmark.py: the 695 benchmark comparisons, binding weight = toolkit max_logFC / 95th
percentile among the method's calls in that comparison, map construction and tiers (build_map), setting without the
HCM projects, references Human Cell Map and HPA imaging. Evaluation on each map's own proteins (accuracy and number of
correct assignments), on the proteins common to all maps, and paired bootstrap differences from the toolkit.
Calibration across studies: default-threshold false calls per null split (benchmark_null.tsv) by source dataset;
calls per real comparison by project.
Output: Results/BaitInteractomes/integrated/default_threshold_atlas/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys
import time
from multiprocessing import Pool

os.environ.setdefault("PL_TOOLKIT_RULE", "robust")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import method_benchmark as mb  # noqa: E402
import proximity_map as pm  # noqa: E402
import scoring_atlas_benchmark as sab  # noqa: E402

bf = sab.bf
OUT = f"{pm.IN}/default_threshold_atlas"
METHODS = ["ProxLabToolkit", "SAINTexpress-spc", "SAINTexpress-int", "Limma", "proDA", "DEP", "MSstats", "DEqMS", "ROTS"]
T0 = time.time()
G = {}


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def one(row):
    cid, out_dir, name, key = row
    d = bf.load_toolkit(out_dir, name)
    if d is None:
        return None
    d = d[~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
    tab = bf.method_table(d, bf.load_external("real", key))
    res = pd.DataFrame({"prey": d.prey.values, "max_logFC": d.max_logFC.astype(float).values})
    for m in METHODS:
        res[m] = tab[m].call.values.astype(bool) if m in tab else False
        res[f"has_{m}"] = m in tab
    res["comparison_id"] = cid
    return res


def load_calls():
    f = f"{OUT}/default_calls_long.tsv.gz"
    if os.path.exists(f):
        return pd.read_csv(f, sep="\t")
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    rows = [(r.comparison_id, r.out_dir, r.name, r.comparison_id) for r in real.itertuples()]
    with Pool(10) as p:
        res = [r for r in p.map(one, rows, chunksize=4) if r is not None]
    s = pd.concat(res, ignore_index=True)
    s.to_csv(f, sep="\t", index=False)
    return s


def binding(s, method):
    d = s.loc[s[method].astype(bool), ["comparison_id", "prey", "max_logFC"]].copy()
    d["bait_gene"] = d.comparison_id.str.split("|").str[0]
    d = d[d.prey != d.bait_gene]
    q95 = d[d.max_logFC > 0].groupby("comparison_id").max_logFC.quantile(0.95)
    d["s"] = (d.max_logFC / d.comparison_id.map(q95)).clip(0.05, 1).fillna(0.05)
    d["PXD"] = d.comparison_id.str.split("|").str[1]
    return d


def build(method):
    b = binding(G["s"], method)
    df, shape = sab.build_map(b, G["proj"], G["up"])
    bb = b[b.PXD.isin(G["proj"])]
    return method, df, shape, len(bb), bb.comparison_id.nunique()


def calibration():
    nb = pd.read_csv(f"{bf.BM}/benchmark_null.tsv", sep="\t")
    nl = pd.read_csv(f"{bf.BM}/null.tsv", sep="\t", usecols=["dataset", "name"])
    nb = nb.merge(nl, left_on="null", right_on="name")
    nb = nb[nb.method.isin(METHODS)]
    by = nb.groupby(["method", "dataset"]).n_calls.mean().reset_index()
    summ = by.groupby("method").n_calls.agg(
        datasets="size", mean_over_datasets="mean", median_over_datasets="median",
        min_dataset="min", max_dataset="max", sd="std").reset_index()
    summ["cv_over_datasets"] = summ.sd / summ.mean_over_datasets
    overall = nb.groupby("method").n_calls.agg(mean_per_null="mean",
                                                frac_nulls_any=lambda x: (x > 0).mean()).reset_index()
    return summ.merge(overall, on="method"), by


def main():
    os.makedirs(OUT, exist_ok=True)
    s = load_calls()
    log(f"calls: {s.comparison_id.nunique()} comparisons")
    up, hpa, hcm = pm.load_annotations()
    genes = set(s.prey) | set(s.comparison_id.str.split("|").str[0])
    up_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in genes}
    truths = {"Human Cell Map": {g: pm.coarse_set(hcm["MMF localization"].get(g)) for g in genes},
              "HPA imaging": {g: pm.coarse_set(hpa.text.get(g)) for g in genes}}
    proj = set(s.comparison_id.str.split("|").str[1]) - mb.HCM_PROJ
    avail = [m for m in METHODS if s[f"has_{m}"].mean() > 0.5]
    log(f"methods with results in most comparisons: {avail}")
    G.update(s=s, proj=proj, up=up_sets)

    # calls per comparison by project (non-HCM)
    s["PXD"] = s.comparison_id.str.split("|").str[1]
    sp = s[s.PXD.isin(proj)]
    cpc = sp.groupby(["PXD", "comparison_id"])[avail].sum().reset_index()
    proj_med = cpc.groupby("PXD")[avail].median()
    calls = pd.DataFrame(dict(median_calls_per_comparison=cpc[avail].median(),
                              p90_calls_per_comparison=cpc[avail].quantile(0.9),
                              frac_comparisons_zero_calls=(cpc[avail] == 0).mean(),
                              cv_project_medians=proj_med.std() / proj_med.mean())).reset_index(names="method")
    cal, cal_by = calibration()
    cal.to_csv(f"{OUT}/null_burden_by_method.tsv", sep="\t", index=False)
    cal_by.to_csv(f"{OUT}/null_burden_by_dataset.tsv", sep="\t", index=False)
    calls.to_csv(f"{OUT}/calls_per_comparison.tsv", sep="\t", index=False)

    with Pool(min(len(avail), 9)) as p:
        res = p.map(build, avail, chunksize=1)
    maps, info = {}, []
    for meth, df, shape, ncall, ncomp in res:
        maps[meth] = df
        info.append(dict(method=meth, calls=ncall, comparisons=ncomp, proteins_mapped=shape[0], baits=shape[1],
                         assigned=int(df.pred.notna().sum()), high=int(df.confidence.eq("High").sum()),
                         high_medium=int(df.confidence.isin(["High", "Medium"]).sum())))
        df.to_csv(f"{OUT}/map_{meth}.tsv.gz", sep="\t", index=False)
        log(f"{meth}: {shape}")
    info = pd.DataFrame(info).merge(cal[["method", "mean_per_null", "cv_over_datasets", "max_dataset"]],
                                    on="method", how="left")
    info.to_csv(f"{OUT}/maps.tsv", sep="\t", index=False)

    common = set.intersection(*[set(df.protein[df.pred.notna()]) for df in maps.values()])
    rows = []
    for meth, df in maps.items():
        for ref, truth in truths.items():
            for subset, prots, frac, col, conf in (
                    ("own proteins", set(df.protein[df.pred.notna()]), 1.0, "pred", "conf"),
                    ("own High+Medium", set(df.protein[df.confidence.isin(["High", "Medium"])]), 1.0, "pred", "conf"),
                    ("common proteins", common, 1.0, "pred", "conf"),
                    ("common, top 50%", common, 0.5, "pred", "conf"),
                    ("own proteins, kNN", set(df.protein), 1.0, "knn_pred", "knn_conf"),
                    ("common, kNN", common, 1.0, "knn_pred", "knn_conf")):
                sc = sab.score(df, truth, prots, col, conf, frac)
                d = df[df.protein.isin(prots) & df.protein.map(lambda g: bool(truth.get(g)))]
                d = d.sort_values(conf, ascending=False, kind="stable").iloc[: int(round(frac * len(d)))]
                sc["n_correct"] = int(mb.correct(d[col].values, d.protein.values, truth).sum())
                rows.append(dict(method=meth, reference=ref, subset=subset, n_common=len(common), **sc))
    ev = pd.DataFrame(rows)
    ev.to_csv(f"{OUT}/evaluation.tsv", sep="\t", index=False)

    rng = np.random.default_rng(5)
    prow = []
    tk = maps["ProxLabToolkit"].set_index("protein")
    for ref, truth in truths.items():
        prots = np.array(sorted(g for g in common if truth.get(g)))
        okt = mb.correct(tk.pred.reindex(prots).values, prots, truth).astype(float)
        bt = rng.integers(0, len(prots), (1000, len(prots)))
        for meth, df in maps.items():
            if meth == "ProxLabToolkit":
                continue
            ok = mb.correct(df.set_index("protein").pred.reindex(prots).values, prots, truth).astype(float)
            dd = (ok[bt] - okt[bt]).mean(axis=1)
            prow.append(dict(reference=ref, method=meth, n=len(prots), toolkit=okt.mean(), method_agreement=ok.mean(),
                             diff=ok.mean() - okt.mean(), lo=np.percentile(dd, 2.5), hi=np.percentile(dd, 97.5)))
    pdiff = pd.DataFrame(prow)
    pdiff.to_csv(f"{OUT}/paired_vs_toolkit.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            print("Default-threshold false calls per null split, by source dataset", file=out)
            print(cal.round(2).to_string(index=False), file=out)
            print("\nCalls per real comparison (non-HCM)", file=out)
            print(calls.round(2).to_string(index=False), file=out)
            print("\nMaps", file=out)
            print(info.round(2).to_string(index=False), file=out)
            print("\nEvaluation", file=out)
            print(ev.round(3).to_string(index=False), file=out)
            print("\nPaired differences from the toolkit (common proteins, 95% bootstrap CI)", file=out)
            print(pdiff.round(3).to_string(index=False), file=out)
    log("done")


if __name__ == "__main__":
    main()
