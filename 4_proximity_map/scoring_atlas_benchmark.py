#!/usr/bin/env python3
"""Does the spatial result depend on ProxLabToolkit, or mainly on pooling data?

Alternative atlases are built from the calls of other scoring methods while everything else is fixed:
  experiments  the 695 benchmark comparisons (= the atlas without the WT1 comparison, which has no external scores)
  calls        each method's score cut-off matched on the 260 null splits to the same null-call burden
               (Results/Benchmark/matched_fpr_thresholds.tsv; TARGET mean false calls per null comparison; main 5,
               the toolkit default's burden, sensitivity 1); scores as in benchmark_figure2.method_table
               (-log10 P if logFC > 0 for P-based methods, SaintScore for SAINTexpress). Also the toolkit's default
               atlas rule (adj. P <= 0.05, logFC > 0.25, >= 3 tests) for reference. Toolkit results: run with
               PL_TOOLKIT_RULE=robust (Results/Rerun_robust, as Figs 2-3 and the atlas since 2026-11-13).
  weights      binding strength = the comparison's toolkit max_logFC / 95th percentile among that method's calls in the
               comparison, clipped to [0.05, 1] (a call with logFC <= 0 still counts, at the floor)
  map          proximity_map.py construction: max per bait gene, proteins bound by >= 2 baits, rows scaled, NMF k = 20,
               components named by enriched UniProt class, bootstrap reproducibility (N_BOOT refits on 80% of baits),
               High / Medium tiers as in the published map; plus kNN (method_benchmark.m_knn) as a second model
  evaluation   as method_benchmark.py: Human Cell Map (setting without the HCM projects), HPA imaging; agreement,
               permuted baseline, lift; on each map's own proteins, on the proteins common to all maps, and at
               matched coverage (each map's most confident 50% of the common proteins)
Output: Results/BaitInteractomes/integrated/scoring_atlas_benchmark/
Usage: python3 scoring_atlas_benchmark.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import importlib.util
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import method_benchmark as mb  # noqa: E402
import proximity_map as pm  # noqa: E402

spec = importlib.util.spec_from_file_location("bf", f"{HERE}/../2_benchmark/benchmark_figure2.py")
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

OUT = f"{pm.IN}/scoring_atlas_benchmark"
METHODS = ["ProxLabToolkit", "proDA", "SAINTexpress-int", "SAINTexpress-spc", "Limma"]
TARGETS = [5.0, 1.0]
N_BOOT = 10
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def one(row):
    """Scores of every method for one comparison (toolkit-tested proteins)."""
    cid, out_dir, name, key = row
    d = bf.load_toolkit(out_dir, name)
    if d is None:
        return None
    d = d[~d.prey.isin(bf.BACKGROUND)].reset_index(drop=True)
    tab = bf.method_table(d, bf.load_external("real", key))
    lf = d.max_logFC.astype(float).values
    adj = d.FinaladjP_FisherCorrected.astype(float).values
    votes = d.n_methods_hit.astype(float).values if "n_methods_hit" in d else np.full(len(d), np.inf)
    res = pd.DataFrame({"prey": d.prey.values, "max_logFC": lf,          # toolkit default call, as run_pl_dea()
                        "default_call": (adj <= 0.05) & (lf > 0.25) & (votes >= bf.TK_MIN_METHODS)})
    for m in METHODS:
        res[m] = tab[m].score.values.astype(float) if m in tab else np.nan
    res["comparison_id"] = cid
    return res


def load_scores():
    f = f"{OUT}/scores_long.tsv.gz"
    if os.path.exists(f):
        return pd.read_csv(f, sep="\t")
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    rows = [(r.comparison_id, r.out_dir, r.name, r.comparison_id) for r in real.itertuples()]
    with Pool(10) as p:
        res = [r for r in p.map(one, rows, chunksize=4) if r is not None]
    s = pd.concat(res, ignore_index=True)
    s.to_csv(f, sep="\t", index=False)
    return s


def binding_table(s, method, target, thr):
    """Binding rows (comparison, bait, prey, weight) for one method's calls."""
    d = s[["comparison_id", "prey", "max_logFC"]].copy()
    if method == "ProxLabToolkit default":
        call = s.default_call.values
    else:
        sc = np.nan_to_num(s[method].values.astype(float), nan=0.0)
        call = (sc >= thr) & (sc > 0)
    d = d[call].copy()
    d["bait_gene"] = d.comparison_id.str.split("|").str[0]
    d = d[d.prey != d.bait_gene]
    q95 = d[d.max_logFC > 0].groupby("comparison_id").max_logFC.quantile(0.95)
    d["s"] = (d.max_logFC / d.comparison_id.map(q95)).clip(0.05, 1).fillna(0.05)
    d["PXD"] = d.comparison_id.str.split("|").str[1]
    return d


def build_map(b, projects, up_sets):
    m = mb.matrix(b, projects)
    preys = list(m.index)
    W, H, share, assign, score = pm.fit(m, pm.K_DEFAULT)
    names = pm.component_compartment(assign, up_sets, preys)
    pred = np.array([names.get(a) for a in assign], dtype=object)
    rng = np.random.default_rng(7)
    same = np.zeros(len(preys))
    for bi in range(N_BOOT):
        cols = rng.choice(m.shape[1], int(0.8 * m.shape[1]), replace=False)
        mbt = m.iloc[:, cols]
        keep = (mbt.values > 0).sum(axis=1) > 0
        mbt = mbt[keep].div(mbt[keep].max(axis=1), axis=0)
        ab = pm.fit(mbt, pm.K_DEFAULT, seed=100 + bi)[3]
        nn = pm.component_compartment(ab, up_sets, list(mbt.index))
        pb = np.array([None] * len(preys), dtype=object)
        pb[np.where(keep)[0]] = [nn.get(a) for a in ab]
        same += pb == pred
    repro = same / N_BOOT
    comp_repro = pd.Series(repro).groupby(assign).median()
    lowspec = set(comp_repro.index[comp_repro < pm.MIN_REPRO])
    pred[np.isin(assign, list(lowspec))] = None
    nb = (m > 0).sum(axis=1)
    nproj = b[b.PXD.isin(projects)].groupby("prey").PXD.nunique().reindex(preys).fillna(0)
    df = pd.DataFrame(dict(protein=preys, pred=pred, conf=score, reproducibility=repro, n_baits=nb.values,
                           n_projects=nproj.values))
    df["confidence"] = np.select([df.pred.isna(),
                                  (df.conf >= 0.5) & (df.n_baits >= 3) & (df.n_projects >= 2) & (df.reproducibility >= 0.8),
                                  (df.conf >= 0.3) & (df.n_projects >= 2) & (df.reproducibility >= 0.6)],
                                 ["Not assigned", "High", "Medium"], "Low")
    kp, kc, _ = mb.m_knn(m, up_sets, up_sets)
    df["knn_pred"], df["knn_conf"] = kp, kc
    return df, m.shape


def score(df, truth, proteins, col="pred", conf="conf", frac=1.0):
    d = df[df.protein.isin(proteins) & df.protein.map(lambda g: bool(truth.get(g)))]
    d = d.sort_values(conf, ascending=False, kind="stable").iloc[: int(round(frac * len(d)))]
    ok = mb.correct(d[col].values, d.protein.values, truth)
    base = mb.analytic_baseline(d[col].values, [truth[g] for g in d.protein])
    return dict(n=len(d), agreement=ok.mean() if len(d) else np.nan, baseline=base,
                lift=(ok.mean() - base) if len(d) else np.nan)


def main():
    os.makedirs(OUT, exist_ok=True)
    s = load_scores()
    log(f"scores: {s.comparison_id.nunique()} comparisons, {len(s):,} rows")
    thr = pd.read_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t")
    up, hpa, hcm = pm.load_annotations()
    genes = set(s.prey) | set(s.comparison_id.str.split("|").str[0])
    up_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in genes}
    truths = {"Human Cell Map": {g: pm.coarse_set(hcm["MMF localization"].get(g)) for g in genes},
              "HPA imaging": {g: pm.coarse_set(hpa.text.get(g)) for g in genes}}
    all_proj = set(s.comparison_id.str.split("|").str[1])
    settings = {"noHCM": all_proj - mb.HCM_PROJ, "all": all_proj}

    runs = [("ProxLabToolkit default", None, None)]
    for t in TARGETS:
        for m in METHODS:
            r = thr[(thr.method == m) & np.isclose(thr.target, t)]
            if len(r):
                runs.append((m, t, float(r.cutoff.iloc[0])))
    maps, info = {}, []
    for meth, t, c in runs:
        b = binding_table(s, meth, t, c)
        for st, proj in settings.items():
            if t != TARGETS[0] and st == "all":
                continue
            df, shape = build_map(b, proj, up_sets)
            maps[(meth, t, st)] = df
            bb = b[b.PXD.isin(proj)]
            info.append(dict(method=meth, target=t, setting=st, calls=len(bb),
                             calls_per_comparison=len(bb) / bb.comparison_id.nunique(),
                             unique_pairs=bb[["bait_gene", "prey"]].drop_duplicates().shape[0],
                             proteins_mapped=shape[0], baits=shape[1],
                             high=int(df.confidence.eq("High").sum()),
                             high_medium=int(df.confidence.isin(["High", "Medium"]).sum())))
            log(f"{meth} target={t} {st}: {shape}; High {info[-1]['high']}, High+Medium {info[-1]['high_medium']}")
    info = pd.DataFrame(info)
    info.to_csv(f"{OUT}/maps.tsv", sep="\t", index=False)

    rows = []
    for st in settings:
        refs = {k: v for k, v in truths.items() if st == "noHCM" or k != "Human Cell Map"}
        for t in [None] + TARGETS:
            keys = [k for k in maps if k[2] == st and (k[1] == t or (k[0] == "ProxLabToolkit default"))]
            if t is None or len(keys) < 2:
                continue
            common = set.intersection(*[set(maps[k].protein) for k in keys])
            for k in keys:
                df = maps[k]
                for ref, truth in refs.items():
                    for subset, prots, frac, col, conf in (
                            ("own proteins", set(df.protein), 1.0, "pred", "conf"),
                            ("own High+Medium", set(df.protein[df.confidence.isin(["High", "Medium"])]), 1.0,
                             "pred", "conf"),
                            ("own High", set(df.protein[df.confidence.eq("High")]), 1.0, "pred", "conf"),
                            ("common proteins", common, 1.0, "pred", "conf"),
                            ("common, top 50%", common, 0.5, "pred", "conf"),
                            ("common, kNN", common, 1.0, "knn_pred", "knn_conf"),
                            ("common, kNN top 50%", common, 0.5, "knn_pred", "knn_conf")):
                        rows.append(dict(setting=st, comparison_target=t, method=k[0], target=k[1], reference=ref,
                                         subset=subset, n_common=len(common),
                                         **score(df, truth, prots, col, conf, frac)))
    ev = pd.DataFrame(rows).drop_duplicates()
    ev.to_csv(f"{OUT}/evaluation.tsv", sep="\t", index=False)

    # paired bootstrap on common proteins: lift(method) - lift(ProxLabToolkit, same target)
    rng = np.random.default_rng(3)
    prow = []
    for st in settings:
        refs = {k: v for k, v in truths.items() if st == "noHCM" or k != "Human Cell Map"}
        for t in TARGETS:
            keys = [k for k in maps if k[2] == st and k[1] == t]
            if not keys:
                continue
            common = sorted(set.intersection(*[set(maps[k].protein) for k in keys]))
            for ref, truth in refs.items():
                prots = np.array([g for g in common if truth.get(g)])
                T = np.array([[c in truth[g] for c in mb.C] for g in prots])
                boots = [np.arange(len(prots))] + [rng.integers(0, len(prots), len(prots)) for _ in range(500)]

                def lift(df, idx, frac):
                    d = df.set_index("protein").reindex(prots)
                    pc = np.array([mb.CI.get(x, -1) if isinstance(x, str) else -1 for x in d.pred.values])
                    cf = d.conf.fillna(-1).values
                    o = idx[np.argsort(-cf[idx], kind="stable")[: int(round(frac * len(idx)))]]
                    p = pc[o]
                    ok = np.where(p >= 0, T[o, np.clip(p, 0, None)], False)
                    return ok.mean() - sum(np.mean(p == c) * T[o, c].mean() for c in range(len(mb.C)))
                for frac in (1.0, 0.5):
                    ref_l = np.array([lift(maps[("ProxLabToolkit", t, st)], ix, frac) for ix in boots])
                    for k in keys:
                        if k[0] == "ProxLabToolkit":
                            continue
                        dl = np.array([lift(maps[k], ix, frac) for ix in boots]) - ref_l
                        prow.append(dict(setting=st, target=t, reference=ref, coverage=frac, method=k[0],
                                         n=len(prots), toolkit_lift=ref_l[0], method_lift=ref_l[0] + dl[0],
                                         diff=dl[0], lo=np.percentile(dl[1:], 2.5), hi=np.percentile(dl[1:], 97.5)))
    pdiff = pd.DataFrame(prow)
    pdiff.to_csv(f"{OUT}/paired_lift_vs_toolkit.tsv", sep="\t", index=False)
    for k, df in maps.items():
        df.assign(method=k[0], target=k[1], setting=k[2]).to_csv(
            f"{OUT}/map_{k[0].replace(' ', '_')}_{k[1]}_{k[2]}.tsv.gz", sep="\t", index=False)

    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            pd.set_option("display.width", 250)
            print("Maps (calls at matched null burden; target = mean false calls per null comparison)", file=out)
            print(info.round(1).to_string(index=False), file=out)
            print("\nEvaluation", file=out)
            print(ev.round(3).to_string(index=False), file=out)
            print("\nPaired lift differences vs ProxLabToolkit (common proteins; 95% bootstrap CI)", file=out)
            print(pdiff.round(3).to_string(index=False), file=out)
    log("done")


if __name__ == "__main__":
    main()
