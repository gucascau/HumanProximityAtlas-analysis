#!/usr/bin/env python3
"""Cross-study reproducibility: does a method give the same answer for the same bait in different projects?

27 bait genes were profiled in >= 2 independent projects (68 cross-project comparison pairs). For each pair, the
evaluation is restricted to the proteins tested in both comparisons (so differences in proteome depth do not count
against a method), and per method:
  reproduced calls   calls made in both comparisons, at the matched false-call rate (same cut-offs as
                     matched_fpr_benchmark.py: 1 and 5 false calls per null comparison). At equal error, more
                     reproduced calls = a more reproducible method.
  call Jaccard       |A and B| / |A or B| of those calls (pairs where both are empty are left out)
  enrichment         reproduced calls / overlap expected by chance (|A| |B| / N shared)
  top-50 Jaccard     overlap of the 50 highest-scoring proteins (threshold-free)
  Spearman           rank correlation of the scores over the shared proteins
  reproduced_loc     reproduced calls whose UniProt compartment overlaps the bait's (as in Fig. 2b), to tell
                     reproducible neighbours from abundant proteins that every study picks up
Pairs belonging to one bait are averaged first, so every bait counts once; 95% CIs by bootstrap over baits; paired
comparison with ProxLabToolkit over baits (share of baits where the toolkit is higher / lower).
Output: Results/Benchmark/reproducibility_{pairs,summary,paired}.tsv
"""
import importlib.util
import itertools
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mf", f"{HERE}/matched_fpr_benchmark.py")
mf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mf)
bf = mf.bf
TARGETS = [1, 5]
TOP = 50
REF = "ProxLabToolkit"


def main():
    thr = pd.read_csv(f"{bf.BM}/matched_fpr_thresholds.tsv", sep="\t")
    cut = {(r.method, r.target): r.cutoff for r in thr.itertuples()}
    real = pd.read_csv(f"{bf.BM}/real.tsv", sep="\t")
    real["PXD"] = real.comparison_id.str.split("|").str[1]
    multi = real.groupby("bait_gene").PXD.nunique()
    real = real[real.bait_gene.isin(multi[multi >= 2].index)]
    up, _, _ = bf.load_annotations()
    sets = {g: bf.coarse_set(t) - {bf.BROAD} for g, t in up.cc_text.items()}
    sc = {}
    for r in real.itertuples():
        d = bf.load_toolkit(r.out_dir, r.name)
        if d is None:
            continue
        d = d[(d.prey != r.bait_gene) & ~d.prey.isin(bf.BACKGROUND)].drop_duplicates("prey").reset_index(drop=True)
        sc[r.comparison_id] = {m: pd.Series(v, index=d.prey.values)
                               for m, v in mf.scores(d, bf.load_external("real", r.comparison_id)).items()}
    rows = []
    for bait, g in real.groupby("bait_gene"):
        for a, b in itertools.combinations(g.itertuples(), 2):
            if a.PXD == b.PXD or a.comparison_id not in sc or b.comparison_id not in sc:
                continue
            for m in sc[a.comparison_id]:
                if m not in sc[b.comparison_id]:
                    continue
                x, y = sc[a.comparison_id][m], sc[b.comparison_id][m]
                shared = x.index.intersection(y.index)
                x, y = x[shared].values, y[shared].values
                bset = sets.get(bait, set())
                locb = np.array([bool(sets.get(p, set()) & bset) for p in shared])
                n = len(shared)
                row = dict(bait_gene=bait, pair=f"{a.comparison_id} ~ {b.comparison_id}", method=m, n_shared=n)
                for T in TARGETS:
                    ca, cb = (x >= cut[(m, T)]) & (x > 0), (y >= cut[(m, T)]) & (y > 0)
                    both, either = int((ca & cb).sum()), int((ca | cb).sum())
                    row[f"calls_a_{T}"], row[f"calls_b_{T}"] = int(ca.sum()), int(cb.sum())
                    row[f"reproduced_{T}"] = both
                    row[f"reproduced_loc_{T}"] = int((ca & cb & locb).sum())
                    row[f"jaccard_{T}"] = both / either if either else np.nan
                    exp = ca.sum() * cb.sum() / n if n else np.nan
                    row[f"enrichment_{T}"] = both / exp if exp else np.nan
                ta = set(np.argsort(-x, kind="stable")[:TOP])
                tb = set(np.argsort(-y, kind="stable")[:TOP])
                row["top50_jaccard"] = len(ta & tb) / len(ta | tb)
                row["spearman"] = spearmanr(x, y).correlation if np.std(x) > 0 and np.std(y) > 0 else np.nan
                rows.append(row)
    res = pd.DataFrame(rows)
    res.to_csv(f"{bf.BM}/reproducibility_pairs.tsv", sep="\t", index=False)

    metrics = [f"reproduced_{T}" for T in TARGETS] + [f"reproduced_loc_{T}" for T in TARGETS] + \
        [f"jaccard_{T}" for T in TARGETS] + \
        [f"enrichment_{T}" for T in TARGETS] + ["top50_jaccard", "spearman"]
    per_bait = res.groupby(["method", "bait_gene"])[metrics].mean().reset_index()
    rng = np.random.default_rng(1)
    baits = per_bait.bait_gene.unique()
    boots = [rng.choice(baits, len(baits)) for _ in range(2000)]
    summ = []
    for m, g in per_bait.groupby("method"):
        gi = g.set_index("bait_gene")
        row = dict(method=m, n_baits=len(g), n_pairs=int((res.method == m).sum()))
        for c in metrics:
            row[c] = gi[c].mean()
            bs = [gi[c].reindex(b).mean() for b in boots]
            row[f"{c}_lo"], row[f"{c}_hi"] = np.nanpercentile(bs, [2.5, 97.5])
        summ.append(row)
    summ = pd.DataFrame(summ).sort_values("reproduced_1", ascending=False)
    summ.to_csv(f"{bf.BM}/reproducibility_summary.tsv", sep="\t", index=False)

    ref = per_bait[per_bait.method == REF].set_index("bait_gene")
    pr = []
    for m, g in per_bait.groupby("method"):
        if m == REF:
            continue
        o = g.set_index("bait_gene").reindex(ref.index)
        for c in ("reproduced_1", "reproduced_5", "reproduced_loc_1", "reproduced_loc_5", "top50_jaccard", "spearman"):
            dlt = (ref[c] - o[c]).dropna()
            pr.append(dict(method=m, metric=c, toolkit_higher=(dlt > 0).mean(), equal=(dlt == 0).mean(),
                           toolkit_lower=(dlt < 0).mean(), mean_difference=dlt.mean()))
    pr = pd.DataFrame(pr)
    pr.to_csv(f"{bf.BM}/reproducibility_paired.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    show = ["method", "n_baits", "n_pairs"] + metrics
    print(summ[show].round(3).to_string(index=False))
    print(pr.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
