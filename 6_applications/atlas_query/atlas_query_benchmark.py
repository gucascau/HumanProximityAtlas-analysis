#!/usr/bin/env python3
"""Project hold-out benchmark of the atlas query (atlas_query.py): how well does projecting a new experiment into the
atlas work, from which scoring pipeline, and with how many calls?

Hold-out: for every atlas project P (84 + WT1Proximity), the map is refitted without P (atlas_query.build_map,
components matched to the published neighbourhoods) and every comparison of P is queried against it, as a user with a
new experiment would. A bait gene profiled in other projects stays in the map ("known bait"); otherwise "new bait".

Inputs per comparison (all tested proteins, so the experiment's own background):
  ProxLabToolkit   toolkit default call (adj. P <= 0.05, log2FC > 0.25, >= 3 tests), score log2FC
  proDA, Limma, SAINTexpress-int, SAINTexpress-spc, ProxLabToolkit-matched
                   each method's score with the cut-off matched to 5 false calls per null comparison
                   (Results/Benchmark/matched_fpr_thresholds.tsv, as the scoring-swap atlases), score = the method's
                   score, read as a generic table (percentile ranks). Not available for WT1 (no external scores).
Metrics
  placement     top non-low-specificity neighbourhood's compartment in the bait placement (NNLS) is among the bait's
                UniProt / HPA (Enhanced/Supported/Approved) coarse compartments; chance = predictions permuted across
                comparisons (1,000 permutations)
  self-recovery known baits only: rank of the bait gene's own atlas profile among all atlas baits by partner overlap
                and by neighbourhood-weight cosine (top-1 / top-10)
  nearest baits top 10 by partner overlap, bait gene itself excluded: fraction with a non-proximity interaction with
                the bait (BioGRID non-PL, BioPlex, HuRI, CORUM) and fraction sharing a UniProt compartment; chance =
                the same fraction over all atlas baits
  ranking       calls on the map ranked by A score, B rarity, C score + atlas context; average precision for two
                labels: (i) non-proximity interaction with the bait, (ii) called for the same bait gene in another
                project (known baits); comparisons with >= 3 positives and >= 10 mapped calls
  downsampling  toolkit calls, random subsets of n = 10, 20, 30, 50, 100, 200 calls (3 draws; other calls set to not
                called): placement, self-recovery, nearest-bait interaction fraction
Output: Results/BaitInteractomes/integrated/atlas_query/benchmark/  (per_query.tsv, ranking.tsv, summary.txt)
Usage: python3 atlas_query_benchmark.py [--workers 8] [--projects PXD...]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import argparse
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, f"{HERE}/../NetworkComparison")
import atlas_query as aq  # noqa: E402
import proximity_map as pm  # noqa: E402

BM = f"{aq.B}/Results/Benchmark"
OUT = f"{aq.IN}/atlas_query/benchmark"
EXT = ["proDA", "Limma", "SAINTexpress-int", "SAINTexpress-spc", "ProxLabToolkit"]
TARGET = 5.0
DOWN = [10, 20, 30, 50, 100, 200]
N_DRAW, SEED, TOPN = 3, 7, 10
NONPROX = ("BioGRID_nonPL", "BioPlex_293T", "BioPlex_HCT116", "HuRI", "CORUM")
G = {}   # shared with workers (fork)


def setup():
    t0 = time.time()
    L = aq.load_inputs()
    full = pd.read_csv(f"{aq.IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected",
                                "n_methods_hit"])
    full = full[full.comparison_id.isin(L.comparison_id.unique())]
    sc = pd.read_csv(f"{aq.IN}/scoring_atlas_benchmark/scores_long.tsv.gz", sep="\t")
    thr = pd.read_csv(f"{BM}/matched_fpr_thresholds.tsv", sep="\t")
    thr = thr[thr.target == TARGET].set_index("method").cutoff
    up, hpa, hcm = pm.load_annotations()
    baits = L.bait_gene.unique()
    loc = {g: (pm.coarse_set(up.cc_text.get(g)), pm.coarse_set(hpa.text.get(g))) for g in baits}
    import annotate_binding_proteins as abp
    mp, ens = abp.symbol_mapper()
    ref = abp.load_references(mp, ens)
    known = {}
    for (x, y), v in ref.items():
        if any(v.get(k) for k in NONPROX):
            known.setdefault(x, set()).add(y)
            known.setdefault(y, set()).add(x)
    G.update(L=L, full=full, sc=sc, thr=thr, loc=loc, known=known, mp=mp,
             cmp=L[["comparison_id", "PXD_ID", "bait_gene"]].drop_duplicates("comparison_id"))
    up_all = {}
    G["up_sets"] = up_all
    G["up"] = up
    print(f"setup {time.time() - t0:.0f}s: {G['cmp'].shape[0]} comparisons, {G['cmp'].PXD_ID.nunique()} projects, "
          f"{len(known)} proteins with non-proximity interactions", flush=True)


def kn(a):
    return G["known"].get(G["mp"](a), set())


def up_set(g):
    s = G["up_sets"].get(g)
    if s is None:
        s = G["up_sets"][g] = pm.coarse_set(G["up"].cc_text.get(g))
    return s


def tables(cid, bait):
    """(label, standardised table, info) per scoring input."""
    out = []
    d = G["full"][(G["full"].comparison_id == cid) & (G["full"].prey != bait)]
    t, info = aq.read_table(d[["prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"]], bait=bait)
    out.append(("ProxLabToolkit default", t, info))
    s = G["sc"][G["sc"].comparison_id == cid]
    for m in EXT:
        if not len(s) or s[m].isna().all():
            continue
        x = pd.DataFrame(dict(gene=s.prey.values, score=s[m].values.astype(float)))
        x["called"] = (x.score >= G["thr"][m]) & (x.score > 0)
        t, info = aq.read_table(x, gene="gene", score="score", called="called", score_kind="other", bait=bait)
        out.append((f"{m} (matched)", t, info))
    return out


def metrics(res, bait, amap, in_map):
    qc = res["qc"].set_index("item").value
    upl, hpl = G["loc"].get(bait, (set(), set()))
    comp = qc.get("placement_top_compartment")
    r = dict(n_called=int(qc["called"]), n_mapped=int(qc["mapped_calls"]), placement=comp,
             bait_uniprot=";".join(sorted(upl)), bait_hpa=";".join(sorted(hpl)),
             correct_uniprot=(comp in upl) if upl else np.nan, correct_hpa=(comp in hpl) if hpl else np.nan)
    nb = res["nearest_baits"]
    if in_map:
        for k in ("overlap", "cosine"):
            r[f"self_rank_{k}"] = int(nb.loc[nb.bait == bait, f"rank_{k}"].iloc[0])
    r["n_atlas_baits"] = len(nb)
    others = nb[nb.bait != bait]
    top = others.head(TOPN).bait
    kb = kn(bait)
    if kb:
        isk = others.bait.map(lambda b: aq_known(b, kb))
        r["nearest_known_frac"] = isk.loc[top.index].mean()
        r["nearest_known_chance"] = isk.mean()
    if upl:
        same = others.bait.map(lambda b: bool(up_set(b) & upl) if up_set(b) else np.nan)
        r["nearest_samecomp_frac"] = same.loc[top.index].mean()
        r["nearest_samecomp_chance"] = same.mean()
    return r


def aq_known(b, kb):
    return G["mp"](b) in kb


def ranking_rows(res, bait, amap, in_map):
    if "candidate_ranking" not in res:
        return []
    d = res["candidate_ranking"]
    d = d[~d.unmapped]
    if len(d) < 10:
        return []
    labels = {}
    kb = kn(bait)
    if kb:
        labels["non-proximity interaction"] = d.index.map(lambda p: G["mp"](p) in kb).values
    if in_map:
        rep = amap.partners.get(bait, set())
        labels["called for the bait elsewhere"] = d.index.isin(rep)
    rows = []
    for lab, y in labels.items():
        if y.sum() < 3 or y.sum() == len(y):
            continue
        row = dict(label=lab, n=len(d), n_pos=int(y.sum()), base_rate=y.mean())
        for nm, s in (("A_score", -d.rank_A_score.values), ("B_rarity", -d.rank_B_rarity.values),
                      ("C_atlas", -d.rank_C_atlas.values), ("atlas_only", d.atlas_score.values)):
            row[f"AP_{nm}"] = average_precision_score(y, s)
            row[f"P20_{nm}"] = y[np.argsort(-s, kind="stable")[:20]].mean()
        rows.append(row)
    return rows


def run_project(pxd):
    t0 = time.time()
    amap = aq.build_map(drop=[pxd], inputs=G["L"])
    rng = np.random.default_rng(SEED)
    per, rk = [], []
    for c in G["cmp"][G["cmp"].PXD_ID == pxd].itertuples():
        bait = c.bait_gene
        in_map = bait in amap.H.columns
        base = dict(comparison_id=c.comparison_id, PXD_ID=pxd, bait=bait, known_bait=in_map)
        for lab, t, info in tables(c.comparison_id, bait):
            if t.called.sum() == 0:
                continue
            res = aq.query(t, amap, info, network=False)
            per.append(dict(base, input=lab, n_calls_drawn=np.nan, **metrics(res, bait, amap, in_map)))
            rk += [dict(base, input=lab, **x) for x in ranking_rows(res, bait, amap, in_map)]
            if lab != "ProxLabToolkit default":
                continue
            ci = np.flatnonzero(t.called.values)
            for n in DOWN:
                if len(ci) <= n:
                    continue
                for k in range(N_DRAW):
                    keep = rng.choice(ci, n, replace=False)
                    tt = t.copy()
                    tt["called"] = False
                    tt.iloc[keep, tt.columns.get_loc("called")] = True
                    r2 = aq.query(tt, amap, info, network=False)
                    per.append(dict(base, input="ProxLabToolkit default (downsampled)", n_calls_drawn=n, draw=k,
                                    **metrics(r2, bait, amap, in_map)))
    print(f"{pxd}: {len(per)} queries in {time.time() - t0:.0f}s", flush=True)
    return per, rk


def summarise(per, rk, out):
    rng = np.random.default_rng(1)
    lines = []
    main = per[per.input != "ProxLabToolkit default (downsampled)"]
    lines.append(f"{main.comparison_id.nunique()} comparisons from {main.PXD_ID.nunique()} held-out projects; "
                 f"known baits {main.drop_duplicates('comparison_id').known_bait.sum()}")
    lines.append("\n1 placement accuracy (top compartment among the bait's annotated compartments) vs permuted")
    for inp, g in main.groupby("input"):
        for src in ("uniprot", "hpa"):
            x = g.dropna(subset=[f"correct_{src}"])
            if not len(x):
                continue
            pred = x.placement.values
            sets = [set(s.split(";")) for s in x[f"bait_{src}"]]
            perm = [np.mean([p in s for p, s in zip(rng.permutation(pred), sets)]) for _ in range(1000)]
            for grp, xx in (("all", x), ("new baits", x[~x.known_bait])):
                if len(xx) < 5:
                    continue
                idx = np.isin(x.index, xx.index)
                pp = [np.mean([p in s for p, s, i in zip(rng.permutation(pred), sets, idx) if i]) for _ in range(200)]
                lines.append(f"  {inp:36s} {src:8s} {grp:10s} n={len(xx):4d}  acc {xx[f'correct_{src}'].mean():.3f}"
                             f"  chance {np.mean(pp):.3f}")
    lines.append("\n2 self-recovery (known baits): own profile rank among atlas baits")
    for inp, g in main[main.known_bait].groupby("input"):
        for k in ("overlap", "cosine"):
            v = g[f"self_rank_{k}"].dropna()
            lines.append(f"  {inp:36s} {k:8s} n={len(v):4d} top1 {np.mean(v == 1):.3f} top10 {np.mean(v <= 10):.3f} "
                         f"median rank {v.median():.0f} of {g.n_atlas_baits.median():.0f}")
    lines.append("\n3 nearest 10 baits (bait itself excluded) vs all atlas baits")
    for inp, g in main.groupby("input"):
        for k in ("known", "samecomp"):
            x = g.dropna(subset=[f"nearest_{k}_frac"])
            lines.append(f"  {inp:36s} {k:9s} n={len(x):4d} top10 {x[f'nearest_{k}_frac'].mean():.3f} "
                         f"chance {x[f'nearest_{k}_chance'].mean():.3f}")
    lines.append("\n4 ranking: mean average precision (paired over comparisons); Wilcoxon C vs A")
    from scipy.stats import wilcoxon
    for (inp, lab), g in rk.groupby(["input", "label"]):
        try:
            p = wilcoxon(g.AP_C_atlas, g.AP_A_score).pvalue
        except ValueError:
            p = np.nan
        lines.append(f"  {inp:36s} {lab:32s} n={len(g):4d} base {g.base_rate.mean():.3f} A {g.AP_A_score.mean():.3f} "
                     f"B {g.AP_B_rarity.mean():.3f} C {g.AP_C_atlas.mean():.3f} atlas-only {g.AP_atlas_only.mean():.3f} "
                     f"C>A {np.mean(g.AP_C_atlas > g.AP_A_score):.2f} P={p:.2g} | P@20 A {g.P20_A_score.mean():.3f} "
                     f"C {g.P20_C_atlas.mean():.3f}")
    lines.append("\n5 downsampling (toolkit calls; mean over comparisons and draws)")
    ds = per[per.input == "ProxLabToolkit default (downsampled)"]
    full = main[main.input == "ProxLabToolkit default"].set_index("comparison_id")
    for n, g in ds.groupby("n_calls_drawn"):
        f = full.loc[g.comparison_id.unique()]
        lines.append(f"  n={int(n):4d} comparisons {g.comparison_id.nunique():4d} mapped {g.n_mapped.mean():6.1f}  "
                     f"placement UniProt {g.correct_uniprot.mean():.3f} (all calls {f.correct_uniprot.mean():.3f})  "
                     f"self top10 {np.mean(g.self_rank_overlap.dropna() <= 10):.3f} "
                     f"(all {np.mean(f.self_rank_overlap.dropna() <= 10):.3f})  "
                     f"nearest known {g.nearest_known_frac.mean():.3f} (all {f.nearest_known_frac.mean():.3f})")
    txt = "\n".join(lines)
    print(txt)
    open(f"{out}/summary.txt", "w").write(txt + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--projects", nargs="*")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if not a.summary_only:
        setup()
        projects = a.projects or sorted(G["cmp"].PXD_ID.unique())
        with Pool(a.workers) as p:
            res = p.map(run_project, projects, chunksize=1)
        per = pd.DataFrame([r for x in res for r in x[0]])
        rk = pd.DataFrame([r for x in res for r in x[1]])
        per.to_csv(f"{OUT}/per_query.tsv", sep="\t", index=False)
        rk.to_csv(f"{OUT}/ranking.tsv", sep="\t", index=False)
    per = pd.read_csv(f"{OUT}/per_query.tsv", sep="\t")
    rk = pd.read_csv(f"{OUT}/ranking.tsv", sep="\t")
    summarise(per, rk, OUT)


if __name__ == "__main__":
    main()
