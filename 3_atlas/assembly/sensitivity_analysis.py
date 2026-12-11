#!/usr/bin/env python3
"""Project reliability tiers and sensitivity of the headline results to low-reliability projects.

Tiers (PXD058982 counted as PXD013527, its raw-data duplicate):
  projects with the authors' hits in BioGRID (author_comparison_by_project.tsv): recall >= 0.6 -> 1,
    0.3-0.6 -> 2, < 0.3 -> 3
  other projects: odds ratio of published support (any resource; Human Cell Map not counted for its own
    source data) for binding vs tested-not-binding proteins in the project: >= 3 -> 1, 1.5-3 -> 2,
    < 1.5 -> 3; < MIN_PAIRS binding pairs -> 2 (not assessable)
  FORCE_TIER3: projects with a known data problem
Analyses, all projects vs Tier 1 only:
  A support enrichment of binding proteins (pooled and per-comparison Mantel-Haenszel odds ratios;
    any resource and independent of proximity labelling)
  B same bait: within-study (different condition) vs cross-study agreement (gene-level medians,
    paired Wilcoxon) from cell_condition_comparison/same_bait_pairs.tsv
  C reproducible core: bait-protein pairs found in >= 2 projects and their published support
  D compartment clustering of baits (Ward on IDF-weighted binding profiles, 15 clusters, as
    bait_heatmaps.py): cluster purity of bait localization; adjusted Rand index vs the all-project
    clustering on the shared baits
Output: Results/BaitInteractomes/integrated/sensitivity/ (project_tiers.tsv, sensitivity_summary.tsv)
Usage: python3 sensitivity_analysis.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.stats import fisher_exact, wilcoxon
from sklearn.metrics import adjusted_rand_score
from statsmodels.stats.contingency_tables import StratifiedTable

sys.path.insert(0, _CODE + "/3_atlas/network_comparison")
import annotate_binding_proteins as ab  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/sensitivity"
DUP = {"PXD058982": "PXD013527"}
FORCE_TIER3 = {"PXD052745": "deposited data lack most reported preys (recall 4%)"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_PAIRS, N_CLUSTERS = 20, 15


def odds(t):
    return fisher_exact(t)[0]


def enrichment(long, col):
    """pooled and Mantel-Haenszel (per comparison) odds ratio of support col for binding vs not."""
    b, y = long.bind, long[col]
    pooled = odds([[(b & y).sum(), (b & ~y).sum()], [(~b & y).sum(), (~b & ~y).sum()]])
    tabs = []
    for _, g in long.groupby("comparison_id"):
        bb, yy = g.bind, g[col]
        t = np.array([[(bb & yy).sum(), (bb & ~yy).sum()], [(~bb & yy).sum(), (~bb & ~yy).sum()]])
        if t[0].sum() and t[1].sum():
            tabs.append(t + 0.5)
    return pooled, StratifiedTable(tabs).oddsratio_pooled, b.sum()


def clusters(bind, comps):
    """gene-level representative comparison among comps -> Ward clusters on IDF-weighted profiles."""
    s = comps.assign(r=pd.to_numeric(comps.bait_rank, errors="coerce"))
    s = s.assign(top10=s.r <= 10).sort_values(["top10", "n_binding_proteins", "r"], ascending=[False, False, True])
    rep = s.drop_duplicates("bait_gene")
    b = bind[bind.comparison_id.isin(rep.comparison_id) & ~bind.prey.isin(BACKGROUND)]
    m = pd.crosstab(b.bait_gene, b.prey).clip(upper=1).astype(bool)
    m = m[m.sum(axis=1) >= 5]
    m = m.loc[:, m.any()]
    w = m.values * np.log(len(m) / m.sum().values)
    w = w / np.linalg.norm(w, axis=1, keepdims=True)
    return pd.Series(fcluster(linkage(w, "ward"), N_CLUSTERS, "maxclust"), index=m.index)


def purity(cl, loc):
    d = pd.DataFrame({"c": cl, "l": loc.reindex(cl.index)}).dropna()
    d = d[~d.l.isin(["Other/unclassified", "Not in UniProt"])]
    return d.groupby("c").l.apply(lambda x: x.value_counts().iloc[0]).sum() / len(d)


def main():
    os.makedirs(OUT, exist_ok=True)
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ["project"] = summ.PXD_ID.replace(DUP)
    summ = summ[summ.PXD_ID != "PXD058982"].set_index("comparison_id")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")

    # support for every tested pair
    m, ens = ab.symbol_mapper()
    ref = ab.load_references(m, ens)
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene)].copy()
    long["PXD"] = long.comparison_id.map(summ.PXD_ID)
    long["project"] = long.comparison_id.map(summ.project)
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    long["bait_hgnc"], long["prey_hgnc"] = long.bait_gene.map(m), long.prey.map(m)
    sup = ab.support_columns(long, ref)
    long["any"] = sup.n_sources > 0
    long["indep"] = sup.support_category.str.startswith(("1", "2"))

    # tiers
    auth = pd.read_csv(f"{IN}/author_comparison/author_comparison_by_project.tsv", sep="\t").set_index("PXD")
    rows = []
    for p, g in long.groupby("project"):
        nb = int(g.bind.sum())
        b, y = g.bind, g["any"]
        orr = odds([[(b & y).sum(), (b & ~y).sum()], [(~b & y).sum(), (~b & ~y).sum()]]) if nb else np.nan
        if p in FORCE_TIER3:
            tier, basis = 3, FORCE_TIER3[p]
        elif p in auth.index:
            r = auth.loc[p, "recall"]
            tier, basis = (1 if r >= 0.6 else 2 if r >= 0.3 else 3), f"recall vs authors {r:.2f}"
        elif nb < MIN_PAIRS:
            tier, basis = 2, f"not assessable ({nb} binding pairs)"
        elif not np.isfinite(orr):
            tier, basis = 2, "not assessable (no reference coverage, e.g. fusion bait)"
        else:
            tier, basis = (1 if orr >= 3 else 2 if orr >= 1.5 else 3), f"support odds ratio {orr:.1f}"
        rows.append(dict(project=p, tier=tier, basis=basis, n_bait_genes=summ[summ.project == p].bait_gene.nunique(),
                         n_comparisons=summ[summ.project == p].shape[0], n_binding_pairs=nb, support_odds_ratio=orr,
                         recall_vs_authors=auth.recall.get(p, np.nan)))
    tiers = pd.DataFrame(rows).sort_values(["tier", "n_bait_genes"], ascending=[True, False])
    tiers.to_csv(f"{OUT}/project_tiers.tsv", sep="\t", index=False)
    t1 = set(tiers.project[tiers.tier == 1])
    long["tier1"] = long.project.isin(t1)
    summ["tier1"] = summ.project.isin(t1)

    res = []

    def add(analysis, metric, all_v, t1_v, note=""):
        res.append(dict(analysis=analysis, metric=metric, all_projects=all_v, tier1_only=t1_v, note=note))

    add("tiers", "projects", len(tiers), len(t1))
    add("tiers", "bait genes", summ.bait_gene.nunique(), summ[summ.tier1].bait_gene.nunique())
    add("tiers", "comparisons", len(summ), int(summ.tier1.sum()))
    add("tiers", "binding pairs", int(long.bind.sum()), int(long[long.tier1].bind.sum()))

    # A support enrichment
    for col, lab in (("any", "any resource"), ("indep", "independent of PL")):
        pa, ma, _ = enrichment(long, col)
        pt, mt, _ = enrichment(long[long.tier1], col)
        add("A support enrichment", f"odds ratio, pooled ({lab})", pa, pt)
        add("A support enrichment", f"odds ratio, per comparison MH ({lab})", ma, mt)
        add("A support enrichment", f"binding pairs supported ({lab})", long.loc[long.bind, col].mean(),
            long.loc[long.bind & long.tier1, col].mean())

    # B within- vs cross-study agreement
    pr = pd.read_csv(f"{IN}/cell_condition_comparison/same_bait_pairs.tsv", sep="\t")
    pr = pr[(pr.bait_gene != "_markers") & ~pr.PXD_A.isin(DUP) & ~pr.PXD_B.isin(DUP)]

    def within_cross(x):
        w = x[x.category.str.startswith("same study")].groupby("bait_gene")[["logFC_spearman", "jaccard"]].median()
        c = x[x.category.str.startswith("different study")].groupby("bait_gene")[["logFC_spearman", "jaccard"]].median()
        both = w.join(c, lsuffix="_w", rsuffix="_c", how="inner").dropna()
        p = wilcoxon(both.logFC_spearman_w, both.logFC_spearman_c).pvalue if len(both) >= 5 else np.nan
        return w.logFC_spearman.median(), c.logFC_spearman.median(), len(both), p
    wa = within_cross(pr)
    wt = within_cross(pr[pr.PXD_A.isin(t1) & pr.PXD_B.isin(t1)])
    for i, lab in enumerate(["median rho within study", "median rho across studies", "genes with both", "paired Wilcoxon P"]):
        add("B reproducibility", lab, wa[i], wt[i])

    # C reproducible core
    bind = long[long.bind]

    def core(x):
        g = x.groupby(["bait_gene", "prey"]).agg(n=("project", "nunique"), any=("any", "max"), indep=("indep", "max"))
        c = g[g.n >= 2]
        return len(c), c.index.get_level_values(0).nunique(), c["any"].mean(), c.indep.mean(), g["any"].mean()
    ca, ct = core(bind), core(bind[bind.tier1])
    for i, lab in enumerate(["pairs in >= 2 projects", "bait genes", "core pairs supported (any)",
                             "core pairs supported (independent)", "all pairs supported (any)"]):
        add("C reproducible core", lab, ca[i], ct[i])

    # D compartment clustering
    bb = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t")
    sa = summ.reset_index()
    cla = clusters(bb, sa)
    clt = clusters(bb, sa[sa.tier1])
    shared = cla.index.intersection(clt.index)
    add("D compartment clustering", "baits clustered", len(cla), len(clt))
    add("D compartment clustering", "localization purity of clusters", purity(cla, ann.location_class),
        purity(clt, ann.location_class))
    add("D compartment clustering", "adjusted Rand index vs all-project clustering", 1.0,
        adjusted_rand_score(cla[shared], clt[shared]), f"{len(shared)} shared baits")
    rng = np.random.default_rng(0)
    null = [purity(pd.Series(rng.permutation(clt.values), index=clt.index), ann.location_class) for _ in range(200)]
    add("D compartment clustering", "purity expected by chance (Tier 1, permutation mean)", np.nan, float(np.mean(null)))

    out = pd.DataFrame(res)
    out.to_csv(f"{OUT}/sensitivity_summary.tsv", sep="\t", index=False)
    print(tiers.tier.value_counts().sort_index().to_dict(), "projects per tier")
    print(tiers[tiers.tier > 1][["project", "tier", "basis", "n_bait_genes", "n_binding_pairs"]].to_string(index=False))
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
