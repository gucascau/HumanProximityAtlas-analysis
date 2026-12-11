#!/usr/bin/env python3
"""Temporal hold-out: does a proximity map built only from older data predict later, independent experiments?

Split by public release (ProteomeXchange announce date, project_dates.tsv from fetch in this folder):
  training  = projects public before CUTOFF (2023-01-01); the map is rebuilt from these alone with the exact
              construction of proximity_map.py (same binding rule, scaling, NMF k = 20, compartment naming,
              80%-bait bootstrap reproducibility, confidence tiers);
  test      = projects public on/after CUTOFF + our new WT1 data (never public). PXD036769 (no date record) and
              PXD058982 (excluded from the atlas) are used for neither.
Tests (binding in a test comparison: adj. P <= 0.05 and logFC > 0.25; bait and background carboxylases excluded)
  1 Co-labelling by compartment-matched baits. For each test comparison whose bait has a UniProt location, every
    quantified protein with a training-map prediction is 'matched' if its predicted compartment is among the bait's
    UniProt compartments. Mantel-Haenszel odds ratio (strata = comparisons) of being bound when matched vs not;
    95% CI by bootstrap over comparisons. Subsets: all predictions; High/Medium; 'new' predictions (predicted
    compartment not in the protein's UniProt location, or no UniProt location, and not supported by HCM), split into
    gap-filling (no UniProt location) and contradicting UniProt; and test comparisons whose bait was never
    profiled in the training data (new baits).
  2 Placing new baits. For test comparisons of new baits, the bait's compartment is predicted as the most common
    predicted compartment among its bound proteins (High/Medium predictions); accuracy vs the bait's UniProt and HPA
    locations; baseline = predictions permuted across comparisons.
  3 Neighbourhood coherence. Pairs of proteins bound in the same test comparison share a training-map component vs
    random pairs of proteins quantified in that comparison.
Output: Results/BaitInteractomes/integrated/temporal_holdout/  (holdout_predictions.tsv, test1_colabelling.tsv,
        test2_bait_placement.tsv, test3_coherence.tsv, per_comparison.tsv, summary.txt)
Usage: python3 temporal_holdout.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

CUTOFF = "2023-01-01"
N_BOOT_MAP, N_BOOT_CI, SEED = 10, 500, 11
OUT = f"{pm.IN}/temporal_holdout"


def split():
    d = pd.read_csv(f"{OUT}/project_dates.tsv", sep="\t")
    s = pd.read_csv(f"{pm.IN}/tables/bait_binding_summary.tsv", sep="\t",
                    usecols=["comparison_id", "PXD_ID", "bait_gene"])
    s = s[~s.PXD_ID.isin({"PXD058982", "PXD036769"})].merge(d[["dataset", "announce_date"]], left_on="PXD_ID",
                                                            right_on="dataset", how="left")
    s["set"] = np.where(s.PXD_ID.eq("WT1Proximity") | (s.announce_date >= CUTOFF), "test", "train")
    return s


def build_training_map(test_projects):
    pm.DROP = pm.DROP | set(test_projects) | {"PXD036769"}
    m, nb, quant, nproj = pm.load_matrix()
    up, hpa, hcm = pm.load_annotations()
    preys = list(m.index)
    up_sets = {p: pm.coarse_set(up.cc_text.get(p)) for p in preys}
    W, H, share, assign, score = pm.fit(m, pm.K_DEFAULT)
    names = pm.component_compartment(assign, up_sets, preys)
    pred = np.array([names.get(a) for a in assign], dtype=object)
    rng = np.random.default_rng(7)
    same = np.zeros(len(preys))
    for bi in range(N_BOOT_MAP):
        cols = rng.choice(m.shape[1], int(0.8 * m.shape[1]), replace=False)
        mb = m.iloc[:, cols]
        keep = (mb.values > 0).sum(axis=1) > 0
        mb = mb[keep].div(mb[keep].max(axis=1), axis=0)
        ab = pm.fit(mb, pm.K_DEFAULT, seed=100 + bi)[3]
        nn = pm.component_compartment(ab, up_sets, list(mb.index))
        pb = np.array([None] * len(preys), dtype=object)
        pb[np.where(keep)[0]] = [nn.get(a) for a in ab]
        same += pb == pred
    repro = same / N_BOOT_MAP
    comp_repro = pd.Series(repro).groupby(assign).median()
    lowspec = set(comp_repro.index[comp_repro < pm.MIN_REPRO])
    pred[np.isin(assign, list(lowspec))] = None
    df = pd.DataFrame(dict(protein=preys, component=assign + 1, predicted_compartment=pred, score=score,
                           reproducibility=repro, n_baits_binding=nb.reindex(preys).values,
                           n_projects_binding=nproj.reindex(preys).values))
    df["confidence"] = np.select([df.predicted_compartment.isna(),
                                  (df.score >= 0.5) & (df.n_baits_binding >= 3) & (df.n_projects_binding >= 2)
                                  & (df.reproducibility >= 0.8),
                                  (df.score >= 0.3) & (df.n_projects_binding >= 2) & (df.reproducibility >= 0.6)],
                                 ["Not assigned", "High", "Medium"], "Low")
    hcm_sets = {p: pm.coarse_set(hcm["MMF localization"].get(p)) for p in preys}
    df["uniprot_coarse"] = [";".join(sorted(up_sets[p])) for p in preys]
    df["supported_uniprot"] = [bool(c) and c in up_sets[p] for c, p in zip(pred, preys)]
    df["supported_HCM"] = [bool(c) and c in hcm_sets[p] for c, p in zip(pred, preys)]
    df["new_prediction"] = df.predicted_compartment.notna() & ~df.supported_uniprot & ~df.supported_HCM
    df["no_uniprot_location"] = [not up_sets[p] for p in preys]
    print(f"training map: {m.shape[0]} proteins x {m.shape[1]} baits; low-specificity components "
          f"{sorted(c + 1 for c in lowspec)}; {df.confidence.value_counts().to_dict()}", flush=True)
    return df, up, hpa, m.columns


def mh_or(tabs):
    """Mantel-Haenszel OR over strata; tabs = array (n, 4) of a=match&bound, b=match&unbound, c=nomatch&bound,
    d=nomatch&unbound."""
    a, b, c, d = tabs.T.astype(float)
    n = a + b + c + d
    num, den = np.sum(a * d / n), np.sum(b * c / n)
    return num / den if den > 0 else np.nan


def main():
    os.makedirs(OUT, exist_ok=True)
    s = split()
    test = s[s.set == "test"]
    print(f"cutoff {CUTOFF}: train {int((s.set == 'train').sum())} comparisons / {s[s.set == 'train'].PXD_ID.nunique()}"
          f" projects; test {len(test)} / {test.PXD_ID.nunique()}", flush=True)
    mp, up, hpa, train_baits = build_training_map(test.PXD_ID.unique())
    mp.to_csv(f"{OUT}/holdout_predictions.tsv", sep="\t", index=False)
    pred = mp.set_index("protein")

    long = pd.read_csv(f"{pm.IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(test.comparison_id) & (long.prey != long.bait_gene)
                & ~long.prey.isin(pm.BACKGROUND)].copy()
    long["bound"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    long = long.join(pred[["predicted_compartment", "confidence", "new_prediction", "no_uniprot_location", "component"]],
                     on="prey")
    long = long[long.predicted_compartment.notna()]
    bait_up = {g: pm.coarse_set(up.cc_text.get(g)) for g in long.bait_gene.unique()}
    bait_hpa = {g: pm.coarse_set(hpa.text.get(g)) for g in long.bait_gene.unique()}
    long["match"] = [p in bait_up[g] for p, g in zip(long.predicted_compartment, long.bait_gene)]
    long = long[long.bait_gene.map(lambda g: bool(bait_up[g]))]
    new_bait = set(test.bait_gene) - set(train_baits)
    long["new_bait"] = long.bait_gene.isin(new_bait)

    # test 1
    rng = np.random.default_rng(SEED)
    rows, per = [], []
    subsets = [("all predictions", np.ones(len(long), bool)),
               ("High/Medium predictions", long.confidence.isin(["High", "Medium"]).values),
               ("new predictions (not in UniProt or HCM)", long.new_prediction.values),
               ("new predictions, High/Medium", (long.new_prediction & long.confidence.isin(["High", "Medium"])).values),
               ("new: no UniProt location, High/Medium",
                (long.new_prediction & long.no_uniprot_location & long.confidence.isin(["High", "Medium"])).values),
               ("new: contradicts UniProt, High/Medium",
                (long.new_prediction & ~long.no_uniprot_location & long.confidence.isin(["High", "Medium"])).values),
               ("supported (UniProt or HCM), High/Medium",
                (~long.new_prediction & long.confidence.isin(["High", "Medium"])).values),
               ("new baits only", long.new_bait.values),
               ("new baits, new predictions", (long.new_bait & long.new_prediction).values)]
    for name, mask in subsets:
        d = long[mask]
        mb, nmb = d.match & d.bound, d.match & ~d.bound
        t = pd.DataFrame({"a": mb.groupby(d.comparison_id).sum(), "b": nmb.groupby(d.comparison_id).sum(),
                          "c": (~d.match & d.bound).groupby(d.comparison_id).sum(),
                          "d": (~d.match & ~d.bound).groupby(d.comparison_id).sum()})
        t = t[(t.a + t.b > 0) & (t.c + t.d > 0) & (t.a + t.c > 0)]
        tabs = t.values
        orv = mh_or(tabs)
        boots = [mh_or(tabs[rng.integers(0, len(tabs), len(tabs))]) for _ in range(N_BOOT_CI)]
        pm_ = t.a / (t.a + t.b)
        pn_ = t.c / (t.c + t.d)
        rows.append(dict(subset=name, n_comparisons=len(t), n_proteins=int(t.values.sum()),
                         bound_if_matched=t.a.sum() / (t.a.sum() + t.b.sum()),
                         bound_if_not_matched=t.c.sum() / (t.c.sum() + t.d.sum()),
                         MH_odds_ratio=orv, OR_lo=np.nanpercentile(boots, 2.5), OR_hi=np.nanpercentile(boots, 97.5),
                         frac_comparisons_enriched=float(np.mean(pm_ > pn_))))
        if name == "all predictions":
            per = t.assign(bound_if_matched=pm_, bound_if_not_matched=pn_)
    t1 = pd.DataFrame(rows)
    t1.to_csv(f"{OUT}/test1_colabelling.tsv", sep="\t", index=False)
    per.to_csv(f"{OUT}/per_comparison.tsv", sep="\t")

    # test 2: place new baits
    hm = long[long.bound & long.confidence.isin(["High", "Medium"]) & long.new_bait]
    top = hm.groupby("comparison_id").predicted_compartment.agg(lambda x: x.value_counts().index[0])
    bait = hm.groupby("comparison_id").bait_gene.first()
    t2rows = []
    for src, sets in (("UniProt", bait_up), ("HPA imaging", bait_hpa)):
        ok = [c for c in top.index if sets.get(bait[c])]
        hit = np.array([top[c] in sets[bait[c]] for c in ok])
        labs = top[ok].values
        perm = [np.mean([lab in sets[bait[c]] for lab, c in zip(rng.permutation(labs), ok)]) for _ in range(500)]
        t2rows.append(dict(reference=src, n_comparisons=len(ok), n_baits=bait[ok].nunique(), accuracy=hit.mean(),
                           permuted_baseline=float(np.mean(perm)), perm_hi=float(np.percentile(perm, 97.5)),
                           P_perm=float((np.sum(np.array(perm) >= hit.mean()) + 1) / (len(perm) + 1))))
    t2 = pd.DataFrame(t2rows)
    t2.to_csv(f"{OUT}/test2_bait_placement.tsv", sep="\t", index=False)
    pd.DataFrame(dict(bait=bait[top.index], predicted=top, uniprot=[";".join(sorted(bait_up[bait[c]])) for c in top.index],
                      hpa=[";".join(sorted(bait_hpa[bait[c]])) for c in top.index])).to_csv(
        f"{OUT}/test2_bait_placement_detail.tsv", sep="\t")

    # test 3: coherence of co-bound proteins
    t3rows = []
    for cid, d in long.groupby("comparison_id"):
        comp = d.component.values
        b = d.bound.values
        if b.sum() < 5:
            continue
        cb = pd.Series(comp[b]).value_counts().values
        nb_ = b.sum()
        same_bound = (cb * (cb - 1)).sum() / (nb_ * (nb_ - 1))
        ca = pd.Series(comp).value_counts().values
        na = len(comp)
        same_all = (ca * (ca - 1)).sum() / (na * (na - 1))
        t3rows.append(dict(comparison_id=cid, n_bound=int(nb_), same_component_bound=same_bound,
                           same_component_quantified=same_all, new_bait=d.new_bait.iloc[0]))
    t3 = pd.DataFrame(t3rows)
    t3.to_csv(f"{OUT}/test3_coherence.tsv", sep="\t", index=False)

    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            print(f"Temporal hold-out (cutoff {CUTOFF}); training map from {int((s.set == 'train').sum())} comparisons; "
                  f"test {len(test)} comparisons from {test.PXD_ID.nunique()} projects "
                  f"({len(new_bait)} baits never profiled before the cutoff)", file=out)
            print("\nTest 1  co-labelling by compartment-matched baits", file=out)
            print(t1.round(3).to_string(index=False), file=out)
            print("\nTest 2  placing new baits", file=out)
            print(t2.round(3).to_string(index=False), file=out)
            print("\nTest 3  co-bound proteins sharing a training-map component (median over comparisons)", file=out)
            for nm, d in (("all", t3), ("new baits", t3[t3.new_bait])):
                print(f"  {nm}: n={len(d)}  bound {d.same_component_bound.median():.3f} vs quantified "
                      f"{d.same_component_quantified.median():.3f}  (ratio "
                      f"{(d.same_component_bound / d.same_component_quantified).median():.2f}; "
                      f"{(d.same_component_bound > d.same_component_quantified).mean():.0%} of comparisons higher)",
                      file=out)


if __name__ == "__main__":
    main()
