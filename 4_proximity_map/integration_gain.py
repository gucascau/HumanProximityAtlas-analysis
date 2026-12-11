#!/usr/bin/env python3
"""What does integrating many studies give that no single study can? Three tests on the proximity map.

A  Beyond the Human Cell Map: High/Medium-confidence proteins not in the Human Cell Map (HCM v1), and whether their
   assignments are as accurate (agreement with UniProt, cross-fitted, and HPA imaging) as for proteins in the HCM.
   Also the map rebuilt without the HCM projects (PXD015530/31): agreement with the HCM, i.e. other labs alone
   reproduce it.
B  Proteins that need integration: for each assigned protein, the most binding baits contributed by any single
   project. The map needs >= 2 binding baits per protein, so a protein whose binding baits all come from different
   projects (max per project = 1) could not have been placed by any single study. Counted, with their accuracy.
C  Neighbourhood-level reproducibility across studies: each comparison's binding profile (scored as in
   proximity_map.py) is projected onto the NMF protein weights (non-negative least squares) and assigned its top
   neighbourhood (low-specificity components, as flagged in nmf_components.tsv, excluded). For the same bait gene in different projects:
   how often the neighbourhood agrees, vs pairs of different baits in different projects (baseline), compared with
   how much their binding partners overlap (Jaccard).
Output: Results/BaitInteractomes/integrated/proximity_map/integration_gain/*.tsv (incl. cross_study_random_pairs.tsv,
        the different-bait baseline of C) + printed summary
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import itertools
import os

import numpy as np
import pandas as pd
from scipy.optimize import nnls

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
PM = f"{IN}/proximity_map"
OUT = f"{PM}/integration_gain"
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
HM = {"High", "Medium"}


def agree(df):
    out = {}
    for c in ("agrees_uniprot", "agrees_HPA", "agrees_HPA_enhanced_supported", "agrees_HCM"):
        v = df[c].dropna()
        v = v[v.astype(str).isin(["True", "False"])].astype(str) == "True"
        out[c] = (round(v.mean(), 3), int(len(v)))
    return out


def binding():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(DROP)]
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.comparison_id) & (long.prey != long.bait_gene)
                & ~long.prey.isin(BACKGROUND)]
    b = long[(long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)].copy()
    q95 = b.groupby("comparison_id").max_logFC.quantile(0.95)
    b["s"] = (b.max_logFC / b.comparison_id.map(q95)).clip(0, 1)
    b["PXD"] = b.comparison_id.str.split("|").str[1]
    return b


def main():
    os.makedirs(OUT, exist_ok=True)
    pred = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t")
    hm = pred[pred.confidence.isin(HM)]
    lines = []

    # ---- A
    inh = hm.in_HumanCellMap.astype(str) == "True"
    a = dict(in_HCM=agree(hm[inh]), not_in_HCM=agree(hm[~inh]))
    lines.append(f"A. High/Medium assigned: {len(hm)}; not in HCM: {(~inh).sum()} "
                 f"(of which no UniProt location: {(hm[~inh].no_UniProt_location.astype(str) == 'True').sum()}, "
                 f"poorly characterised: {(hm[~inh].poorly_characterised.astype(str) == 'True').sum()})")
    for k, v in a.items():
        lines.append(f"   {k}: " + ", ".join(f"{c} {x[0]} (n={x[1]})" for c, x in v.items()))
    wo = pd.read_csv(f"{PM}/sensitivity_without_HCM_projects/protein_localization_predictions.tsv", sep="\t")
    for conf in (["High"], ["High", "Medium"]):
        w = wo[wo.confidence.isin(conf)]
        lines.append(f"   map without HCM projects, {'+'.join(conf)} (n={len(w)}): agreement with HCM "
                     f"{agree(w)['agrees_HCM']}, with UniProt {agree(w)['agrees_uniprot']}")

    # ---- B
    b = binding()
    assigned = set(pred[pred.confidence.isin(["High", "Medium", "Low"])].protein)
    per = b[b.prey.isin(assigned)].groupby(["prey", "PXD"]).bait_gene.nunique().reset_index()
    g = per.groupby("prey").agg(n_projects=("PXD", "nunique"), max_baits_one_project=("bait_gene", "max"),
                                total=("bait_gene", "sum"))
    g["needs_integration"] = g.max_baits_one_project < 2
    g = g.join(pred.set_index("protein")[["confidence", "predicted_compartment", "agrees_uniprot", "agrees_HPA",
                                          "agrees_HPA_enhanced_supported", "agrees_HCM", "in_HumanCellMap",
                                          "poorly_characterised", "no_UniProt_location"]])
    g.to_csv(f"{OUT}/proteins_needing_integration.tsv", sep="\t")
    ni = g[g.needs_integration]
    nihm = ni[ni.confidence.isin(HM)]
    lines.append(f"\nB. Assigned proteins: {len(g)}; placed only by combining projects (no single project has >= 2 "
                 f"binding baits): {len(ni)} ({len(ni) / len(g):.0%}); High/Medium among them: {len(nihm)}")
    lines.append(f"   of the High/Medium ones: not in HCM {(nihm.in_HumanCellMap.astype(str) != 'True').sum()}, "
                 f"poorly characterised {(nihm.poorly_characterised.astype(str) == 'True').sum()}, "
                 f"no UniProt location {(nihm.no_UniProt_location.astype(str) == 'True').sum()}")
    lines.append("   accuracy, needs integration (High/Medium): " +
                 ", ".join(f"{c} {x[0]} (n={x[1]})" for c, x in agree(nihm.reset_index()).items()))
    other = g[~g.needs_integration & g.confidence.isin(HM)]
    lines.append("   accuracy, single-study-placeable (High/Medium): " +
                 ", ".join(f"{c} {x[0]} (n={x[1]})" for c, x in agree(other.reset_index()).items()))
    lines.append("   by compartment (needs integration, High/Medium): " +
                 nihm.predicted_compartment.value_counts().head(8).to_dict().__repr__())

    # ---- C
    W = pd.read_csv(f"{PM}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    cinfo = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t")
    LOWSPEC = set(cinfo.component[cinfo.compartment == "No prediction (low specificity)"])   # set by proximity_map.py
    comps = [c for c in W.columns if int(c[1:]) not in LOWSPEC]
    W = W[comps]
    names = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t").set_index("component").neighbourhood
    rows, sets = [], {}
    for cid, d in b.groupby("comparison_id"):
        v = d.set_index("prey").s.groupby(level=0).max().reindex(W.index).fillna(0).values
        sets[cid] = set(d.prey)
        if v.sum() == 0:
            continue
        coef, _ = nnls(W.values, v)
        if coef.sum() == 0:
            continue
        k = int(np.argmax(coef))
        rows.append(dict(comparison_id=cid, bait_gene=d.bait_gene.iloc[0], PXD=d.PXD.iloc[0],
                         component=int(comps[k][1:]), neighbourhood=names.get(int(comps[k][1:]), comps[k]),
                         share=coef[k] / coef.sum()))
    nb = pd.DataFrame(rows)
    nb.to_csv(f"{OUT}/comparison_neighbourhoods.tsv", sep="\t", index=False)
    same, rnd = [], []
    for bait, x in nb.groupby("bait_gene"):
        for p, q in itertools.combinations(x.itertuples(), 2):
            if p.PXD != q.PXD:
                s1, s2 = sets[p.comparison_id], sets[q.comparison_id]
                same.append(dict(bait_gene=bait, same_neighbourhood=p.component == q.component,
                                 jaccard=len(s1 & s2) / len(s1 | s2)))
    rng = np.random.default_rng(1)
    arr = nb.to_records()
    while len(rnd) < 20000:
        i, j = rng.integers(len(arr), size=2)
        if arr[i].PXD != arr[j].PXD and arr[i].bait_gene != arr[j].bait_gene:
            s1, s2 = sets[arr[i].comparison_id], sets[arr[j].comparison_id]
            rnd.append(dict(same_neighbourhood=arr[i].component == arr[j].component,
                            jaccard=len(s1 & s2) / len(s1 | s2)))
    same, rnd = pd.DataFrame(same), pd.DataFrame(rnd)
    same.to_csv(f"{OUT}/cross_study_same_bait.tsv", sep="\t", index=False)
    rnd.to_csv(f"{OUT}/cross_study_random_pairs.tsv", sep="\t", index=False)   # baseline: different baits, projects
    per_bait = same.groupby("bait_gene")[["same_neighbourhood", "jaccard"]].mean()
    lines.append(f"\nC. Same bait gene, different projects: {len(same)} pairs, {same.bait_gene.nunique()} baits")
    lines.append(f"   same neighbourhood: {same.same_neighbourhood.mean():.0%} of pairs, "
                 f"{per_bait.same_neighbourhood.mean():.0%} per bait (baseline, different baits: "
                 f"{rnd.same_neighbourhood.mean():.0%})")
    lines.append(f"   partner overlap (Jaccard of binding sets): median {same.jaccard.median():.2f} "
                 f"(baseline {rnd.jaccard.median():.2f})")
    lines.append(f"   pairs with Jaccard < 0.2 that still agree on neighbourhood: "
                 f"{same[same.jaccard < 0.2].same_neighbourhood.mean():.0%} (n={(same.jaccard < 0.2).sum()})")
    txt = "\n".join(lines)
    open(f"{OUT}/summary.txt", "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
