#!/usr/bin/env python3
"""WT1 (-KTS isoform) proximity data queried against the atlas as a held-out new bait (Fig. 6, WT1 row).

Only the atlas WT1 comparison is used (NegKTSwt_vs_Mock: induced WT1 -KTS vs Mock); variants are not analysed here.
 1 held-out map: the proximity map rebuilt exactly as proximity_map.py but without the WT1 comparison; components
   matched one-to-one to the published components (Hungarian assignment on the correlation of protein weights) so
   they carry the published neighbourhood names; agreement of protein assignments with the published map reported
 2 neighbourhood enrichment: WT1 calls (adj. P <= 0.05, logFC > 0.25, >= 3 tests) vs all proteins tested in the WT1
   comparison, by held-out neighbourhood (Fisher's exact test, BH). Only tested proteins with a held-out neighbourhood
   enter: on the held-out map (bound by >= 2 of the other 511 bait genes) and not in the low-specificity component
   (no compartment prediction). 2,253 tested / 340 called -> 2,099 / 323 on the map -> 2,040 / 314 (19 neighbourhoods).
 3 bait placement: the WT1 binding profile (scored as in the map) projected onto the held-out protein weights by
   non-negative least squares -> neighbourhood weights of the WT1 bait
 4 nearest baits: Otsuka-Ochiai overlap of called partners between WT1 and every other atlas bait gene
 5 known partners: WT1 interactors in BioGRID / IntAct / BioPlex / HuRI / CORUM (non-proximity evidence) among the
   tested proteins, and how many WT1 calls
 6 partner network: WT1 partners with fused score >= 0.95; edges = atlas co-binding (cosine of the two proteins'
   binding profiles over the held-out baits) >= EDGE, plus STRING v12 combined score >= 700 flagged; atlas
   specificity of each partner = number of other baits binding it
Output: Results/BaitInteractomes/integrated/wt1_query/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import gzip
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, f"{HERE}/../NetworkComparison")
import proximity_map as pm  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

OUT = f"{pm.IN}/wt1_query"
WT1_CID = "WT1|WT1Proximity|NegKTSwt_vs_Mock"
STR = f"{pm.B}/Datasets/PublishedNetwork/STRING_v12"
EDGE = 0.5


def main():
    os.makedirs(OUT, exist_ok=True)
    pub_w = pd.read_csv(f"{pm.OUT}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    pub_c = pd.read_csv(f"{pm.OUT}/nmf_components.tsv", sep="\t").set_index("component")
    pub_p = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")

    # 1 held-out map
    pm.DROP = pm.DROP | {"WT1Proximity"}
    m, nb, quant, nproj = pm.load_matrix()
    up, hpa, hcm = pm.load_annotations()
    preys = list(m.index)
    up_sets = {p: pm.coarse_set(up.cc_text.get(p)) for p in preys}
    W, H, share, assign, score = pm.fit(m, pm.K_DEFAULT)
    common = [p for p in preys if p in pub_w.index]
    a = W[[preys.index(p) for p in common]]
    b = pub_w.loc[common].values
    corr = np.corrcoef(a.T, b.T)[: a.shape[1], a.shape[1]:]
    r, c = linear_sum_assignment(-corr)
    match = dict(zip(r, c))                                  # held-out component -> published component (0-based)
    label = {k: pub_c.loc[match[k] + 1, "neighbourhood"] for k in range(pm.K_DEFAULT)}
    comp = {k: pub_c.loc[match[k] + 1, "compartment"] for k in range(pm.K_DEFAULT)}
    ho = pd.DataFrame(dict(protein=preys, component=[match[x] + 1 for x in assign],
                           neighbourhood=[label[x] for x in assign], compartment=[comp[x] for x in assign],
                           score=score)).set_index("protein")
    same = (ho.component.reindex(common) == pub_p.component.reindex(common)).mean()
    mcorr = np.mean([corr[i, j] for i, j in zip(r, c)])
    print(f"held-out map {m.shape}; component match mean r = {mcorr:.3f}; same component as published: {same:.3f}")

    # WT1 comparison
    L = pd.read_csv(f"{pm.IN}/long_results.tsv.gz", sep="\t",
                    usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit",
                             "Fused_Score"])
    w = L[(L.comparison_id == WT1_CID) & (L.prey != "WT1") & ~L.prey.isin(pm.BACKGROUND)].copy()
    w["called"] = (w.FinaladjP_FisherCorrected <= 0.05) & (w.max_logFC > 0.25) & (w.n_methods_hit >= MIN_METHODS)
    calls = w[w.called].copy()
    print(f"WT1 -KTS: {len(w)} tested, {len(calls)} called")

    # 2 neighbourhood enrichment
    t = w.join(ho[["neighbourhood", "compartment"]], on="prey").dropna(subset=["neighbourhood"])
    t = t[~t.compartment.str.startswith("No prediction")]
    rows = []
    for nbh, g in t.groupby("neighbourhood"):
        a11 = int(g.called.sum())
        a12 = int((~g.called).sum())
        a21 = int(t.called.sum()) - a11
        a22 = int((~t.called).sum()) - a12
        orr, p = fisher_exact([[a11, a12], [a21, a22]])
        rows.append(dict(neighbourhood=nbh, compartment=g.compartment.iloc[0], called=a11, tested=a11 + a12,
                         frac_called=a11 / max(1, int(t.called.sum())), frac_tested=(a11 + a12) / len(t),
                         odds_ratio=orr, P=p))
    enr = pd.DataFrame(rows)
    enr["FDR"] = multipletests(enr.P, method="fdr_bh")[1]
    enr["fold"] = enr.frac_called / enr.frac_tested
    enr = enr.sort_values("fold", ascending=False)

    # 3 bait placement (NNLS of the WT1 profile on held-out protein weights)
    q95 = calls.max_logFC.quantile(0.95)
    prof = pd.Series(0.0, index=preys)
    s = (calls.set_index("prey").max_logFC / q95).clip(0, 1)
    s = s[s.index.isin(prof.index)]
    prof[s.index] = s.values
    coef, _ = nnls(W, prof.values)
    place = pd.DataFrame(dict(neighbourhood=[label[k] for k in range(pm.K_DEFAULT)], weight=coef))
    place["share"] = place.weight / place.weight.sum()
    place = place.groupby("neighbourhood", as_index=False).share.sum().sort_values("share", ascending=False)

    # 4 nearest baits by partner overlap
    bnd = L[(L.FinaladjP_FisherCorrected <= 0.05) & (L.max_logFC > 0.25) & (L.n_methods_hit >= MIN_METHODS) & (L.prey != L.bait_gene)
            & ~L.prey.isin(pm.BACKGROUND) & (L.comparison_id != WT1_CID)
            & ~L.comparison_id.str.contains("PXD058982")]
    sets = bnd.groupby("bait_gene").prey.apply(set)
    W1 = set(calls.prey)
    near = pd.DataFrame(dict(bait=sets.index, shared=[len(x & W1) for x in sets],
                             n_partners=[len(x) for x in sets],
                             overlap=[len(x & W1) / np.sqrt(len(x) * len(W1)) for x in sets]))
    near = near.sort_values("overlap", ascending=False)
    fun = pd.read_csv(f"{pm.IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    near["function_class"] = near.bait.map(fun.function_class)

    # 5 known WT1 partners
    import annotate_binding_proteins as abp
    mp, ens = abp.symbol_mapper()
    ref = abp.load_references(mp, ens)
    wt1_id = mp("WT1")
    known = set()
    for (x, y), v in ref.items():
        if wt1_id in (x, y) and any(v.get(k) for k in ("BioGRID_nonPL", "IntAct_nonPL", "BioPlex_293T",
                                                         "BioPlex_HCT116", "HuRI", "CORUM")):
            known.add(y if x == wt1_id else x)
    w["known_partner"] = w.prey.map(mp).isin(known)
    kn = dict(known_total=len(known), known_tested=int(w.known_partner.sum()),
              known_called=int((w.known_partner & w.called).sum()),
              frac_called_known=float(w.loc[w.known_partner, "called"].mean()) if w.known_partner.any() else np.nan,
              frac_called_other=float(w.loc[~w.known_partner, "called"].mean()))
    print("known WT1 partners:", kn, sorted(w.prey[w.known_partner & w.called])[:40])

    # 6 partner network
    nbaits = bnd.groupby("prey").bait_gene.nunique()
    net = calls[calls.Fused_Score >= 0.95].copy()
    net = net[net.prey.isin(m.index)]
    net["n_other_baits"] = net.prey.map(nbaits).fillna(0).astype(int)
    net = net.join(ho[["neighbourhood", "compartment"]], on="prey")
    net["known_partner"] = net.prey.map(mp).isin(known)
    X = m.loc[net.prey].values
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    S = X @ X.T
    genes = list(net.prey)
    edges = [(genes[i], genes[j], S[i, j]) for i in range(len(genes)) for j in range(i + 1, len(genes))
             if S[i, j] >= EDGE]
    ed = pd.DataFrame(edges, columns=["a", "b", "cobinding"])
    # STRING
    info = pd.read_csv(f"{STR}/9606.protein.info.v12.0.txt.gz", sep="\t", usecols=[0, 1])
    info.columns = ["sid", "name"]
    s2g = dict(zip(info.sid, info.name))
    gset = set(genes) | {"WT1"}
    sl = []
    with gzip.open(f"{STR}/9606.protein.links.detailed.v12.0.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p1, p2, *rest = line.split()
            g1, g2 = s2g.get(p1), s2g.get(p2)
            if g1 in gset and g2 in gset and g1 < g2 and int(rest[-1]) >= 700:
                sl.append((g1, g2, int(rest[-1])))
    st = pd.DataFrame(sl, columns=["a", "b", "string"])
    ed = ed.merge(st, on=["a", "b"], how="outer")
    ed["cobinding"] = ed.cobinding.fillna(0)
    print(f"network: {len(net)} partners, {int((ed.cobinding >= EDGE).sum())} co-binding edges, "
          f"{int(ed.string.notna().sum())} STRING edges")

    # save
    pd.DataFrame(corr, index=[f"H{k + 1}" for k in range(corr.shape[0])],
                 columns=[f"C{k + 1}" for k in range(corr.shape[1])]).to_csv(f"{OUT}/component_match_corr.tsv", sep="\t")
    pd.DataFrame(dict(heldout=[k + 1 for k in r], published=[k + 1 for k in c],
                      r=[corr[i, j] for i, j in zip(r, c)], neighbourhood=[label[k] for k in r])).to_csv(
        f"{OUT}/component_match.tsv", sep="\t", index=False)
    pd.DataFrame(H.T, index=m.columns, columns=[label[k] for k in range(pm.K_DEFAULT)]).to_csv(
        f"{OUT}/heldout_bait_weights.tsv", sep="\t")
    pd.Series(coef, index=[label[k] for k in range(pm.K_DEFAULT)], name="WT1").to_csv(
        f"{OUT}/wt1_component_weights.tsv", sep="\t")
    pd.DataFrame(dict(protein=common, heldout=ho.component.reindex(common).values,
                      published=pub_p.component.reindex(common).values)).to_csv(
        f"{OUT}/assignment_agreement.tsv", sep="\t", index=False)
    ho.to_csv(f"{OUT}/heldout_map_assignments.tsv", sep="\t")
    enr.to_csv(f"{OUT}/neighbourhood_enrichment.tsv", sep="\t", index=False)
    place.to_csv(f"{OUT}/bait_placement.tsv", sep="\t", index=False)
    near.to_csv(f"{OUT}/nearest_baits.tsv", sep="\t", index=False)
    w.to_csv(f"{OUT}/wt1_comparison.tsv", sep="\t", index=False)
    net.to_csv(f"{OUT}/network_nodes.tsv", sep="\t", index=False)
    ed.to_csv(f"{OUT}/network_edges.tsv", sep="\t", index=False)
    with open(f"{OUT}/summary.txt", "w") as fh:
        for out in (sys.stdout, fh):
            print(f"held-out map {m.shape}; component match r = {mcorr:.3f}; same component {same:.3f}", file=out)
            print(f"WT1 -KTS: {len(w)} tested, {len(calls)} called; known partners {kn}", file=out)
            print(enr.round(4).to_string(index=False), file=out)
            print(place.head(6).round(3).to_string(index=False), file=out)
            print(near.head(15).round(3).to_string(index=False), file=out)


if __name__ == "__main__":
    main()
