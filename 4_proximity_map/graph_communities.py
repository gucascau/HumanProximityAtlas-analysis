#!/usr/bin/env python
"""Graph-based communities of the proximity map, as a robustness check of the NMF neighbourhoods.

The Human Cell Map, OpenCell and the organelle-IP map (Hein et al. 2025) define neighbourhoods by community detection
on a protein similarity graph. Here the same idea is applied to the atlas matrix used for NMF (7,023 proteins x 512
bait genes, proximity_map.load_matrix):
  graph      k-nearest-neighbour graph on the cosine similarity of bait profiles (k = 15; sensitivity k = 10, 25),
             symmetrised (an edge if either protein is among the other's k nearest), weight = cosine
  clustering Louvain modularity optimisation (networkx 3.2), resolution chosen to give about 20 communities of >= 10
             proteins (the NMF k); 10 seeds
  naming     each community gets the coarse compartment most enriched among its UniProt-annotated proteins
             (proximity_map.component_compartment, as for NMF components); cross-fitted in 5 folds for UniProt scoring
  scoring    on the proteins NMF assigns (6,790), agreement with UniProt (cross-fitted), HPA imaging (all grades) and
             OpenCell (all grades), each with a permuted baseline; paired bootstrap of the difference to NMF
  concordance adjusted Rand index / adjusted mutual information to the 20 NMF components; same-compartment fraction
  bridging   participation coefficient (Guimera & Amaral 2005) of each protein's edge weight across communities; AUROC
             for multi-compartment proteins (UniProt; HPA) against single-compartment proteins, compared with the NMF
             mixed-membership signal (1 - map score)

Outputs: Results/BaitInteractomes/integrated/graph_communities/
  resolution_sweep.tsv, seeds_k.tsv, agreement.tsv, contingency.tsv, per_protein.tsv, bridging.tsv,
  disagreement_by_tier.tsv, summary.txt
Usage: python3 -I graph_communities.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import networkx as nx
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score, roc_auc_score
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402
import opencell_validation as ocv  # noqa: E402

OUT = f"{pm.IN}/graph_communities"
K_MAIN = 15
TARGET = 20
MIN_SIZE = 10
SEEDS = range(10)
NPERM = 200
NBOOT = 500
RNG = np.random.default_rng(11)


def knn_graph(X, k):
    nn = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(X)
    dist, idx = nn.kneighbors(X)
    G = nx.Graph()
    G.add_nodes_from(range(len(X)))
    for i in range(len(X)):
        for d, j in zip(dist[i, 1:], idx[i, 1:]):
            w = max(1.0 - d, 1e-6)
            if G.has_edge(i, j):
                G[i][j]["weight"] = max(G[i][j]["weight"], w)
            else:
                G.add_edge(i, j, weight=w)
    return G


def louvain(G, res, seed):
    comms = nx.community.louvain_communities(G, weight="weight", resolution=res, seed=seed)
    lab = np.empty(G.number_of_nodes(), dtype=int)
    for c, nodes in enumerate(sorted(comms, key=len, reverse=True)):
        lab[list(nodes)] = c
    mod = nx.community.modularity(G, comms, weight="weight")
    return lab, mod


def n_big(lab):
    return int((np.bincount(lab) >= MIN_SIZE).sum())


def tune(G, seed=0):
    """resolution giving ~TARGET communities of >= MIN_SIZE proteins (bisection on a log scale)."""
    lo, hi = 0.05, 20.0
    best = None
    for _ in range(25):
        res = np.sqrt(lo * hi)
        lab, mod = louvain(G, res, seed)
        nb = n_big(lab)
        if best is None or abs(nb - TARGET) < abs(best[1] - TARGET):
            best = (res, nb)
        if nb == TARGET:
            return res
        lo, hi = (res, hi) if nb < TARGET else (lo, res)
    return best[0]


def agree(pred, sets):
    ok = [(a, s) for a, s in zip(pred, sets) if a and s]
    if not ok:
        return np.nan, np.nan, 0
    a = np.array([x for x, _ in ok], dtype=object)
    obs = np.mean([x in s for x, s in ok])
    perm = np.mean([np.mean([x in s for x, (_, s) in zip(RNG.permutation(a), ok)]) for _ in range(NPERM)])
    return obs, perm, len(ok)


def paired_boot(h1, h2):
    h1, h2 = np.asarray(h1, float), np.asarray(h2, float)
    n = len(h1)
    d = [h1[i].mean() - h2[i].mean() for i in (RNG.integers(0, n, n) for _ in range(NBOOT))]
    return h1.mean() - h2.mean(), np.percentile(d, 2.5), np.percentile(d, 97.5)


def participation(G, lab):
    P = np.zeros(G.number_of_nodes())
    for i in G.nodes:
        w = {}
        tot = 0.0
        for j, e in G[i].items():
            w[lab[j]] = w.get(lab[j], 0.0) + e["weight"]
            tot += e["weight"]
        P[i] = 1.0 - sum((v / tot) ** 2 for v in w.values()) if tot > 0 else 0.0
    return P


def main():
    os.makedirs(OUT, exist_ok=True)
    m, nb, quant, nproj = pm.load_matrix()
    preys = list(m.index)
    X = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)

    p = pd.read_csv(f"{pm.IN}/proximity_map/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    p = p.reindex(preys)
    nmf_comp = p.component.values
    assigned = p.confidence.isin(["High", "Medium", "Low"]).values
    up_sets = {g: (set(s.split(";")) if isinstance(s, str) and s else set()) for g, s in p.uniprot_coarse.items()}
    hpa_sets = {g: pm.coarse_set(t) for g, t in p.HPA_location.items()}
    oc = pd.read_excel(f"{ocv.EXT}/Table_SX_annotation_including_imaging.xlsx", sheet_name="annotations_with_imaging")
    oc = oc.drop_duplicates("target_name").set_index("target_name")
    oc_sets = {g: ocv.oc_sets(r, (3, 2, 1)) for g, r in oc.iterrows()}
    oc_sets = {g: oc_sets.get(g, set()) for g in preys}

    # ---- resolution sweep at k = 15
    G = knn_graph(X, K_MAIN)
    rows = []
    for res in np.round(np.geomspace(0.1, 10, 25), 3):
        lab, mod = louvain(G, res, 0)
        rows.append(dict(k=K_MAIN, resolution=res, communities=int(lab.max() + 1), communities_ge10=n_big(lab),
                         modularity=mod, ARI_vs_NMF=adjusted_rand_score(nmf_comp, lab),
                         AMI_vs_NMF=adjusted_mutual_info_score(nmf_comp, lab)))
    sweep = pd.DataFrame(rows)
    res_main = tune(G)
    lab, mod = louvain(G, res_main, 0)
    sweep.to_csv(f"{OUT}/resolution_sweep.tsv", sep="\t", index=False)

    # ---- compartments: full fit (HPA / OpenCell) and cross-fitted (UniProt), as for NMF
    names = pm.component_compartment(lab, up_sets, preys)
    lv_full = np.array([names.get(c) for c in lab], dtype=object)
    lv_cf = pm.cross_fitted_uniprot(lab, up_sets, preys)
    nmf_full = np.where(assigned, p.predicted_compartment.values, None)
    nmf_cf = pm.cross_fitted_uniprot(nmf_comp, up_sets, preys)
    nmf_cf = np.where(assigned, nmf_cf, None)

    # ---- agreement on the NMF-assigned proteins (Louvain has no reject option)
    ev = np.where(assigned)[0]
    out = []
    tiers = p.confidence.values
    for tier in ("all", "High", "Medium", "Low"):
        evt = ev if tier == "all" else ev[tiers[ev] == tier]
        for ref, sets, (pn, pl) in (("UniProt (cross-fitted)", up_sets, (nmf_cf, lv_cf)),
                                    ("HPA imaging", hpa_sets, (nmf_full, lv_full)),
                                    ("OpenCell imaging", oc_sets, (nmf_full, lv_full))):
            s = [sets[preys[i]] for i in evt]
            keep = [j for j, i in enumerate(evt) if s[j] and pn[i] and pl[i]]
            hn = [pn[evt[j]] in s[j] for j in keep]
            hl = [pl[evt[j]] in s[j] for j in keep]
            on, bn, n = agree([pn[evt[j]] for j in keep], [s[j] for j in keep])
            ol, bl, _ = agree([pl[evt[j]] for j in keep], [s[j] for j in keep])
            d, lo, hi = paired_boot(hl, hn)
            out.append(dict(tier=tier, reference=ref, n=n, NMF=on, NMF_baseline=bn, Louvain=ol,
                            Louvain_baseline=bl, diff_Louvain_minus_NMF=d, ci_lo=lo, ci_hi=hi))
    agr = pd.DataFrame(out)
    agr.to_csv(f"{OUT}/agreement.tsv", sep="\t", index=False)

    # ---- concordance
    same = np.array([a == b for a, b in zip(nmf_full, lv_full)])
    tiers = p.confidence.values
    dis = pd.DataFrame([dict(tier=t, n=int((tiers == t).sum()), same_compartment=same[tiers == t].mean())
                        for t in ("High", "Medium", "Low")])
    dis.to_csv(f"{OUT}/disagreement_by_tier.tsv", sep="\t", index=False)
    # consensus: is agreement between NMF and Louvain a marker of correct assignments? (HPA, OpenCell: independent)
    cons = []
    for tier in ("High", "Medium", "Low"):
        for ref, sets in (("HPA imaging", hpa_sets), ("OpenCell imaging", oc_sets)):
            for st, lab_st in ((True, "methods agree"), (False, "methods differ")):
                ii = [i for i in ev if tiers[i] == tier and same[i] == st and sets[preys[i]]]
                k_n = sum(nmf_full[i] in sets[preys[i]] for i in ii)
                k_l = sum(lv_full[i] in sets[preys[i]] for i in ii)
                n = len(ii)
                lo, hi = ocv.wilson(k_n, n)
                cons.append(dict(tier=tier, reference=ref, consensus=lab_st, n=n, NMF=k_n / n if n else np.nan,
                                 NMF_lo=lo, NMF_hi=hi, Louvain=k_l / n if n else np.nan))
    pd.DataFrame(cons).to_csv(f"{OUT}/consensus.tsv", sep="\t", index=False)
    ct = pd.crosstab(pd.Series(p.component_label.values, name="NMF"), pd.Series(lab, name="Louvain"))
    ct.to_csv(f"{OUT}/contingency.tsv", sep="\t")

    # ---- seeds and k
    sk = []
    labs0 = {}
    for k in (10, 15, 25):
        Gk = G if k == K_MAIN else knn_graph(X, k)
        rk = res_main if k == K_MAIN else tune(Gk)
        for sd in SEEDS:
            lk, mk = louvain(Gk, rk, sd)
            labs0[(k, sd)] = lk
            nm_k = pm.component_compartment(lk, up_sets, preys)
            fk = np.array([nm_k.get(c) for c in lk], dtype=object)
            sk.append(dict(k=k, resolution=rk, seed=sd, communities_ge10=n_big(lk), modularity=mk,
                           ARI_vs_NMF=adjusted_rand_score(nmf_comp, lk),
                           ARI_vs_main=adjusted_rand_score(lab, lk),
                           same_compartment_as_NMF=np.mean([a == b for a, b in zip(nmf_full[ev], fk[ev])])))
    sk = pd.DataFrame(sk)
    sk.to_csv(f"{OUT}/seeds_k.tsv", sep="\t", index=False)

    # ---- bridging proteins
    P = participation(G, lab)
    nup = np.array([len(up_sets[g]) for g in preys])
    nhpa = np.array([len(hpa_sets[g]) for g in preys])
    mix = 1.0 - p.score.values
    br = []
    for ref, n in (("UniProt", nup), ("HPA", nhpa)):
        mk = n > 0
        y = (n[mk] >= 2).astype(int)
        br.append(dict(reference=ref, n=int(mk.sum()), n_multi=int(y.sum()),
                       AUROC_participation=roc_auc_score(y, P[mk]), AUROC_NMF_mixed=roc_auc_score(y, mix[mk]),
                       median_P_multi=np.median(P[mk][y == 1]), median_P_single=np.median(P[mk][y == 0])))
    br = pd.DataFrame(br)
    br.to_csv(f"{OUT}/bridging.tsv", sep="\t", index=False)

    pp = pd.DataFrame(dict(protein=preys, louvain_community=lab, louvain_compartment=lv_full,
                           nmf_component=nmf_comp, nmf_label=p.component_label.values, nmf_compartment=nmf_full,
                           confidence=tiers, same_compartment=same, participation=P,
                           nmf_mixed=mix, n_uniprot_compartments=nup, n_hpa_compartments=nhpa))
    pp.to_csv(f"{OUT}/per_protein.tsv", sep="\t", index=False)

    with open(f"{OUT}/summary.txt", "w") as fh:
        fh.write(f"matrix {m.shape[0]} x {m.shape[1]}; kNN graph k={K_MAIN}: {G.number_of_edges()} edges\n")
        fh.write(f"Louvain resolution {res_main:.3f}: {lab.max() + 1} communities, {n_big(lab)} with >= {MIN_SIZE} "
                 f"proteins, modularity {mod:.3f}\n")
        fh.write(f"ARI vs NMF {adjusted_rand_score(nmf_comp, lab):.3f}; AMI {adjusted_mutual_info_score(nmf_comp, lab):.3f}\n")
        fh.write(f"same compartment (NMF-assigned proteins): {same[ev].mean():.3f} of {len(ev)}\n\n")
        fh.write(dis.to_string(index=False) + "\n\n" + agr.to_string(index=False) + "\n\n")
        fh.write(sk.groupby("k")[["communities_ge10", "modularity", "ARI_vs_NMF", "ARI_vs_main",
                                  "same_compartment_as_NMF"]].agg(["median", "min", "max"]).round(3).to_string())
        fh.write("\n\n" + br.to_string(index=False) + "\n")
    print(open(f"{OUT}/summary.txt").read())


if __name__ == "__main__":
    main()
