#!/usr/bin/env python3
"""WT1 query: sensitivity to the weakest held-out component, and what the atlas adds to the WT1 follow-up shortlist.

Part 1  weak component. The held-out map (proximity map rebuilt without the WT1 comparison, exactly as wt1_query.py) is
        refitted (same seed; matches are checked against wt1_query/component_match.tsv). All 20 one-to-one matched pairs
        are exported with their correlation (protein weights over the shared proteins) and, for each side, the best
        alternative partner. For the weakest pair: top-weighted proteins and baits on both sides, where the published
        component's members fall in the held-out map, and its recovery in the bait-resampling refits of the full map
        (proximity_map/stability/component_recovery.tsv).
Part 2  masking. The held-out component matched to the weakest pair is masked (its coordinate dropped and protein
        shares renormalised): WT1 neighbourhood enrichment (Fig. 6b) recomputed with proteins re-assigned to their best
        remaining component, number of WT1 calls originally in the masked component; WT1 bait placement (NNLS) and the
        neighbourhood-weight cosine to every reference bait (Supplementary Fig. 11d) with the coordinate dropped from
        WT1 and from the reference bait profiles -> nearest-bait ranks before / after. Partner-overlap ranks (Fig. 6c)
        use protein lists and do not change.
Part 3  ranking of all WT1 calls (prespecified):
        A  WT1 enrichment: log2 fold change (sensitivity: fused score)
        B  rarity: fraction of other bait genes calling the protein among those that quantified it (ascending); raw
           other-bait call count as in Fig. 6 and quantification count shown; sparse quantification flagged
        C  WT1 enrichment + atlas context: each protein's 20 held-out NMF weights normalised to sum to one; WT1 profile
           = positive log2 of (mean share among WT1 calls + eps) / (mean share among WT1-tested proteins + eps), built
           leaving the candidate out; atlas score = profile . candidate shares; rank by the mean of the percentile ranks
           of log2 fold change and atlas score
        Primary comparison on the atlas-mappable calls (in the held-out map); unmapped calls flagged and kept with their
        WT1-only rank. Repeated with the weak component masked, on the 60 high-confidence calls (fused score >= 0.95)
        and with fused score in place of log2 fold change.
Output: Results/BaitInteractomes/integrated/wt1_query/ranking/
Usage: python3 wt1_atlas_ranking.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import proximity_map as pm  # noqa: E402

MIN_METHODS = 3
WT1_CID = "WT1|WT1Proximity|NegKTSwt_vs_Mock"
WQ = f"{pm.IN}/wt1_query"
OUT = f"{WQ}/ranking"
TOP = 20
EPS = 0.01              # pseudocount for the neighbourhood ratio (mean shares are ~0.05)
SPARSE = 50             # flag proteins quantified for fewer than SPARSE other bait genes


def heldout_map():
    pub_w = pd.read_csv(f"{pm.OUT}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    pub_c = pd.read_csv(f"{pm.OUT}/nmf_components.tsv", sep="\t").set_index("component")
    pm.DROP = pm.DROP | {"WT1Proximity"}
    m, nb, quant, nproj = pm.load_matrix()
    preys = list(m.index)
    W, H, share, assign, score = pm.fit(m, pm.K_DEFAULT)
    common = [p for p in preys if p in pub_w.index]
    a = W[[preys.index(p) for p in common]]
    b = pub_w.loc[common].values
    corr = np.corrcoef(a.T, b.T)[: a.shape[1], a.shape[1]:]
    r, c = linear_sum_assignment(-corr)
    match = dict(zip(r, c))
    saved = pd.read_csv(f"{WQ}/component_match.tsv", sep="\t")
    chk = pd.DataFrame(dict(heldout=r + 1, published=c + 1, r=corr[r, c])).merge(saved, on=["heldout", "published"])
    assert len(chk) == pm.K_DEFAULT and np.allclose(chk.r_x, chk.r_y, atol=1e-6), "refit does not reproduce wt1_query"
    return m, W, H, share, assign, corr, match, common, pub_w, pub_c


def enrichment(w, assign_nb):
    t = w.assign(neighbourhood=w.prey.map(assign_nb)).dropna(subset=["neighbourhood"])
    rows = []
    for nbh, g in t.groupby("neighbourhood"):
        a11, a12 = int(g.called.sum()), int((~g.called).sum())
        a21, a22 = int(t.called.sum()) - a11, int((~t.called).sum()) - a12
        orr, p = fisher_exact([[a11, a12], [a21, a22]])
        rows.append(dict(neighbourhood=nbh, called=a11, tested=a11 + a12,
                         fold=(a11 / max(1, t.called.sum())) / ((a11 + a12) / len(t)), odds_ratio=orr, P=p))
    e = pd.DataFrame(rows)
    e["FDR"] = multipletests(e.P, method="fdr_bh")[1]
    return e.sort_values("fold", ascending=False)


def atlas_scores(S, is_call):
    """Leave-one-out WT1 neighbourhood profile and atlas score for every protein in S (rows sum to one)."""
    sc, nc = S[is_call].sum(axis=0), is_call.sum()
    st, nt = S.sum(axis=0), len(S)
    out = np.empty(len(S))
    for i in range(len(S)):
        mc = (sc - S[i] * is_call[i]) / (nc - is_call[i])
        mt = (st - S[i]) / (nt - 1)
        prof = np.maximum(np.log2((mc + EPS) / (mt + EPS)), 0)
        out[i] = prof @ S[i]
    full = np.maximum(np.log2((sc / nc + EPS) / (st / nt + EPS)), 0)
    return out, full


def pct(x, ascending=False):
    """percentile rank in (0, 1]; 1 = best"""
    r = pd.Series(x).rank(ascending=ascending, method="average")
    return (len(r) - r + 1).values / len(r)


def rank_calls(cand, S_cand, s_atlas, enrich_col):
    """cand: calls (mappable) with enrich_col, frac_other; returns ranks A, B, C (1 = best)."""
    d = cand.copy()
    d["atlas_score"] = s_atlas
    d["rank_A"] = d[enrich_col].rank(ascending=False, method="first").astype(int)
    d["rank_B"] = d.sort_values(["frac_other", enrich_col], ascending=[True, False]).assign(
        k=np.arange(1, len(d) + 1)).k.reindex(d.index)
    d["combined"] = (pct(d[enrich_col].values) + pct(d.atlas_score.values)) / 2
    d["rank_C"] = d.combined.rank(ascending=False, method="first").astype(int)
    return d


def shortlist_stats(d, label):
    A, B, C = (set(d.index[d[f"rank_{k}"] <= TOP]) for k in "ABC")
    return dict(analysis=label, candidates=len(d), C_not_in_A=len(C - A), C_not_in_B=len(C - B),
                C_not_in_A_or_B=len(C - A - B), C_not_in_A_or_B_proteins=";".join(sorted(C - A - B, key=lambda p: d.rank_C[p])))


def main():
    os.makedirs(OUT, exist_ok=True)
    m, W, H, share, assign, corr, match, common, pub_w, pub_c = heldout_map()
    preys = list(m.index)
    K = pm.K_DEFAULT
    hname = {k: pub_c.loc[match[k] + 1, "neighbourhood"] for k in range(K)}
    log = []

    # ------------------------------------------------------------------ part 1: matched pairs
    rows = []
    inv = {v: k for k, v in match.items()}
    for k in range(K):
        j = match[k]
        alt_pub = int(np.argsort(-corr[k])[0]) if np.argmax(corr[k]) != j else int(np.argsort(-corr[k])[1])
        alt_ho = int(np.argsort(-corr[:, j])[0]) if np.argmax(corr[:, j]) != k else int(np.argsort(-corr[:, j])[1])
        rows.append(dict(published_id=j + 1, published_name=pub_c.loc[j + 1, "neighbourhood"], heldout_id=k + 1,
                         r=corr[k, j], shared_proteins=len(common),
                         published_best_heldout=int(np.argmax(corr[:, j])) + 1,
                         published_best_heldout_r=corr[:, j].max(),
                         published_next_heldout=alt_ho + 1, published_next_heldout_r=corr[alt_ho, j],
                         heldout_best_published=int(np.argmax(corr[k])) + 1, heldout_best_published_r=corr[k].max(),
                         heldout_next_published=alt_pub + 1, heldout_next_published_r=corr[k, alt_pub]))
    pairs = pd.DataFrame(rows).sort_values("r")
    rec = pd.read_csv(f"{pm.OUT}/stability/component_recovery.tsv", sep="\t").set_index("component")
    pairs["resampling_recovery_rate"] = pairs.published_id.map(rec.recovery_rate)
    pairs["resampling_median_cosine"] = pairs.published_id.map(rec.median_cosine)
    pairs.to_csv(f"{OUT}/P1_matched_pairs.tsv", sep="\t", index=False)
    weak = pairs.iloc[0]
    kw, jw = int(weak.heldout_id) - 1, int(weak.published_id) - 1
    log.append(f"matched pairs: {len(common)} shared proteins; weakest: published C{jw + 1} '{weak.published_name}' vs held-out "
               f"H{kw + 1}, r = {weak.r:.3f}; published C{jw + 1} best held-out = H{int(weak.published_best_heldout)} "
               f"(r = {weak.published_best_heldout_r:.3f}); H{kw + 1} best published = C{int(weak.heldout_best_published)} "
               f"(r = {weak.heldout_best_published_r:.3f}); bait-resampling recovery of C{jw + 1}: "
               f"{weak.resampling_recovery_rate:.2f} (median cosine {weak.resampling_median_cosine:.3f})")
    log.append("second weakest: " + pairs.iloc[1][["published_name", "heldout_id", "r", "resampling_recovery_rate"]].to_string().replace("\n", "; "))
    # inspect both sides
    pub_h = pd.read_csv(f"{pm.OUT}/nmf_bait_weights.tsv", sep="\t", index_col=0)
    hw = pd.Series(W[:, kw], index=preys)
    pw = pub_w.iloc[:, jw]
    hb = pd.Series(H[kw], index=m.columns)
    pb = pub_h.iloc[:, jw] if pub_h.shape[1] == K else pub_h.iloc[jw]
    insp = pd.DataFrame({"published_top_proteins": pw.sort_values(ascending=False).head(20).index,
                         "heldout_top_proteins": hw.sort_values(ascending=False).head(20).index,
                         "published_top_baits": list(pb.sort_values(ascending=False).head(20).index),
                         "heldout_top_baits": list(hb.sort_values(ascending=False).head(20).index)})
    insp.to_csv(f"{OUT}/P1_weak_pair_top_proteins_baits.tsv", sep="\t", index=False)
    pub_p = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    members = pub_p.index[pub_p.component == jw + 1].intersection(preys)
    ho_assign = pd.Series([match[a] + 1 for a in assign], index=preys)
    disp = ho_assign[members].map(lambda c: pub_c.loc[c, "neighbourhood"]).value_counts()
    disp.rename("published_members").to_csv(f"{OUT}/P1_weak_component_members_in_heldout.tsv", sep="\t")
    log.append(f"published C{jw + 1} members ({len(members)}) in the held-out map: " +
               "; ".join(f"{k} {v}" for k, v in disp.head(5).items()))
    log.append("top proteins published / held-out: " + ", ".join(insp.published_top_proteins[:10]) + " | " +
               ", ".join(insp.heldout_top_proteins[:10]))
    log.append("top baits published / held-out: " + ", ".join(insp.published_top_baits[:10]) + " | " +
               ", ".join(insp.heldout_top_baits[:10]))

    # ------------------------------------------------------------------ WT1 data
    L = pd.read_csv(f"{pm.IN}/long_results.tsv.gz", sep="\t",
                    usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected",
                             "n_methods_hit", "Fused_Score"])
    w = L[(L.comparison_id == WT1_CID) & (L.prey != "WT1") & ~L.prey.isin(pm.BACKGROUND)].copy()
    w["called"] = (w.FinaladjP_FisherCorrected <= 0.05) & (w.max_logFC > 0.25) & (w.n_methods_hit >= MIN_METHODS)
    other = L[(L.comparison_id != WT1_CID) & ~L.comparison_id.str.contains("PXD058982") & (L.prey != L.bait_gene)
              & ~L.prey.isin(pm.BACKGROUND)]
    is_hit = (other.FinaladjP_FisherCorrected <= 0.05) & (other.max_logFC > 0.25) & (other.n_methods_hit >= MIN_METHODS)
    n_call = other[is_hit].groupby("prey").bait_gene.nunique()
    n_quant = other[other.bait_gene != "WT1"].groupby("prey").bait_gene.nunique()
    w["other_bait_calls"] = w.prey.map(n_call).fillna(0).astype(int)
    w["other_bait_quantified"] = w.prey.map(n_quant).fillna(0).astype(int)
    w["frac_other"] = w.other_bait_calls / w.other_bait_quantified.replace(0, np.nan)
    w["sparse_quantification"] = w.other_bait_quantified < SPARSE
    w = w.drop_duplicates("prey").set_index("prey")
    calls = w[w.called]
    log.append(f"WT1: {len(w)} tested, {len(calls)} called, {int((calls.Fused_Score >= 0.95).sum())} high-confidence")

    # ------------------------------------------------------------------ part 2: masking
    sh = pd.DataFrame(share, index=preys)
    keep = [k for k in range(K) if k != kw]
    sh_m = sh[keep].div(sh[keep].sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    nb_full = pd.Series([hname[k] for k in sh.values.argmax(axis=1)], index=preys)
    nb_mask = pd.Series([hname[keep[k]] for k in sh_m.values.argmax(axis=1)], index=preys)
    wt = w.reset_index()
    e_full = enrichment(wt, nb_full)
    e_mask = enrichment(wt, nb_mask)
    n_masked_calls = int((nb_full.reindex(calls.index) == hname[kw]).sum())
    em = e_full.merge(e_mask, on="neighbourhood", how="outer", suffixes=("_full", "_masked"))
    em.to_csv(f"{OUT}/P2_enrichment_full_vs_masked.tsv", sep="\t", index=False)
    log.append(f"WT1 calls assigned to the masked component '{hname[kw]}': {n_masked_calls} of {len(calls)} "
               f"(tested: {int((nb_full.reindex(w.index) == hname[kw]).sum())})")
    log.append("Fig. 6b enrichments, full -> masked (top 6):\n" + em.sort_values("fold_full", ascending=False)
               .head(6)[["neighbourhood", "called_full", "fold_full", "FDR_full", "called_masked", "fold_masked", "FDR_masked"]]
               .round(3).to_string(index=False))
    # bait placement and cosine
    q95 = calls.max_logFC.quantile(0.95)
    prof = pd.Series(0.0, index=preys)
    s = (calls.max_logFC / q95).clip(0, 1)
    s = s[s.index.isin(prof.index)]
    prof[s.index] = s.values
    coef, _ = nnls(W, prof.values)
    Hb = pd.DataFrame(H.T, index=m.columns)

    def cosine(Hm, v):
        Hn = Hm.div(np.linalg.norm(Hm.values, axis=1), axis=0)
        return pd.Series(Hn.values @ (v / np.linalg.norm(v)), index=Hm.index)
    cos_full = cosine(Hb, coef)
    cos_mask = cosine(Hb[keep], coef[keep])
    cb = pd.DataFrame(dict(cosine_full=cos_full, cosine_masked=cos_mask))
    cb["rank_full"] = cb.cosine_full.rank(ascending=False, method="first").astype(int)
    cb["rank_masked"] = cb.cosine_masked.rank(ascending=False, method="first").astype(int)
    cb = cb.sort_values("rank_full")
    cb.to_csv(f"{OUT}/P2_bait_cosine_full_vs_masked.tsv", sep="\t")
    rho = cb[["rank_full", "rank_masked"]].corr(method="spearman").iloc[0, 1]
    log.append(f"reference baits: {len(cb)}; WT1 weight on masked component: {coef[kw]:.4f} (share "
               f"{coef[kw] / coef.sum():.3f}); cosine-rank Spearman full vs masked {rho:.3f}")
    log.append("top 5 cosine neighbours full: " + ", ".join(cb.index[:5]) + " | masked: " +
               ", ".join(cb.sort_values("rank_masked").index[:5]))
    log.append(f"top-20 overlap full vs masked: {len(set(cb.index[:20]) & set(cb.sort_values('rank_masked').index[:20]))}/20")

    # ------------------------------------------------------------------ part 3: ranking
    mapp = calls.index.intersection(preys)
    log.append(f"atlas-mappable calls: {len(mapp)} of {len(calls)}; high-confidence mappable: "
               f"{int((calls.loc[mapp].Fused_Score >= 0.95).sum())}")
    tested_m = w.index.intersection(preys)

    def run(S_df, call_set, enrich_col, label):
        S_t = S_df.loc[tested_m].values
        is_call = np.isin(tested_m, list(call_set))
        sc, profile = atlas_scores(S_t, is_call)
        sc = pd.Series(sc, index=tested_m)
        cand = calls.loc[[p for p in mapp if p in call_set]]
        d = rank_calls(cand, None, sc[cand.index].values, enrich_col)
        return d, pd.Series(profile, index=[hname[k] for k in S_df.columns])

    cset = set(calls.index)
    hc = set(calls.index[calls.Fused_Score >= 0.95])
    res = {}
    res["primary"], prof_full = run(sh, cset, "max_logFC", "primary")
    res["masked"], prof_mask = run(sh_m, cset, "max_logFC", "masked")
    res["high_confidence"], prof_hc = run(sh, hc, "max_logFC", "high_confidence")
    res["fused_score"], _ = run(sh, cset, "Fused_Score", "fused_score")
    pd.concat([prof_full.rename("all calls"), prof_mask.rename("masked"), prof_hc.rename("high-confidence calls")],
              axis=1).to_csv(f"{OUT}/P3_wt1_profiles.tsv", sep="\t")
    stats = pd.DataFrame([shortlist_stats(d, k) for k, d in res.items()])
    stats.to_csv(f"{OUT}/P3_shortlist_changes.tsv", sep="\t", index=False)
    log.append("WT1 atlas profile (positive log2 enrichment, all calls): " +
               "; ".join(f"{k} {v:.2f}" for k, v in prof_full[prof_full > 0].sort_values(ascending=False).items()))
    log.append("shortlist changes (top 20):\n" + stats.drop(columns="C_not_in_A_or_B_proteins").to_string(index=False))

    # full table: all 340 calls
    full = calls[["max_logFC", "Fused_Score", "other_bait_calls", "other_bait_quantified", "frac_other",
                  "sparse_quantification"]].copy()
    full["atlas_mappable"] = full.index.isin(preys)
    full["heldout_neighbourhood"] = nb_full.reindex(full.index)
    full["heldout_neighbourhood_masked"] = nb_mask.reindex(full.index)
    full["rank_WT1_only_all340"] = full.max_logFC.rank(ascending=False, method="first").astype(int)
    p = res["primary"]
    for k in ("A", "B", "C"):
        full[f"rank_{k}"] = p[f"rank_{k}"].reindex(full.index)
    full["atlas_score"] = p.atlas_score.reindex(full.index)
    full["rank_C_masked"] = res["masked"].rank_C.reindex(full.index)
    full["rank_C_fused"] = res["fused_score"].rank_C.reindex(full.index)
    hcr = res["high_confidence"]
    for k in ("A", "B", "C"):
        full[f"HC_rank_{k}"] = hcr[f"rank_{k}"].reindex(full.index)
    full["high_confidence"] = full.Fused_Score >= 0.95
    full["promoted_vs_both"] = (full.rank_C <= TOP) & (full.rank_A > TOP) & (full.rank_B > TOP)
    full["promotion_survives_mask"] = full.promoted_vs_both & (full.rank_C_masked <= TOP)
    full["promotion_survives_HC"] = full.promoted_vs_both & (full.HC_rank_C <= TOP) & (full.HC_rank_A > TOP) \
        & (full.HC_rank_B > TOP)
    full = full.sort_values(["atlas_mappable", "rank_C", "rank_WT1_only_all340"], ascending=[False, True, True])
    full.to_csv(f"{OUT}/P3_ranking_all_calls.tsv", sep="\t")
    for k, lab in (("A", "WT1 enrichment"), ("B", "rarity"), ("C", "WT1 + atlas")):
        t = full.dropna(subset=[f"rank_{k}"]).sort_values(f"rank_{k}").head(TOP)
        log.append(f"top {TOP} by {lab}: " + ", ".join(t.index))
    prom = full[full.promoted_vs_both]
    log.append("promoted into the atlas-assisted top 20 from outside both baselines:\n" +
               prom[["max_logFC", "other_bait_calls", "other_bait_quantified", "heldout_neighbourhood", "rank_A", "rank_B",
                     "rank_C", "rank_C_masked", "high_confidence", "HC_rank_C", "promotion_survives_mask",
                     "promotion_survives_HC"]].round(2).to_string())
    for g in ("EEA1", "LDB1", "BCL9L", "PYGO2", "TEAD1", "MAMLD1"):
        if g in full.index:
            r = full.loc[g]
            log.append(f"{g}: log2FC {r.max_logFC:.1f}, other baits {r.other_bait_calls}/{r.other_bait_quantified}, "
                       f"{r.heldout_neighbourhood}; ranks A {r.rank_A}, B {r.rank_B}, C {r.rank_C}, masked C {r.rank_C_masked}")
    with open(f"{OUT}/summary.txt", "w") as fh:
        fh.write("\n".join(map(str, log)) + "\n")
    print("\n".join(map(str, log)))


if __name__ == "__main__":
    main()
