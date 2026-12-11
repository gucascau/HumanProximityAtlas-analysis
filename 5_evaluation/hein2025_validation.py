#!/usr/bin/env python
"""Orthogonal spatial validation of the proximity map with HEK293T organelle-IP proteomics (Hein, Peng et al., Cell
2025; github.com/czbiohub-sf/Organelle_IP_analyses_and_figures, frozen enrichment tables; PRIDE PXD046440).

A. Baseline (8,541 proteins x organelle-IP enrichments):
   A1  agreement of atlas compartment with the authors' compartment labels (mapped to the atlas' 7 coarse classes),
       by confidence; UniProt agreement on the same proteins as reference.
   A2  pairs: same atlas NMF component / compartment -> more similar organelle-IP profiles? (AUROC, permutation P);
       UniProt on the same proteins as reference; CORUM complexes as positive control.
   A3  atlas predictions that differ from UniProt, and proteins without a UniProt location: is the organelle-IP
       profile closer to the atlas or the UniProt compartment centroid? (centroids from High-confidence proteins on
       which atlas and UniProt agree, test protein left out); also the authors' own label as arbiter.
B. Perturbation (OC43 infection vs uninfected, same 33 IPs + NOC fractions):
   B1  remodeling = Euclidean distance between a protein's uninfected and infected profiles (IPs z-scored on the
       uninfected table). Do proteins the atlas places in two neighbourhoods (top-component share low / runner-up high)
       remodel more? Spearman, and logistic model for top-5 % remodelers adjusting for profile magnitude and number
       of binding baits.
   B2  direction: for remodelers whose atlas runner-up is a different compartment, does the infection shift point
       toward the runner-up centroid (cosine of shift vs centroid_runner_up - centroid_top) more than toward other
       compartments?
Usage: python -I hein2025_validation.py
Output: Results/BaitInteractomes/integrated/hein2025_validation/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon, mannwhitneyu, binomtest
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

B = _HPA_ROOT
R = f"{B}/Datasets/External/Hein2025/repo"
BASE = f"{R}/notebooks/enrichment/output/enrichment_and_volcano_tables/2023-10-21-imp5-for-figures_enrichment_table_NOC_prop.csv"
INF = f"{R}/notebooks/Fig5/panel_A/1.infected_enrichment/output/enrichment_and_volcano_tables/2023-10-21-for-figures_inf_enrichment_table_NOC_prop.csv"
UNI = f"{R}/notebooks/Fig5/panel_A/2.control_enrichment/output/enrichment_and_volcano_tables/2023-10-21-for-figures_uninf_enrichment_table_NOC_prop.csv"
LAB = f"{R}/data/labels/cluster_annotation_Dec6.csv"
CORUM = f"{R}/data/external/Corum.4.0.tsv"
ATLAS = f"{B}/Results/BaitInteractomes/integrated/proximity_map/protein_localization_predictions.tsv"
OUT = f"{B}/Results/BaitInteractomes/integrated/hein2025_validation"
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(1)
NPERM = 1000

CYTO, NUC, NO, MITO, ER, PM, CSK = ("Cytosol / RNA granules", "Nucleus", "Nucleolus", "Mitochondrion",
                                    "ER / nuclear envelope", "Plasma membrane / junction", "Cytoskeleton / centrosome")
HEIN2COARSE = {"cytosol": CYTO, "stress_granule": CYTO, "p-body": CYTO, "translation": CYTO, "proteasome": CYTO,
               "14-3-3_scaffold": CYTO, "nucleus": NUC, "nucleolus": NO, "mitochondrion": MITO, "ER": ER, "ERGIC": ER,
               "plasma_membrane": PM, "Golgi": PM, "trans-Golgi": PM, "early_endosome": PM, "recycling_endosome": PM,
               "lysosome": PM, "actin_cytoskeleton": CSK, "centrosome": CSK}
# UniProt coarse classes the atlas folds into its plasma membrane / Golgi / endolysosome neighbourhood
UP2COARSE = {"Golgi": PM, "Endosome / lysosome / vesicle": PM}


def read_enrich(path):
    d = pd.read_csv(path, header=[0, 1], index_col=0, low_memory=False)
    gene = d[("metadata", "Gene_name_canonical")].astype(str)
    S = d["sample"].copy()
    S.columns = [c.replace("_Infected", "").replace("_UnInfected", "") for c in S.columns]
    S = S[[c for c in S.columns if not c.endswith("-WT")]]          # drop the untagged (WT) control IPs
    S.index = gene
    S = S[~S.index.duplicated(keep=False)]
    return S.astype(float)


def zcols(M, ref=None):
    ref = M if ref is None else ref
    return (M - ref.mean()) / ref.std()


def corr_rows(A):
    A = A - A.mean(1, keepdims=True)
    A = A / np.linalg.norm(A, axis=1, keepdims=True)
    return A @ A.T


def up_classes(s):
    if not isinstance(s, str) or not s:
        return set()
    return {UP2COARSE.get(x, x) for x in s.split(";")}


def pair_auc(C, lab, perm=200):
    """AUROC of same-label pairs from precomputed ranks (Mann-Whitney form); permutation P on labels."""
    from scipy.stats import rankdata
    iu = np.triu_indices(len(lab), 1)
    rk = rankdata(C[iu])
    n = len(rk)
    _, codes = np.unique(np.asarray(lab), return_inverse=True)

    def auc(l):
        same = (l[:, None] == l[None, :])[iu]
        n1 = same.sum()
        return (rk[same].sum() - n1 * (n1 + 1) / 2) / (n1 * (n - n1))
    lab = codes
    obs = auc(lab)
    null = np.array([auc(RNG.permutation(lab)) for _ in range(perm)])
    return obs, (1 + (null >= obs).sum()) / (perm + 1)


def main():
    atlas = pd.read_csv(ATLAS, sep="\t").set_index("protein")
    atlas = atlas[~atlas.index.duplicated()]
    lab = pd.read_csv(LAB).drop_duplicates("Gene_name_canonical", keep=False).set_index("Gene_name_canonical")
    base = read_enrich(BASE)
    Zb = zcols(base)
    out = {}

    # ---------------- A1 agreement with the authors' labels
    g = sorted(set(atlas.index) & set(Zb.index) & set(lab.index))
    a = atlas.loc[g].copy()
    a["hein"] = lab.loc[g, "cluster_annotation"].map(HEIN2COARSE)
    a["up"] = a.uniprot_coarse.map(up_classes)
    rows = []
    for conf in ["High", "Medium", "Low", "High+Medium"]:
        s = a[(a.confidence.isin(["High", "Medium"]) if conf == "High+Medium" else a.confidence == conf)
              & a.hein.notna()]
        s_up = s[s.up.map(len) > 0]
        rows.append((conf, len(s), round(100 * (s.predicted_compartment == s.hein).mean(), 1), len(s_up),
                     round(100 * (s_up.predicted_compartment == s_up.hein).mean(), 1),
                     round(100 * np.mean([h in u for h, u in zip(s_up.hein, s_up.up)]), 1)))
    a1 = pd.DataFrame(rows, columns=["atlas_confidence", "n_with_Hein_label", "atlas_agrees_Hein_pct",
                                     "n_also_UniProt", "atlas_agrees_Hein_pct_same_set", "UniProt_agrees_Hein_pct"])
    a1.to_csv(f"{OUT}/A1_agreement_with_Hein_labels.tsv", sep="\t", index=False)
    print(a1.to_string(index=False))
    pd.crosstab(a.loc[a.confidence.isin(["High", "Medium"]), "predicted_compartment"],
                a.loc[a.confidence.isin(["High", "Medium"]), "hein"].fillna("unclassified/other")).to_csv(
        f"{OUT}/A1_crosstab_HighMedium.tsv", sep="\t")

    # ---------------- A2 pairs
    hm = a[a.confidence.isin(["High", "Medium"])]
    G = list(hm.index)
    C = corr_rows(Zb.loc[G].to_numpy())
    pairs = []
    for name, l in [("atlas_component", hm.component.astype(str)), ("atlas_compartment", hm.predicted_compartment)]:
        pairs.append((name, "atlas High/Medium", len(G), *pair_auc(C, l.to_numpy())))
    single = [i for i, u in enumerate(hm.up) if len(u) == 1]
    Cs = C[np.ix_(single, single)]
    hs = hm.iloc[single]
    for name, l in [("atlas_compartment", hs.predicted_compartment), ("uniprot_compartment",
                                                                       hs.up.map(lambda u: next(iter(u))))]:
        pairs.append((name, "single UniProt class", len(hs), *pair_auc(Cs, l.to_numpy())))
    # positive control: CORUM complex co-members vs other pairs among proteins in any CORUM complex
    cor = pd.read_csv(CORUM, sep="\t", low_memory=False)
    gcol = [c for c in cor.columns if "gene" in c.lower() and "name" in c.lower()][0]
    org = [c for c in cor.columns if "organism" in c.lower()]
    if org:
        cor = cor[cor[org[0]].astype(str).str.contains("Human", case=False)]
    members = [set(str(x).replace(",", ";").split(";")) & set(Zb.index) for x in cor[gcol]]
    members = [m for m in members if 2 <= len(m) <= 50]
    cg = sorted(set().union(*members))
    idx = {x: i for i, x in enumerate(cg)}
    Cc = corr_rows(Zb.loc[cg].to_numpy())
    same = np.zeros_like(Cc, dtype=bool)
    for m in members:
        ii = [idx[x] for x in m]
        same[np.ix_(ii, ii)] = True
    iu = np.triu_indices(len(cg), 1)
    pairs.append(("CORUM_complex (positive control)", "CORUM proteins", len(cg),
                  roc_auc_score(same[iu], Cc[iu]), np.nan))
    pairs = pd.DataFrame(pairs, columns=["labels", "gene_set", "n_genes", "AUROC", "perm_P"])
    pairs.to_csv(f"{OUT}/A2_pair_similarity.tsv", sep="\t", index=False)
    print(pairs.to_string(index=False))

    # ---------------- A3 where atlas and UniProt differ
    Xg = Zb.loc[a.index].to_numpy()
    gi = {x: i for i, x in enumerate(a.index)}
    anchor = a[(a.confidence == "High") & (a.agrees_uniprot == True)]
    cent_members = {c: [gi[x] for x in anchor.index[anchor.predicted_compartment == c]]
                    for c in anchor.predicted_compartment.unique()}

    def r_to(x, c):
        m = [i for i in cent_members.get(c, []) if i != gi[x]]
        return np.corrcoef(Xg[gi[x]], Xg[m].mean(0))[0, 1] if len(m) >= 10 else np.nan
    rows = []
    for x, r in a[a.confidence.isin(["High", "Medium"])].iterrows():
        pc = r.predicted_compartment
        if r.agrees_uniprot == False:
            ups = [u for u in r.up if u in cent_members and u != pc]
            if not ups:
                continue
            rup = [r_to(x, u) for u in ups]
            rows.append((x, "differs_from_UniProt", r.confidence, pc, ";".join(ups), r_to(x, pc), np.nanmax(rup),
                         r.hein))
        elif r.no_UniProt_location == True:
            rows.append((x, "no_UniProt_location", r.confidence, pc, "", r_to(x, pc),
                         np.nanmax([r_to(x, c) for c in cent_members if c != pc]), r.hein))
    a3 = pd.DataFrame(rows, columns=["protein", "type", "confidence", "atlas", "uniprot", "r_atlas_centroid",
                                     "r_uniprot_or_best_other_centroid", "Hein_label"])
    a3.to_csv(f"{OUT}/A3_atlas_vs_uniprot.tsv", sep="\t", index=False)
    s3 = []
    for t, d in a3.groupby("type"):
        d = d.dropna(subset=["r_atlas_centroid", "r_uniprot_or_best_other_centroid"])
        lab_d = d[d.Hein_label.notna()]
        hein_atlas = (lab_d.Hein_label == lab_d.atlas).sum()
        hein_up = sum(h in u.split(";") for h, u in zip(lab_d.Hein_label, lab_d.uniprot)) if t.startswith("d") else np.nan
        s3.append((t, len(d), round(100 * (d.r_atlas_centroid > d.r_uniprot_or_best_other_centroid).mean(), 1),
                   wilcoxon(d.r_atlas_centroid, d.r_uniprot_or_best_other_centroid).pvalue,
                   len(lab_d), hein_atlas, hein_up))
    s3 = pd.DataFrame(s3, columns=["type", "n", "closer_to_atlas_centroid_pct", "wilcoxon_P_two_sided",
                                   "n_with_Hein_label", "Hein_label_equals_atlas", "Hein_label_equals_UniProt"])
    s3.to_csv(f"{OUT}/A3_summary.tsv", sep="\t", index=False)
    print(s3.to_string(index=False))

    # ---------------- B infection remodeling
    U, I = read_enrich(UNI), read_enrich(INF)
    cols = [c for c in U.columns if c in I.columns]
    common = U.index.intersection(I.index)
    U, I = U.loc[common, cols], I.loc[common, cols]
    Zu, Zi = zcols(U), zcols(I, ref=U)
    shift = Zi - Zu
    rem = pd.Series(np.linalg.norm(shift.to_numpy(), axis=1), index=common, name="remodeling")
    mag = pd.Series(np.linalg.norm(Zu.to_numpy(), axis=1), index=common, name="profile_magnitude")
    b = atlas.join(rem, how="inner").join(mag)
    b = b[b.confidence.isin(["High", "Medium"])].copy()
    b["multi"] = 1 - b.score                                      # share of weight outside the top component
    b["top5"] = (b.remodeling >= rem.quantile(0.95)).astype(int)
    rho, p = spearmanr(b.multi, b.remodeling)
    X = sm.add_constant(pd.DataFrame({"multi": b.multi, "log_mag": np.log(b.profile_magnitude),
                                      "log_n_baits": np.log(b.n_baits_binding)}))
    fit = sm.Logit(b.top5, X).fit(disp=0)
    rho_m, p_m = spearmanr(b.profile_magnitude, b.remodeling)
    b1 = pd.DataFrame([{"n": len(b), "spearman_multi_vs_remodeling": rho, "P": p,
                        "spearman_magnitude_vs_remodeling": rho_m, "P_magnitude": p_m,
                        "logit_multi_coef": fit.params["multi"], "logit_multi_P": fit.pvalues["multi"],
                        "top5_rate_multi_top_quartile": b.top5[b.multi >= b.multi.quantile(0.75)].mean(),
                        "top5_rate_multi_bottom_quartile": b.top5[b.multi <= b.multi.quantile(0.25)].mean()}])
    b1.to_csv(f"{OUT}/B1_multi_neighbourhood_vs_remodeling.tsv", sep="\t", index=False)
    print(b1.T.to_string())

    # B2 direction of shift
    comp_of = dict(zip(atlas.component.astype(str), atlas.predicted_compartment))
    b["runner_compartment"] = b.second_component.map(lambda k: comp_of.get(str(int(k)) if pd.notna(k) else "", None))
    anc = b[(b.confidence == "High") & (b.agrees_uniprot == True)]
    cent = {c: Zu.loc[anc.index[anc.predicted_compartment == c]].mean().to_numpy()
            for c in anc.predicted_compartment.unique() if (anc.predicted_compartment == c).sum() >= 10}
    rows = []
    mov = b[(b.remodeling >= rem.quantile(0.90)) & b.runner_compartment.notna() &
            (b.runner_compartment != b.predicted_compartment)]
    for x, r in mov.iterrows():
        if r.predicted_compartment not in cent or r.runner_compartment not in cent:
            continue
        v = shift.loc[x].to_numpy()

        def cos(c):
            d = cent[c] - cent[r.predicted_compartment]
            return float(v @ d / (np.linalg.norm(v) * np.linalg.norm(d)))
        others = [cos(c) for c in cent if c not in (r.predicted_compartment, r.runner_compartment)]
        rows.append((x, r.predicted_compartment, r.runner_compartment, r.second_score, r.remodeling,
                     cos(r.runner_compartment), np.mean(others)))
    b2 = pd.DataFrame(rows, columns=["protein", "atlas_top", "atlas_runner_up", "runner_up_share", "remodeling",
                                     "cos_toward_runner_up", "mean_cos_toward_other_compartments"])
    b2.sort_values("remodeling", ascending=False).to_csv(f"{OUT}/B2_shift_direction.tsv", sep="\t", index=False)
    if len(b2) >= 5:
        w = wilcoxon(b2.cos_toward_runner_up, b2.mean_cos_toward_other_compartments, alternative="greater")
        bt = binomtest(int((b2.cos_toward_runner_up > b2.mean_cos_toward_other_compartments).sum()), len(b2))
        print(f"B2: n={len(b2)}, toward runner-up > others in "
              f"{100 * (b2.cos_toward_runner_up > b2.mean_cos_toward_other_compartments).mean():.1f}%, "
              f"Wilcoxon P={w.pvalue:.3g}, binomial P={bt.pvalue:.3g}, median cos {b2.cos_toward_runner_up.median():.3f}"
              f" vs {b2.mean_cos_toward_other_compartments.median():.3f}")
    b[["predicted_compartment", "confidence", "score", "second_component_label", "second_score", "remodeling",
       "profile_magnitude", "top5"]].sort_values("remodeling", ascending=False).to_csv(
        f"{OUT}/B_remodeling_scores.tsv", sep="\t")


SUPPL = f"{B}/Datasets/External/Hein2025/biorxiv_suppl"            # bioRxiv v1 supplementary tables
LOWRES2COARSE = {"nucleus": NUC, "cytosol": CYTO, "translation_RNA-granules": CYTO, "14-3-3_scaffold": CYTO,
                 "plasma_membrane": PM, "endo-lysosome": PM, "ERGIC/Golgi": PM, "mitochondrion": MITO, "ER": ER}
# the authors' low-resolution classes have no nucleolus or cytoskeleton: fold the atlas classes accordingly
ATLAS2LOWRES = {NO: NUC, CSK: CYTO}


def official():
    """C. Tests with the authors' own remodeling score and annotations (Supplementary Tables 5 and 7).
    C1  atlas multi-neighbourhood share vs official remodeling score and infection hits (633).
    C2  hits that change compartment: is the destination the atlas runner-up compartment more often than expected
        (destinations permuted among movers with the same origin)? UniProt's other listed locations as reference.
    C3  baseline interfacial proteins (between two compartments, Table 5) vs atlas multi-neighbourhood share."""
    atlas = pd.read_csv(ATLAS, sep="\t").drop_duplicates("protein").set_index("protein")
    comp_of = dict(zip(atlas.component.astype(str), atlas.predicted_compartment))
    atlas["runner"] = atlas.second_component.map(lambda k: comp_of.get(str(int(k))) if pd.notna(k) else None)
    atlas["multi"] = 1 - atlas.score
    inf = pd.read_excel(f"{SUPPL}/media-7.xlsx", sheet_name="infection_data").rename(columns={"Unnamed: 1": "gene"})
    inf = inf.drop_duplicates("gene", keep=False).set_index("gene")
    d = atlas.join(inf, how="inner")
    hm = d[d.confidence.isin(["High", "Medium"])].copy()
    res = []

    # C1
    for name, s in [("all atlas proteins", d), ("atlas High/Medium", hm)]:
        rho, p = spearmanr(s.multi, s.subcellular_remodeling_score)
        auc = roc_auc_score(s.infection_hit.astype(bool), s.multi)
        X = sm.add_constant(pd.DataFrame({"multi": s.multi, "log_n_baits": np.log(s.n_baits_binding),
                                          "log_n_quant": np.log(s.n_baits_quantified)}))
        fit = sm.Logit(s.infection_hit.astype(int), X).fit(disp=0)
        q = pd.qcut(s.multi, 4, labels=False, duplicates="drop")
        res.append(("C1", name, len(s), int(s.infection_hit.sum()), rho, p, auc, fit.params["multi"],
                    fit.pvalues["multi"], "; ".join(f"{100 * v:.1f}%" for v in s.infection_hit.groupby(q).mean())))
    c1 = pd.DataFrame(res, columns=["test", "set", "n", "n_hits", "spearman_multi_vs_score", "P", "AUROC_multi_hit",
                                    "logit_coef", "logit_P", "hit_rate_by_multi_quartile"])
    print(c1.to_string(index=False))

    # C2
    def fold(c):
        return ATLAS2LOWRES.get(c, c)
    mv = hm[hm.infection_hit.astype(bool)].copy()
    mv["from"] = mv.low_resolution_annotation_uninfected.map(LOWRES2COARSE)
    mv["to"] = mv.low_resolution_annotation_infected.map(LOWRES2COARSE)
    mv = mv[mv["from"].notna() & mv["to"].notna() & (mv["from"] != mv["to"])].copy()
    mv["atlas_top"] = mv.predicted_compartment.map(fold)
    mv["atlas_runner"] = mv.runner.map(fold)
    mv["up_other"] = mv.uniprot_coarse.map(lambda s: {fold(x) for x in up_classes(s)})
    mv = mv[mv.atlas_runner.notna()]
    obs_r = (mv.to == mv.atlas_runner).mean()
    obs_u = np.mean([t in u for t, u in zip(mv.to, mv.up_other)])
    # null: shuffle destinations within origin class
    nr, nu = [], []
    for _ in range(10000):
        to = mv.groupby("from")["to"].transform(lambda s: s.sample(frac=1, random_state=int(RNG.integers(1e9))).values)
        nr.append((to.values == mv.atlas_runner.values).mean())
        nu.append(np.mean([t in u for t, u in zip(to.values, mv.up_other)]))
    nr, nu = np.array(nr), np.array(nu)
    c2 = pd.DataFrame([{"n_movers": len(mv),
                        "origin_equals_atlas_top_pct": 100 * (mv["from"] == mv.atlas_top).mean(),
                        "destination_equals_atlas_runner_up_pct": 100 * obs_r, "expected_pct": 100 * nr.mean(),
                        "P": (1 + (nr >= obs_r).sum()) / (len(nr) + 1),
                        "destination_in_UniProt_locations_pct": 100 * obs_u, "UniProt_expected_pct": 100 * nu.mean(),
                        "UniProt_P": (1 + (nu >= obs_u).sum()) / (len(nu) + 1)}])
    print(c2.T.to_string())

    # C2b destination in the atlas' top-two neighbourhoods; and conditional on UniProt
    def perm_rate(sub, hit):
        obs = hit(sub, sub.to.values).mean()
        nl = np.array([hit(sub, sub.groupby("from")["to"].transform(
            lambda s: s.sample(frac=1, random_state=int(RNG.integers(1e9))).values).values).mean()
            for _ in range(10000)])
        return len(sub), 100 * obs, 100 * nl.mean(), (1 + (nl >= obs).sum()) / (len(nl) + 1)
    top2 = lambda s, to: (to == s.atlas_top.values) | (to == s.atlas_runner.values)
    runr = lambda s, to: to == s.atlas_runner.values
    in_up = np.array([t in u for t, u in zip(mv.to, mv.up_other)])
    c2b = pd.DataFrame([("destination = atlas top", *perm_rate(mv, lambda s, to: to == s.atlas_top.values)),
                        ("origin = atlas top", len(mv), 100 * (mv["from"] == mv.atlas_top).mean(), np.nan, np.nan),
                        ("destination in atlas top two", *perm_rate(mv, top2)),
                        ("runner-up, destination in UniProt", *perm_rate(mv[in_up], runr)),
                        ("runner-up, destination not in UniProt", *perm_rate(mv[~in_up], runr)),
                        ("top two, destination not in UniProt", *perm_rate(mv[~in_up], top2))],
                       columns=["test", "n", "observed_pct", "expected_pct", "P"])
    print(c2b.to_string(index=False))
    c2b.to_csv(f"{OUT}/C2b_destination_detail.tsv", sep="\t", index=False)
    mv[["predicted_compartment", "confidence", "runner", "second_score", "from", "to", "subcellular_remodeling_score",
        "uniprot_coarse"]].to_csv(f"{OUT}/C2_movers.tsv", sep="\t")

    # C3
    jac = pd.read_excel(f"{SUPPL}/media-5.xlsx", sheet_name="Jaccard_data").drop_duplicates(
        "Gene_name_canonical", keep=False).set_index("Gene_name_canonical")
    j = atlas.join(jac[["interfacial_hit", "interface_localization_annotation", "Jaccard_Coefficient"]], how="inner")
    jhm = j[j.confidence.isin(["High", "Medium"])]
    c3 = []
    for name, s in [("all atlas proteins", j), ("atlas High/Medium", jhm)]:
        c3.append((name, len(s), int(s.interfacial_hit.sum()), roc_auc_score(s.interfacial_hit.astype(bool), s.multi),
                   mannwhitneyu(s.multi[s.interfacial_hit == True], s.multi[s.interfacial_hit != True]).pvalue,
                   *spearmanr(s.multi, s.Jaccard_Coefficient)))
    c3 = pd.DataFrame(c3, columns=["set", "n", "n_interfacial", "AUROC_multi", "MWU_P", "spearman_multi_vs_Jaccard",
                                   "P_Jaccard"])
    print(c3.to_string(index=False))
    print("interface annotation examples:", jhm.interface_localization_annotation.dropna().unique()[:10])
    c1.to_csv(f"{OUT}/C1_official_remodeling.tsv", sep="\t", index=False)
    c2.to_csv(f"{OUT}/C2_destination.tsv", sep="\t", index=False)
    c3.to_csv(f"{OUT}/C3_interfacial.tsv", sep="\t", index=False)


if __name__ == "__main__":
    import sys
    official() if "official" in sys.argv else main()
