#!/usr/bin/env python
"""Orthogonal imaging validation of the proximity map with OpenCell (Cho et al., Science 2022): live-cell imaging of
~1,300 endogenously split-mNeonGreen-tagged proteins in HEK293T, the cell type of most atlas data. OpenCell was not
used to build or name the map.

Inputs (OpenCell tables as frozen in the Hein et al. 2025 analysis repository, data/external/):
  Table_SX_annotation_including_imaging.xlsx, sheet annotations_with_imaging: manual localization annotations of
      1,310 OpenCell targets, grade 3 (prominent), grade 2 (clear), grade 1 (weak)
  cytoself_gene_df_with_embvec_part{1,2}.csv: cytoself image embeddings (one vector per target)
  Corum.4.0.tsv: CORUM complexes (positive control)
  proximity_map/protein_localization_predictions.tsv (the atlas)

Scoring is the same as for HPA in proximity_map.py: OpenCell terms are written out as location text and mapped to the
coarse compartments with proximity_map.coarse_set; a prediction agrees when its compartment is among the protein's
OpenCell compartments; baseline = predictions permuted among the evaluated proteins (within tier / subset).
Reference set: grade 2-3 annotations (primary); all grades as sensitivity.
'New' assignments as in the temporal hold-out: compartment not supported by UniProt (cross-fitted) or the Human Cell
Map; split into gap-filling (no UniProt location) and differing from UniProt.

Outputs: Results/BaitInteractomes/integrated/opencell_validation/
  coverage.tsv, agreement_by_tier.tsv, agreement_by_subset.tsv, conflicts.tsv, embedding_auroc.tsv,
  embedding_tsne.tsv, per_protein.tsv, imaging_candidates.tsv, summary.txt
Usage: python3 -I opencell_validation.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.manifold import TSNE

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402

B = _HPA_ROOT
EXT = f"{B}/Datasets/External/Hein2025/repo/data/external"
OUT = f"{pm.IN}/opencell_validation"
RNG = np.random.default_rng(7)
NPERM = 1000

# OpenCell annotation term -> location text read by proximity_map.coarse_set (big_aggregates: no compartment)
TERM_TEXT = {"cytoplasmic": "cytoplasm", "nucleoplasm": "nucleoplasm", "nuclear_punctae": "nuclear bodies",
             "chromatin": "chromatin", "nucleolus_gc": "nucleoli", "nucleolus_fc_dfc": "nucleoli",
             "er": "endoplasmic reticulum", "nuclear_membrane": "nuclear membrane", "golgi": "golgi apparatus",
             "vesicles": "vesicles", "membrane": "plasma membrane", "cell_contact": "cell junctions",
             "focal_adhesions": "focal adhesion sites", "centrosome": "centrosome", "cytoskeleton": "cytoskeleton",
             "mitochondria": "mitochondria", "big_aggregates": ""}
TIERS = ["High", "Medium", "Low"]


def oc_sets(row, grades):
    terms = []
    for g in grades:
        v = row[f"annotations_grade_{g}"]
        if isinstance(v, str):
            terms += [t.strip() for t in v.split(";")]
    return pm.coarse_set("; ".join(TERM_TEXT.get(t, t) for t in terms))


def agree_perm(pred, truth):
    """observed agreement and permuted baseline (predictions shuffled among the evaluated proteins)."""
    pred = list(pred)
    truth = list(truth)
    if not pred:
        return np.nan, np.nan, 0
    obs = np.mean([p in t for p, t in zip(pred, truth)])
    null = [np.mean([p in t for p, t in zip(RNG.permutation(pred), truth)]) for _ in range(NPERM)]
    return obs, float(np.mean(null)), len(pred)


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    os.makedirs(OUT, exist_ok=True)
    oc = pd.read_excel(f"{EXT}/Table_SX_annotation_including_imaging.xlsx", sheet_name="annotations_with_imaging")
    oc = oc.drop_duplicates("target_name").set_index("target_name")
    oc["oc23"] = [oc_sets(r, (3, 2)) for _, r in oc.iterrows()]
    oc["oc_all"] = [oc_sets(r, (3, 2, 1)) for _, r in oc.iterrows()]

    p = pd.read_csv(f"{pm.IN}/proximity_map/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    p["assigned"] = p.confidence.isin(TIERS)
    p["up_set"] = p.uniprot_coarse.map(lambda s: set(s.split(";")) if isinstance(s, str) and s else set())
    p["supported"] = (p.agrees_uniprot == True) | (p.agrees_HCM == True)  # noqa: E712
    p["new"] = p.assigned & ~p.supported
    p["gap"] = p.new & p.no_UniProt_location.astype(bool)
    p["differs"] = p.new & ~p.no_UniProt_location.astype(bool)
    p["HM"] = p.confidence.isin(["High", "Medium"])
    p["in_HPA"] = p.HPA_location.notna()

    d = p[p.assigned].join(oc[["oc23", "oc_all", "annotations_grade3_simpler"]], how="inner")
    d = d[d.oc23.map(len) > 0].copy()
    d["agrees_OC"] = [c in s for c, s in zip(d.predicted_compartment, d.oc23)]
    d["agrees_OC_all"] = [c in s for c, s in zip(d.predicted_compartment, d.oc_all)]
    d["up_agrees_OC"] = [bool(u & s) if u else np.nan for u, s in zip(d.up_set, d.oc23)]

    # coverage
    cov = []
    cov.append(("OpenCell targets with annotations", len(oc), np.nan))
    cov.append(("in the proximity map", int(oc.index.isin(p.index).sum()), np.nan))
    cov.append(("assigned, with a grade 2-3 compartment", len(d), np.nan))
    for lab, m in (("High/Medium", "HM"), ("new assignments (High/Medium)", None),
                   ("  gap-filling (no UniProt location)", "gap"), ("  differs from UniProt", "differs"),
                   ("not in Human Cell Map (High/Medium)", "noHCM"), ("poorly characterised (High/Medium)", "poor")):
        if m == "HM":
            tot, cv = p.HM.sum(), d.HM.sum()
        elif m is None:
            tot, cv = (p.new & p.HM).sum(), (d.new & d.HM).sum()
        elif m == "noHCM":
            tot, cv = (p.HM & ~p.in_HumanCellMap).sum(), (d.HM & ~d.in_HumanCellMap).sum()
        elif m == "poor":
            tot, cv = (p.HM & p.poorly_characterised).sum(), (d.HM & d.poorly_characterised).sum()
        else:
            tot, cv = (p[m] & p.HM).sum(), (d[m] & d.HM).sum()
        cov.append((lab, int(cv), int(tot)))
    cov = pd.DataFrame(cov, columns=["set", "covered_by_OpenCell", "in_atlas"])
    cov.to_csv(f"{OUT}/coverage.tsv", sep="\t", index=False)

    # agreement by tier (grade 2-3 and all grades), with UniProt on the same proteins
    rows = []
    for t in TIERS:
        s = d[d.confidence == t]
        for ref, col in (("grade 2-3", "oc23"), ("all grades", "oc_all")):
            o, b, n = agree_perm(s.predicted_compartment, s[col])
            lo, hi = wilson(round(o * n), n)
            su = s[s.up_set.map(len) > 0]
            up = np.mean([bool(u & x) for u, x in zip(su.up_set, su[col])]) if len(su) else np.nan
            rows.append(dict(tier=t, reference=ref, n=n, agreement=o, ci_lo=lo, ci_hi=hi, permuted=b,
                             n_with_UniProt=len(su), UniProt_agreement_same_proteins=up))
    bt = pd.DataFrame(rows)
    bt.to_csv(f"{OUT}/agreement_by_tier.tsv", sep="\t", index=False)

    # HPA-style table (hpa_concordance.py): by confidence tier and group, baseline permuted within tier and group
    # (500 permutations), 95% Wilson CI; all OpenCell grades (as all HPA reliability grades) and grade 2-3
    hrows = []
    groups = {"all": d.index, "not in HCM": d.index[~d.in_HumanCellMap],
              "not in HCM, no UniProt location": d.index[~d.in_HumanCellMap & d.no_UniProt_location.astype(bool)],
              "new assignments": d.index[d.new]}
    for ref, col in (("all grades", "oc_all"), ("grade 2-3", "oc23")):
        for g, idx in groups.items():
            dg = d.loc[idx]
            for t in TIERS:
                s = dg[dg.confidence == t]
                pred, truth = list(s.predicted_compartment), list(s[col])
                n = len(pred)
                if n == 0:
                    continue
                o = np.mean([a in b for a, b in zip(pred, truth)])
                null = [np.mean([a in b for a, b in zip(RNG.permutation(pred), truth)]) for _ in range(500)]
                lo, hi = wilson(round(o * n), n)
                hrows.append(dict(opencell_grades=ref, group=g, confidence=t, n=n, agreement=o, lo=lo, hi=hi,
                                  baseline=float(np.mean(null)), fold=o / np.mean(null) if np.mean(null) else np.nan))
    hc = pd.DataFrame(hrows)
    hc.to_csv(f"{OUT}/by_confidence.tsv", sep="\t", index=False)

    # coverage of High/Medium sets by OpenCell and by HPA (any HPA location)
    crow = []
    for lab, m in (("High/Medium", p.HM), ("new assignments", p.HM & p.new), ("  no UniProt location", p.HM & p.gap),
                   ("  differs from UniProt", p.HM & p.differs)):
        ids = p.index[m]
        crow.append(dict(set=lab, in_atlas=len(ids), OpenCell=int(np.isin(ids, d.index).sum()),
                         HPA=int(p.loc[ids].in_HPA.sum()),
                         either=int((np.isin(ids, d.index) | p.loc[ids].in_HPA.values).sum())))
    pd.DataFrame(crow).to_csv(f"{OUT}/coverage_vs_HPA.tsv", sep="\t", index=False)

    # agreement by subset (High/Medium), as for HPA
    subs = [("all High/Medium", d.HM), ("supported by UniProt or HCM", d.HM & d.supported),
            ("new assignments", d.HM & d.new), ("  gap-filling (no UniProt location)", d.HM & d.gap),
            ("  differs from UniProt", d.HM & d.differs), ("not in Human Cell Map", d.HM & ~d.in_HumanCellMap),
            ("not in HCM, no UniProt location", d.HM & ~d.in_HumanCellMap & d.no_UniProt_location.astype(bool)),
            ("poorly characterised", d.HM & d.poorly_characterised)]
    rows = []
    for lab, m in subs:
        s = d[m]
        o, b, n = agree_perm(s.predicted_compartment, s.oc23)
        lo, hi = wilson(round(o * n), n) if n else (np.nan, np.nan)
        rows.append(dict(subset=lab, n=n, agreement=o, ci_lo=lo, ci_hi=hi, permuted=b))
    bs = pd.DataFrame(rows)
    bs.to_csv(f"{OUT}/agreement_by_subset.tsv", sep="\t", index=False)

    # conflicts with UniProt: which side does OpenCell take?
    c = d[d.HM & d.differs].copy()
    c["side"] = np.select([c.agrees_OC & (c.up_agrees_OC == True), c.agrees_OC,  # noqa: E712
                           c.up_agrees_OC == True], ["both", "atlas", "UniProt"], "neither")  # noqa: E712
    conf = c.side.value_counts().reindex(["atlas", "both", "UniProt", "neither"]).fillna(0).astype(int)
    conf.rename("n").to_frame().to_csv(f"{OUT}/conflicts.tsv", sep="\t")

    # image-embedding similarity (cytoself)
    emb = pd.concat([pd.read_csv(f"{EXT}/cytoself_gene_df_with_embvec_part{i}.csv") for i in (1, 2)])
    emb = emb.drop_duplicates("name").set_index("name")
    X = emb.values.astype(np.float32)
    X /= np.linalg.norm(X, axis=1, keepdims=True) + 1e-9
    genes = emb.index.values
    S = X @ X.T
    iu = np.triu_indices(len(genes), 1)
    sim = S[iu]

    def auroc(lab_of, name, ref):
        lab = np.array([lab_of.get(g) for g in genes], dtype=object)
        ok = np.array([x is not None and x == x for x in lab])
        sel = ok[iu[0]] & ok[iu[1]]
        same = (lab[iu[0]] == lab[iu[1]])[sel]
        v = sim[sel]
        if same.sum() == 0:
            return None
        u = mannwhitneyu(v[same], v[~same], alternative="greater")
        return (name, ref, int(ok.sum()), int(same.sum()), u.statistic / (same.sum() * (~same).sum()), u.pvalue)

    am = p[p.assigned]
    hm = p[p.HM]
    res = [auroc(am.component.to_dict(), "same atlas neighbourhood", "atlas, all assigned"),
           auroc(hm.component.to_dict(), "same atlas neighbourhood", "atlas, High/Medium"),
           auroc(am.predicted_compartment.to_dict(), "same atlas compartment", "atlas, all assigned")]
    upc = {g: next(iter(s)) for g, s in p.up_set.items() if len(s) == 1}
    res.append(auroc(upc, "same UniProt compartment", "UniProt (single compartment)"))
    cor = pd.read_csv(f"{EXT}/Corum.4.0.tsv", sep="\t", low_memory=False)
    cor = cor[cor.Organism == "Human"]
    gi = {g: i for i, g in enumerate(genes)}
    pos = set()
    for s in cor["subunits(Gene name)"].dropna():
        mem = sorted({x for x in s.split(";") if x in gi})
        for a in range(len(mem)):
            for b2 in range(a + 1, len(mem)):
                pos.add((gi[mem[a]], gi[mem[b2]]))
    incor = np.zeros(len(genes), bool)
    for a, b2 in pos:
        incor[a] = incor[b2] = True
    sel = incor[iu[0]] & incor[iu[1]]
    posmask = np.array([(a, b2) in pos for a, b2 in zip(iu[0][sel], iu[1][sel])])
    v = sim[sel]
    u = mannwhitneyu(v[posmask], v[~posmask], alternative="greater")
    res.append(("CORUM complex co-members", "positive control", int(incor.sum()), int(posmask.sum()),
                u.statistic / (posmask.sum() * (~posmask).sum()), u.pvalue))
    ea = pd.DataFrame([r for r in res if r], columns=["pairs", "reference", "n_proteins", "n_same_pairs", "AUROC",
                                                      "P_MannWhitney"])
    ea.to_csv(f"{OUT}/embedding_auroc.tsv", sep="\t", index=False)

    # t-SNE of image embeddings (PCA 50 first)
    from sklearn.decomposition import PCA
    Z = PCA(50, random_state=1).fit_transform(X)
    T = TSNE(2, perplexity=30, init="pca", random_state=1).fit_transform(Z)
    ts = pd.DataFrame(T, index=genes, columns=["x", "y"])
    ts["OpenCell_label"] = oc.annotations_grade3_simpler.reindex(genes).values
    ts["atlas_compartment"] = p.predicted_compartment.where(p.HM).reindex(genes).values
    ts.to_csv(f"{OUT}/embedding_tsne.tsv", sep="\t")

    # per protein + imaging candidates
    keep = ["component", "component_label", "predicted_compartment", "confidence", "score", "uniprot_coarse",
            "HPA_location", "no_UniProt_location", "poorly_characterised", "in_HumanCellMap", "new", "gap", "differs"]
    pp = d[keep + ["annotations_grade3_simpler", "agrees_OC", "agrees_OC_all", "up_agrees_OC"]].copy()
    pp["OpenCell_compartments"] = d.oc23.map(lambda s: ";".join(sorted(s)))
    pp.to_csv(f"{OUT}/per_protein.tsv", sep="\t")
    cand = p[p.HM & p.new].copy()
    cand["OpenCell"] = np.where(cand.index.isin(d.index),
                                np.where(d.agrees_OC.reindex(cand.index).fillna(False), "agrees", "disagrees"),
                                "not imaged")
    cand["HPA"] = np.where(cand.in_HPA, np.where(cand.agrees_HPA == True, "agrees", "disagrees"),  # noqa: E712
                           "not imaged")
    cand["imaging_status"] = np.select(
        [cand.OpenCell.eq("agrees") | cand.HPA.eq("agrees"),
         cand.OpenCell.eq("disagrees") | cand.HPA.eq("disagrees")],
        ["confirmed by imaging", "imaged, disagrees"], "not imaged")
    cand["priority"] = (cand.imaging_status.eq("not imaged") * 2 + cand.confidence.eq("High")
                        + cand.poorly_characterised.astype(int) + cand.no_UniProt_location.astype(int))
    cand = cand.sort_values(["priority", "score"], ascending=False)
    cand[["predicted_compartment", "component_label", "confidence", "score", "reproducibility",
          "no_UniProt_location", "poorly_characterised", "uniprot_coarse", "HPA_location", "OpenCell", "HPA",
          "imaging_status", "priority", "protein_name", "neighbours"]].to_csv(f"{OUT}/imaging_candidates.tsv",
                                                                             sep="\t")

    with open(f"{OUT}/summary.txt", "w") as fh:
        fh.write("OpenCell (Cho et al. 2022) imaging validation of the proximity map\n\n")
        fh.write("HPA-style agreement by confidence (all grades and grade 2-3; baseline permuted within tier)\n"
                 f"{hc.to_string(index=False)}\n\n")
        fh.write(f"Coverage vs HPA\n{pd.read_csv(f'{OUT}/coverage_vs_HPA.tsv', sep=chr(9)).to_string(index=False)}\n\n")
        for name, df in (("Coverage", cov), ("Agreement by tier", bt), ("Agreement by subset (High/Medium, "
                         "grade 2-3)", bs), ("Embedding similarity", ea)):
            fh.write(f"{name}\n{df.to_string(index=False)}\n\n")
        fh.write(f"Conflicts with UniProt (High/Medium, differs from UniProt, imaged): {conf.to_dict()}\n\n")
        fh.write("Imaging status of High/Medium new assignments: "
                 f"{cand.imaging_status.value_counts().to_dict()}\n")
    print(open(f"{OUT}/summary.txt").read())


if __name__ == "__main__":
    main()
