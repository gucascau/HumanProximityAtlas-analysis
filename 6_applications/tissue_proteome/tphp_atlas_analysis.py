#!/usr/bin/env python3
"""Human Proximity Atlas applied to the pan-tissue / pan-cancer proteome of Yue et al., Nature 656, 227-236 (2026)
(PXD063370 / PXD077178; DIA-NN protein-group matrix TPHP_swissprot1025_report.pg_matrix.tsv; sample annotation =
Supplementary Table 1, sheet D.Sample.information).

Processing (our own, simple): samples = T, NT, N, F (pools, replicate injections and samples flagged for tissue
heterogeneity or low protein IDs removed); gene = first gene of the protein group that is on the atlas map; one row per
gene (most intense group); log2; median-centred per sample.

B1 neighbourhood coherence: Pearson correlation of proteins across samples (proteins quantified in >= 70% of the samples
    of a set); AUROC that pairs in the same atlas neighbourhood / atlas compartment / UniProt compartment correlate more
    than other pairs; 20 label permutations; by atlas confidence tier. Sets: healthy adult tissues (N), fetal tissues
    (F), tumours (T), paired non-tumour (NT); for each, "across" (raw) and "within" (each protein centred within major
    tissue type / cancer type, so that tissue identity cannot drive the correlation).
B2 neighbourhood activity across healthy solid tissues (body fluids, hair and nail excluded): relative neighbourhood
    score (mean z of its proteins minus the sample's median z over all atlas proteins) per sample; median per major
    tissue type; spread across tissues.
B3 tumour versus paired non-tumour: per cancer type, paired difference of relative neighbourhood scores (z minus the
    sample's median z over all atlas proteins, so that overall cellular content cancels; same patient);
    Wilcoxon signed-rank, BH across neighbourhoods x cancers.
Outputs: Results/TissueProteomePXD063370/
Usage: python3 -I tphp_atlas_analysis.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd
from scipy.stats import rankdata, wilcoxon

B = _HPA_ROOT
RAW = f"{B}/Datasets/External/PXD063370"
ATL = f"{B}/Results/BaitInteractomes/integrated/proximity_map/protein_localization_predictions.tsv"
OUT = f"{B}/Results/TissueProteomePXD063370"
RNG = np.random.default_rng(7)
TIERS = ["High", "Medium", "Low"]
NONTISSUE = {"Blood-plasma", "tear", "saliva", "urine", "hair", "nail"}     # body fluids and keratinised samples


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def load():
    atlas = pd.read_csv(ATL, sep="\t").set_index("protein")
    atlas["up_set"] = atlas.uniprot_coarse.map(lambda s: set(s.split(";")) if isinstance(s, str) and s else set())
    genes = set(atlas.index)
    info = pd.read_excel(f"{RAW}/metadata/41586_2026_10660_MOESM3_ESM.xlsx", "D.Sample.information")
    info = info.set_index("FileName")
    m = pd.read_csv(f"{RAW}/raw/TPHP_swissprot1025_report.pg_matrix.tsv", sep="\t", low_memory=False)
    meta_cols = [c for c in m.columns if c in ("Protein.Group", "Protein.Names", "Genes", "First.Protein.Description",
                                               "Protein.Ids", "N.Sequences", "N.Proteotypic.Sequences")]
    q = [c for c in m.columns if c not in meta_cols]
    ren = {c: os.path.splitext(os.path.basename(str(c).replace("\\", "/")))[0] for c in q}
    m = m.rename(columns=ren)
    q = [ren[c] for c in q]

    def gene(s):
        gs = [g for g in str(s).split(";") if g and g != "nan"]
        for g in gs:
            if g in genes:
                return g
        return gs[0] if gs else None
    m["gene"] = m.Genes.map(gene)
    m = m.dropna(subset=["gene"])
    x = m[["gene"] + q].groupby("gene")[q].max()
    keep = info.index[info["sample type"].isin(["T", "NT", "N", "F"]) & ~info["Is.Rep"].astype(bool)
                      & ~info["Tissue heterogeneity abnormal"].astype(bool) & ~info["Low protein IDs"].astype(bool)]
    cols = [c for c in x.columns if c in set(keep)]
    x = x[cols].where(x[cols] > 0)
    lx = np.log2(x)
    lx = lx - lx.median()
    return atlas, info.loc[cols], lx, len(q)


def coherence(lx, atlas, assigned, label, groups=None, n_perm=20):
    d = lx.loc[lx.index.isin(assigned.index)]
    d = d[d.notna().mean(axis=1) >= 0.7]
    if groups is not None:
        d = d.T.groupby(groups.reindex(d.columns).values).transform(lambda v: v - v.mean()).T
    z = d.sub(d.mean(axis=1), axis=0).div(d.std(axis=1), axis=0).fillna(0)
    C = np.corrcoef(z.values)
    iu = np.triu_indices(len(z), 1)
    c = C[iu]
    r = rankdata(c)
    n = len(c)

    def au(mask):
        n1 = int(mask.sum())
        return (r[mask].sum() - n1 * (n1 + 1) / 2) / (n1 * (n - n1)) if 0 < n1 < n else np.nan
    nb = assigned.component_label.reindex(z.index).values
    cp = assigned.predicted_compartment.reindex(z.index).values
    tier = assigned.confidence.reindex(z.index).values
    same_nb = nb[iu[0]] == nb[iu[1]]
    res = dict(set=label, samples=d.shape[1], proteins=len(z), pairs=n,
               AUROC_same_neighbourhood=au(same_nb), AUROC_same_compartment=au(cp[iu[0]] == cp[iu[1]]),
               median_r_same_neighbourhood=float(np.median(c[same_nb])), median_r_other=float(np.median(c[~same_nb])))
    ups = atlas.up_set.reindex(z.index).values
    ok = np.array([len(s) > 0 for s in ups])
    sel = ok[iu[0]] & ok[iu[1]]
    a, b = iu[0][sel], iu[1][sel]
    same_up = np.array([bool(ups[i] & ups[j]) for i, j in zip(a, b)])
    rs = rankdata(c[sel])
    n1 = same_up.sum()
    res["AUROC_UniProt_same_compartment"] = (rs[same_up].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(rs) - n1))
    perm = []
    for _ in range(n_perm):
        p = RNG.permutation(nb)
        perm.append(au(p[iu[0]] == p[iu[1]]))
    res["AUROC_permuted_mean"] = float(np.mean(perm))
    res["AUROC_permuted_max"] = float(np.max(perm))
    for t in TIERS:     # both proteins in the tier; AUROC within those pairs
        m2 = (tier[iu[0]] == t) & (tier[iu[1]] == t)
        rr = rankdata(c[m2])
        s2 = same_nb[m2]
        k = s2.sum()
        res[f"AUROC_neighbourhood_{t}"] = (rr[s2].sum() - k * (k + 1) / 2) / (k * (len(rr) - k)) if k else np.nan
    per = []
    for k in pd.unique(nb):
        ii = np.where(nb == k)[0]
        if len(ii) >= 5:
            sub = C[np.ix_(ii, ii)][np.triu_indices(len(ii), 1)]
            per.append(dict(set=label, neighbourhood=k, proteins=len(ii), median_r_within=float(np.median(sub))))
    return res, per


def nb_scores(lx, assigned, cols, relative=False):
    d = lx[cols].loc[lambda v: v.index.isin(assigned.index)]
    d = d[d.notna().mean(axis=1) >= 0.5]
    z = d.sub(d.mean(axis=1), axis=0).div(d.std(axis=1), axis=0)
    if relative:      # remove each sample's overall level of atlas proteins (cellularity / tissue content)
        z = z - z.median()
    lab = assigned.component_label.reindex(z.index)
    return z.groupby(lab.values).mean()          # neighbourhood x sample (NaN-aware mean)


def main():
    os.makedirs(OUT, exist_ok=True)
    atlas, info, lx, n_runs = load()
    assigned = atlas[atlas.confidence.isin(TIERS)]
    log = [f"matrix runs: {n_runs}; samples kept: {lx.shape[1]} ({info['sample type'].value_counts().to_dict()})",
           f"genes: {lx.shape[0]}; on atlas map: {int(lx.index.isin(atlas.index).sum())}; with atlas compartment: "
           f"{int(lx.index.isin(assigned.index).sum())}"]
    st = info["sample type"]
    tissue = info["adjusted major tissue type"]
    cancer = info["cancer abbr"]

    # B1
    res, per = [], []
    for code, name, grp in (("N", "healthy adult", tissue), ("F", "fetal", tissue), ("T", "tumour", cancer),
                            ("NT", "paired non-tumour", cancer)):
        cols = st.index[st == code]
        for mode in ("across", "within"):
            r, p = coherence(lx[cols], atlas, assigned, f"{name} ({mode})", groups=grp if mode == "within" else None)
            res.append(r)
            per += p
            log.append(f"B1 {name} {mode}: n={r['samples']}, proteins {r['proteins']}, AUROC nb {r['AUROC_same_neighbourhood']:.3f} "
                       f"(perm max {r['AUROC_permuted_max']:.3f}), compartment {r['AUROC_same_compartment']:.3f}, "
                       f"UniProt {r['AUROC_UniProt_same_compartment']:.3f}; tiers H/M/L "
                       f"{r['AUROC_neighbourhood_High']:.3f}/{r['AUROC_neighbourhood_Medium']:.3f}/{r['AUROC_neighbourhood_Low']:.3f}")
    pd.DataFrame(res).to_csv(f"{OUT}/B1_coherence.tsv", sep="\t", index=False)
    pd.DataFrame(per).to_csv(f"{OUT}/B1_coherence_by_neighbourhood.tsv", sep="\t", index=False)

    # B2
    ncols = st.index[(st == "N") & ~tissue.isin(NONTISSUE)]
    S = nb_scores(lx, assigned, ncols, relative=True)
    T = S.T.groupby(tissue[ncols].values).median().T
    T = T.loc[:, tissue[ncols].value_counts().loc[lambda v: v >= 3].index]
    T.to_csv(f"{OUT}/B2_neighbourhood_by_tissue.tsv", sep="\t")
    spread = T.std(axis=1).sort_values(ascending=False).rename("sd_across_tissues")
    top = T.idxmax(axis=1).rename("top_tissue")
    pd.concat([spread, top], axis=1).to_csv(f"{OUT}/B2_neighbourhood_spread.tsv", sep="\t")
    log.append("B2 most tissue-variable neighbourhoods: " + "; ".join(f"{k} ({top[k]})" for k in spread.index[:5]))
    log.append("B2 least variable: " + "; ".join(spread.index[-5:]))

    # B3
    tc, nc = st.index[st == "T"], st.index[st == "NT"]
    S2 = nb_scores(lx, assigned, list(tc) + list(nc), relative=True)
    rows = []
    for ca in sorted(cancer[tc].dropna().unique()):
        t = info.loc[tc][cancer[tc] == ca]
        n = info.loc[nc][cancer[nc] == ca]
        tp = t.reset_index().groupby("PatientID").FileName.first()
        npat = n.reset_index().groupby("PatientID").FileName.first()
        pts = tp.index.intersection(npat.index)
        if len(pts) < 5:
            continue
        D = S2[tp[pts].values].values - S2[npat[pts].values].values
        for i, k in enumerate(S2.index):
            v = D[i][~np.isnan(D[i])]
            p = wilcoxon(v).pvalue if len(v) >= 5 and np.any(v != 0) else np.nan
            rows.append(dict(cancer=ca, neighbourhood=k, pairs=len(v), median_diff=float(np.median(v)), p=p))
    b3 = pd.DataFrame(rows)
    b3["FDR"] = np.nan
    ok = b3.p.notna()
    b3.loc[ok, "FDR"] = bh(b3.loc[ok, "p"])
    b3.to_csv(f"{OUT}/B3_tumour_vs_nontumour.tsv", sep="\t", index=False)
    cons = b3.assign(up=(b3.FDR < 0.05) & (b3.median_diff > 0), down=(b3.FDR < 0.05) & (b3.median_diff < 0)) \
        .groupby("neighbourhood")[["up", "down"]].sum().sort_values("up", ascending=False)
    cons.to_csv(f"{OUT}/B3_consistency.tsv", sep="\t")
    log.append(f"B3 cancers with >= 5 pairs: {b3.cancer.nunique()}")
    log.append("B3 neighbourhoods up / down in tumours (number of cancers, FDR < 0.05):\n" + cons.to_string())
    with open(f"{OUT}/summary.txt", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()
