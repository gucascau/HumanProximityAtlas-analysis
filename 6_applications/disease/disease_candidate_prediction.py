#!/usr/bin/env python3
"""Analysis 3: nominate candidate disease genes from proximity-map neighbours (guilt by association).

Map: the 7,133 proteins x 513 baits matrix of proximity_map.py (load_matrix; profiles scaled to max 1).
Similarity: cosine of bait profiles. For each protein p, its K nearest neighbours N(p) (p itself excluded).
Score of p for disease set S: sum of sim(p, q) over q in N(p) & S, divided by the sum over N(p)
(similarity-weighted fraction of p's neighbours that are known disease genes; p's own label is never used).
Disease sets: Mendelian disease groups and organ systems of disease_neighbourhood_enrichment.py with >= MIN_SET genes
in the map, plus COSMIC CGC tumour suppressors / oncogenes.
Validation
  1. Recovery of known genes: ROC AUC of the score, known members vs all other map proteins; compared with
     (a) component baseline: fraction of the set in p's NMF component (p excluded), (b) bias baseline: number of baits
     quantifying p, (c) N_NULL random sets matched on number of baits binding (deciles): null AUC.
  Novelty: a candidate is 'complex partner' if it shares any human CORUM complex with a known gene of the set
     (corum_humanComplexes.txt), else 'novel' (not explained by a known co-complex membership).
  2. Independent support: genes with a germline pathogenic / likely pathogenic ClinVar variant (>= 1 star) whose
     condition matches the disease group but which are NOT in the OMIM set ("ClinVar-only"); enrichment among the top
     TOP_FRAC of non-member candidates vs other non-members (Fisher).
Output: Results/BaitInteractomes/integrated/disease/candidates/ (auc.tsv, candidates_<set>.tsv, top_candidates.tsv,
clinvar_validation.tsv) and figures/fig_disease_candidates.{pdf,png}
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import zlib

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from sklearn.metrics import roc_auc_score, roc_curve  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disease_neighbourhood_enrichment import DISEASE_GROUPS, gene_sets  # noqa: E402
from proximity_map import load_matrix  # noqa: E402

B = _HPA_ROOT
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
OUT = f"{B}/Results/BaitInteractomes/integrated/disease/candidates"
FIG = f"{B}/Results/BaitInteractomes/figures"
DG = f"{B}/Datasets/Annotations/DiseaseGenes"
K, MIN_SET, N_NULL, TOP_FRAC, SEED = 25, 15, 1000, 0.01, 1
MM = 1 / 25.4
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
FAMILIES = ("Mendelian: disease group", "Mendelian: organ system", "Cancer")
CANCER_SETS = ("CGC tumour suppressor", "CGC oncogene")


def knn(m):
    X = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    X = X.astype(np.float32)
    S = X @ X.T
    np.fill_diagonal(S, -1)
    nn = np.argpartition(-S, K, axis=1)[:, :K]
    w = np.take_along_axis(S, nn, axis=1).clip(0)
    return nn, w


def score(member, nn, w):
    return (w * member[nn]).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-9)


def corum_complexes():
    c = pd.read_csv(f"{B}/Datasets/PublishedNetwork/CORUM/corum_humanComplexes.txt", sep="\t", dtype=str,
                    usecols=["complex_name", "subunits_gene_name"])
    g2c = {}
    for name, genes in zip(c.complex_name, c.subunits_gene_name.fillna("")):
        for g in set(genes.split(";")) - {""}:
            g2c.setdefault(g, set()).add(name)
    return g2c


def clinvar_only(sets):
    cv = pd.read_csv(f"{DG}/ClinVar/variant_summary.txt.gz", sep="\t", low_memory=False,
                     usecols=["GeneSymbol", "ClinSigSimple", "ReviewStatus", "OriginSimple", "Assembly",
                              "PhenotypeList"])
    cv = cv[(cv.Assembly == "GRCh38") & (cv.ClinSigSimple == 1) & cv.OriginSimple.str.contains("germline", na=False)
            & ~cv.ReviewStatus.str.contains("no assertion|no classification|no interpretation", na=False)]
    cv = cv.assign(ph=cv.PhenotypeList.fillna("").str.lower(), gene=cv.GeneSymbol.str.split(";")).explode("gene")
    out = {}
    for grp, rx in DISEASE_GROUPS.items():
        omim = sets.get(("Mendelian: disease group", grp), set())
        out[grp] = set(cv[cv.ph.str.contains(rx, regex=True)].gene) - omim
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    m, nb, quant, _ = load_matrix()
    pred = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t", keep_default_na=False,
                       na_values=[""]).set_index("protein").reindex(m.index)
    prots = np.array(m.index)
    universe = set(prots)
    g2c = corum_complexes()
    sets_full, _ = gene_sets(universe | set(g2c))          # known genes incl. those outside the map (for CORUM)
    sets = {k: v & universe for k, v in sets_full.items()}
    sets_use = {k: v for k, v in sets.items() if k[0] in FAMILIES and len(v) >= MIN_SET
                and (k[0] != "Cancer" or k[1] in CANCER_SETS)}
    print(f"{len(sets_use)} disease sets; map {len(prots)} proteins; K = {K}")
    nn, w = knn(m)
    comp = pred.component.values
    nq = quant.reindex(prots).fillna(0).values
    nbind = nb.reindex(prots).values
    dec = pd.qcut(nbind, 10, labels=False, duplicates="drop")
    rng = np.random.default_rng(SEED)
    cvo = clinvar_only(sets)

    auc_rows, cand_all, cv_rows, roc_store = [], [], [], {}
    for (fam, name), gs in sets_use.items():
        y = np.isin(prots, list(gs)).astype(float)
        s = score(y, nn, w)
        # component baseline: share of the set in p's component, p excluded
        csum = pd.Series(y).groupby(comp).transform("sum").values - y
        csize = pd.Series(y).groupby(comp).transform("size").values - 1
        s_comp = csum / np.maximum(csize, 1)
        auc = roc_auc_score(y, s)
        null = []
        rng = np.random.default_rng([SEED, zlib.crc32(f"{fam}|{name}".encode())])   # per-set stream: independent of set order
        for _ in range(N_NULL):                                  # bait-count-matched random sets
            idx = []
            for dd, n in pd.Series(dec[y == 1]).value_counts().items():
                pool = np.where(dec == dd)[0]
                idx += list(rng.choice(pool, min(n, len(pool)), replace=False))
            yr = np.zeros(len(prots))
            yr[idx] = 1
            null.append(roc_auc_score(yr, score(yr, nn, w)))
        auc_rows.append(dict(family=fam, gene_set=name, n_genes=int(y.sum()), auc_map=auc,
                             auc_component=roc_auc_score(y, s_comp), auc_bait_count=roc_auc_score(y, nq),
                             auc_null_mean=float(np.mean(null)), auc_null_95=float(np.quantile(null, 0.95)),
                             P_null=(np.sum(np.array(null) >= auc) + 1) / (N_NULL + 1)))
        roc_store[name] = (y, s, s_comp)
        auc_rows[-1]["P_null_label"] = (f"< {1 / (N_NULL + 1):.0e}" if auc_rows[-1]["P_null"] <= 1 / (N_NULL + 1)
                                        else f"{auc_rows[-1]['P_null']:.3g}")
        # candidates (non-members)
        non = y == 0
        order = np.argsort(-s)
        top_n = max(10, int(round(TOP_FRAC * non.sum())))
        cand_idx = [i for i in order if non[i]][:top_n]
        known_nb = [", ".join(prots[j] for j in nn[i][np.argsort(-w[i])] if y[j] == 1) for i in cand_idx]
        c = pd.DataFrame(dict(gene_set=name, rank=np.arange(1, len(cand_idx) + 1), protein=prots[cand_idx],
                              score=s[cand_idx].round(3), known_disease_neighbours=known_nb,
                              predicted_neighbourhood=pred.component_label.values[cand_idx],
                              confidence=pred.confidence.values[cand_idx],
                              n_baits_binding=nbind[cand_idx],
                              poorly_characterised=pred.poorly_characterised.values[cand_idx],
                              no_UniProt_location=pred.no_UniProt_location.values[cand_idx],
                              protein_name=pred.protein_name.values[cand_idx]))
        known_cx = set().union(*[g2c.get(g, set()) for g in sets_full[(fam, name)]])
        shared = [sorted(g2c.get(p, set()) & known_cx) for p in c.protein]
        c["shares_CORUM_complex_with_known"] = [bool(x) for x in shared]
        c["shared_CORUM_complexes"] = ["; ".join(x[:3]) + (" ..." if len(x) > 3 else "") for x in shared]
        c["novel"] = ~c.shares_CORUM_complex_with_known
        grp_cv = cvo.get(name)
        if grp_cv is not None:
            c["ClinVar_PLP_same_disease"] = c.protein.isin(grp_cv)
            top = np.zeros(len(prots), bool)
            top[cand_idx] = True
            iscv = np.isin(prots, list(grp_cv))
            a = int((top & iscv).sum())
            b = int((top & ~iscv).sum())
            cc = int((non & ~top & iscv).sum())
            dd_ = int((non & ~top & ~iscv).sum())
            orr, p = fisher_exact([[a, b], [cc, dd_]], alternative="greater")
            nov = np.zeros(len(prots), bool)                   # novel candidates only (no shared CORUM complex)
            nov[[i for i, f in zip(cand_idx, c.novel) if f]] = True
            an, bn = int((nov & iscv).sum()), int((nov & ~iscv).sum())
            orn, pn = fisher_exact([[an, bn], [cc, dd_]], alternative="greater") if an + bn else (np.nan, np.nan)
            cv_rows.append(dict(gene_set=name, n_clinvar_only_in_map=int((non & iscv).sum()), top_candidates=top_n,
                                clinvar_only_in_top=a, frac_top=a / top_n, frac_rest=cc / max(cc + dd_, 1),
                                odds_ratio=orr, P=p, novel_candidates=an + bn, clinvar_only_in_novel=an,
                                frac_novel=an / max(an + bn, 1), odds_ratio_novel=orn, P_novel=pn,
                                genes=", ".join(prots[top & iscv]), genes_novel=", ".join(prots[nov & iscv])))
        c.to_csv(f"{OUT}/candidates_{re.sub(r'[^A-Za-z0-9]+', '_', name).strip('_')}.tsv", sep="\t", index=False)
        cand_all.append(c)

    auc = pd.DataFrame(auc_rows).sort_values("auc_map", ascending=False)
    auc.to_csv(f"{OUT}/auc.tsv", sep="\t", index=False)
    cvv = pd.DataFrame(cv_rows).sort_values("P")
    from statsmodels.stats.multitest import multipletests   # BH across the disease classes tested (2026-11-23)
    cvv["q"] = multipletests(cvv.P, method="fdr_bh")[1]
    cvv["q_novel"] = multipletests(cvv.P_novel, method="fdr_bh")[1]
    cvv.to_csv(f"{OUT}/clinvar_validation.tsv", sep="\t", index=False)
    allc = pd.concat(cand_all)
    allc.to_csv(f"{OUT}/top_candidates.tsv", sep="\t", index=False)
    allc[allc.novel].to_csv(f"{OUT}/top_candidates_novel.tsv", sep="\t", index=False)
    nov = allc.groupby("gene_set").agg(top_candidates=("novel", "size"), novel=("novel", "sum"))
    nov["frac_complex_partner"] = 1 - nov.novel / nov.top_candidates
    nov.to_csv(f"{OUT}/novelty_summary.tsv", sep="\t")
    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(auc.round(3).to_string(index=False))
        print(cvv.drop(columns="genes").round(4).to_string(index=False))
        print(cvv[cvv.clinvar_only_in_top > 0][["gene_set", "genes", "genes_novel"]].to_string(index=False))
        print(nov.sort_values("frac_complex_partner").round(2).to_string())
    roc_rows = []                                                # ROC curves for the Supplementary figure
    for g, (yy, s, _) in roc_store.items():
        fpr, tpr, _ = roc_curve(yy, s)
        roc_rows.append(pd.DataFrame(dict(gene_set=g, fpr=fpr, tpr=tpr)))
    pd.concat(roc_rows).to_csv(f"{OUT}/roc_curves.tsv.gz", sep="\t", index=False)
    plot(auc, cvv, allc, roc_store)


def plot(auc, cvv, allc, roc_store):
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(180 * MM, 170 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], height_ratios=[1.1, 1], hspace=0.42, wspace=0.55)

    a = auc[auc.family == "Mendelian: disease group"].sort_values("auc_map")
    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(a))
    ax.barh(y, a.auc_map - 0.5, left=0.5, height=0.6, color="#184f95", label="proximity-map neighbours")
    ax.scatter(a.auc_component, y, s=12, color="#eb6834", zorder=3, label="neighbourhood (component) only")
    ax.scatter(a.auc_bait_count, y, s=12, marker="|", color=INK, zorder=3, label="bait-count bias")
    for yi, lo, hi in zip(y, a.auc_null_mean, a.auc_null_95):
        ax.plot([lo, hi], [yi, yi], color=MUTED, lw=2.5, alpha=0.6, solid_capstyle="butt")
    ax.axvline(0.5, color=MUTED, lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{g} ({n})" for g, n in zip(a.gene_set, a.n_genes)], fontsize=5.6, color=INK2)
    ax.set_xlim(0.35, 1)
    ax.set_xlabel("ROC AUC (recovering known disease genes)", fontsize=6, color=INK2)
    ax.xaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=2, labelsize=5.8, colors=INK2)
    h, l = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], color=MUTED, lw=2.5, alpha=0.6))
    l.append("matched random sets (mean-95%)")
    ax.legend(h, l, fontsize=5.2, frameon=False, loc="upper left", bbox_to_anchor=(-0.02, 1.16), ncol=2)
    ax.set_title("a  Map neighbours recover known disease genes", loc="left", fontsize=7, color=INK, pad=22)

    axr = fig.add_subplot(gs[0, 1])
    pick = [g for g in ["Mitochondrial disease", "Ciliopathy", "Bone marrow failure / ribosomopathy",
                        "Congenital disorder of glycosylation"] if g in roc_store]
    cols = ["#eb6834", "#e87ba4", "#008300", "#1baf7a"]
    for g, ccol in zip(pick, cols):
        yy, s, _ = roc_store[g]
        fpr, tpr, _ = roc_curve(yy, s)
        axr.plot(fpr, tpr, color=ccol, lw=1.2, label=f"{g} ({roc_auc_score(yy, s):.2f})")
    axr.plot([0, 1], [0, 1], color=MUTED, lw=0.5, ls="--")
    axr.set_xlabel("False positive rate", fontsize=6, color=INK2)
    axr.set_ylabel("True positive rate", fontsize=6, color=INK2)
    axr.legend(fontsize=5.2, frameon=False, loc="lower right")
    for sp in ("top", "right"):
        axr.spines[sp].set_visible(False)
    axr.tick_params(length=2, labelsize=5.8, colors=INK2)
    axr.set_title("b  ROC, examples", loc="left", fontsize=7, color=INK)

    axc = fig.add_subplot(gs[1, 0])
    v = cvv[cvv.n_clinvar_only_in_map >= 3].sort_values("odds_ratio")
    yv = np.arange(len(v))
    axc.barh(yv - 0.26, v.frac_top * 100, height=0.25, color="#184f95", label="top 1% candidates")
    axc.barh(yv, v.frac_novel * 100, height=0.25, color="#5b8fd0", label="novel candidates (no shared CORUM complex)")
    axc.barh(yv + 0.26, v.frac_rest * 100, height=0.25, color="#b3cbea", label="other proteins")
    xm = max(v.frac_top.max(), v.frac_novel.max(), v.frac_rest.max()) * 100
    for yi, (a_, n_, p_, an, nn_, pn) in enumerate(zip(v.clinvar_only_in_top, v.top_candidates, v.P,
                                                       v.clinvar_only_in_novel, v.novel_candidates, v.P_novel)):
        axc.text(xm * 1.03, yi, f"{a_}/{n_} P={p_:.1g} | novel {an}/{nn_} P={pn:.1g}", fontsize=4.8, color=INK2,
                 va="center")
    axc.set_yticks(yv)
    axc.set_yticklabels(v.gene_set, fontsize=5.6, color=INK2)
    axc.set_xlabel("% with a ClinVar pathogenic variant for the same disease\n(genes not in the OMIM set)",
                   fontsize=6, color=INK2)
    for sp in ("top", "right"):
        axc.spines[sp].set_visible(False)
    axc.tick_params(length=2, labelsize=5.8, colors=INK2)
    axc.legend(fontsize=5.0, frameon=False, loc="lower right")
    axc.set_title("c  Independent support for candidates", loc="left", fontsize=7, color=INK)

    axd = fig.add_subplot(gs[1, 1])
    axd.set_axis_off()
    axd.set_title("d  Top novel candidates (no shared CORUM complex)", loc="left", fontsize=7, color=INK)
    yy = 0.97
    for g in pick[:3]:
        c = allc[(allc.gene_set == g) & allc.novel].head(6)
        axd.text(0, yy, g, fontsize=5.8, color=INK, fontweight="bold", transform=axd.transAxes, va="top")
        yy -= 0.055
        for r in c.itertuples():
            flag = ("*" if r.poorly_characterised or r.no_UniProt_location else "") + \
                   ("  ClinVar" if getattr(r, "ClinVar_PLP_same_disease", False) else "")
            axd.text(0.02, yy, f"{r.protein}{flag}", fontsize=5.3, color=INK2, transform=axd.transAxes, va="top")
            axd.text(0.36, yy, f"{r.score:.2f}", fontsize=5.3, color=INK2, transform=axd.transAxes, va="top")
            axd.text(0.48, yy, ", ".join(str(r.known_disease_neighbours).split(", ")[:3]), fontsize=5.0,
                     color=INK2, transform=axd.transAxes, va="top")
            yy -= 0.05
        yy -= 0.02
    axd.text(0, yy, "* poorly characterised or no UniProt location; score = weighted share of 25 map neighbours\n"
             "that are known disease genes; right: closest known disease genes", fontsize=4.9, color=MUTED,
             transform=axd.transAxes, va="top")
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_disease_candidates.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
