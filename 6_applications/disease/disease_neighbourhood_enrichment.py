#!/usr/bin/env python3
"""Analysis 1: are disease gene sets enriched in proximity-map neighbourhoods?

Universe: the 7,133 proteins of the proximity map (proximity_map/protein_localization_predictions.tsv); unit = NMF
component (20 neighbourhoods, incl. the 2 low-specificity components) and coarse compartment.
Gene sets (Datasets/Annotations/DiseaseGenes):
  Mendelian (OMIM via HPO genes_to_disease, association MENDELIAN, OMIM diseases):
    - all Mendelian genes
    - organ system: top-level HPO category (child of HP:0000118) holding >= 25% of a disease's phenotype terms
      (>= 2 terms); a gene belongs to the category if any of its diseases does
    - disease groups by disease-name keywords (mitochondrial, ciliopathy, laminopathy/muscular dystrophy, ...)
  ClinVar: genes with >= 1 germline pathogenic / likely pathogenic variant with review status >= 1 star
  GWAS Catalog: genes mapped (MAPPED_GENE, genic SNPs only) at P < 5e-8, grouped by EFO parent category
  Cancer: COSMIC CGC v99 (OncoKB list flag) all / oncogene / TSG; IntOGen drivers
Test per component x gene set (sets with >= MIN_SET genes in the universe):
  Fisher exact (two-sided; odds ratio), BH within each family; plus logistic regression adjusting for
  log10(1 + baits binding), log10(1 + baits quantifying) and UniProt annotation score (study / abundance bias).
Significant: BH <= 0.05 for Fisher and adjusted P <= 0.05 with OR > 1.
Output: Results/BaitInteractomes/integrated/disease/ (gene_sets.tsv, enrichment_components.tsv,
enrichment_compartments.tsv) and figures/fig_disease_neighbourhoods.{pdf,png}
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import re
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as sm  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

B = _HPA_ROOT
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
OUT = f"{B}/Results/BaitInteractomes/integrated/disease"
FIG = f"{B}/Results/BaitInteractomes/figures"
DG = f"{B}/Datasets/Annotations/DiseaseGenes"
MIN_SET, GWAS_P, SYS_FRAC = 15, 5e-8, 0.25
MM = 1 / 25.4
INK, INK2, MUTED = "#2b2a27", "#52514e", "#8a8983"

DISEASE_GROUPS = {
    "Mitochondrial disease": r"mitochondrial|oxidative phosphorylation|complex [ivx]+ deficiency|leigh|melas|"
                             r"coenzyme q10",
    "Ciliopathy": r"joubert|bardet-biedl|nephronophthisis|meckel|ciliary dyskinesia|short-rib|orofaciodigital|"
                  r"senior-loken|cranioectodermal",
    "Muscular dystrophy / myopathy": r"muscular dystrophy|myopathy|emery-dreifuss",
    "Cardiomyopathy": r"cardiomyopathy",
    "ALS / frontotemporal dementia": r"amyotrophic lateral sclerosis|frontotemporal dementia",
    "Peroxisomal disorder": r"peroxisom|zellweger",
    "Congenital disorder of glycosylation": r"congenital disorder of glycosylation",
    "Charcot-Marie-Tooth / neuropathy": r"charcot-marie-tooth|hereditary motor|sensory and autonomic neuropathy",
    "Spinocerebellar ataxia": r"spinocerebellar ataxia",
    "Intellectual disability (NDD)": r"intellectual developmental disorder|mental retardation",
    "Epileptic encephalopathy": r"epileptic encephalopathy",
    "Lysosomal storage disease": r"lysosomal|mucopolysaccharidosis|lipofuscinosis|niemann-pick|gangliosidosis",
    "Bone marrow failure / ribosomopathy": r"diamond-blackfan|dyskeratosis congenita|shwachman|fanconi anemia",
    "Immunodeficiency": r"immunodeficiency",
    "Retinal dystrophy": r"retinitis pigmentosa|cone-rod|leber congenital|retinal dystrophy",
    "Hearing loss": r"deafness",
}
GWAS_PARENTS = ["Cancer", "Neurological disorder", "Cardiovascular disease", "Immune system disorder",
                "Digestive system disorder", "Metabolic disorder", "Lipid or lipoprotein measurement",
                "Hematological measurement"]


def hpo_top_level():
    parents, names, cur = defaultdict(set), {}, None
    for line in open(f"{DG}/OMIM_HPO/hp.obo"):
        line = line.strip()
        if line.startswith("id: HP:"):
            cur = line[4:]
        elif line.startswith("name: ") and cur:
            names[cur] = line[6:]
        elif line.startswith("is_a: ") and cur:
            parents[cur].add(line[6:16])
        elif line == "[Term]":
            cur = None
    tops = {t for t, p in parents.items() if "HP:0000118" in p}
    memo = {}

    def top(t):
        if t in memo:
            return memo[t]
        if t in tops:
            memo[t] = {t}
            return memo[t]
        memo[t] = set()
        res = set()
        for p in parents.get(t, ()):
            res |= top(p)
        memo[t] = res
        return res
    return top, {t: names[t].replace("Abnormality of the ", "").replace("Abnormality of ", "") for t in tops}


def gene_sets(universe):
    sets = {}
    g2d = pd.read_csv(f"{DG}/OMIM_HPO/genes_to_disease.txt", sep="\t")
    g2d = g2d[(g2d.association_type == "MENDELIAN") & g2d.disease_id.str.startswith("OMIM")]
    sets[("Mendelian (OMIM)", "All Mendelian disease genes")] = set(g2d.gene_symbol)
    hpoa = pd.read_csv(f"{DG}/OMIM_HPO/phenotype.hpoa", sep="\t", comment="#", dtype=str)
    hpoa = hpoa[(hpoa.aspect == "P") & hpoa.qualifier.isna() & hpoa.database_id.str.startswith("OMIM")]
    top, topname = hpo_top_level()
    dis_sys = defaultdict(set)
    for dis, g in hpoa.groupby("database_id"):
        terms = set(g.hpo_id)
        if len(terms) < 2:
            continue
        cnt = defaultdict(int)
        for t in terms:
            for s in top(t):
                cnt[s] += 1
        for s, c in cnt.items():
            if c / len(terms) >= SYS_FRAC:
                dis_sys[dis].add(topname[s])
    sysg = defaultdict(set)
    for r in g2d.itertuples():
        for s in dis_sys.get(r.disease_id, ()):
            sysg[s].add(r.gene_symbol)
    for s, gs in sysg.items():
        sets[("Mendelian: organ system", s[0].upper() + s[1:])] = gs
    names = hpoa.drop_duplicates("database_id").set_index("database_id").disease_name.str.lower()
    g2d = g2d.assign(name=g2d.disease_id.map(names).fillna(""))
    for grp, rx in DISEASE_GROUPS.items():
        sets[("Mendelian: disease group", grp)] = set(g2d[g2d.name.str.contains(rx, regex=True)].gene_symbol)

    cv = pd.read_csv(f"{DG}/ClinVar/variant_summary.txt.gz", sep="\t", low_memory=False,
                     usecols=["GeneSymbol", "ClinSigSimple", "ReviewStatus", "OriginSimple", "Assembly"])
    cv = cv[(cv.Assembly == "GRCh38") & (cv.ClinSigSimple == 1) & cv.OriginSimple.str.contains("germline", na=False)
            & ~cv.ReviewStatus.str.contains("no assertion|no classification|no interpretation", na=False)]
    sets[("ClinVar", "Germline P/LP (>= 1 star)")] = set(cv.GeneSymbol.str.split(";").explode())

    gw = pd.read_csv(f"{DG}/GWAS/gwas-catalog-download-associations-alt-full.tsv", sep="\t", low_memory=False,
                     usecols=["MAPPED_GENE", "P-VALUE", "MAPPED_TRAIT_URI", "INTERGENIC"])
    gw = gw[(pd.to_numeric(gw["P-VALUE"], errors="coerce") < GWAS_P) & gw.MAPPED_GENE.notna()
            & ~gw.MAPPED_GENE.astype(str).str.contains(" - ", regex=False)]
    gw = gw.assign(gene=gw.MAPPED_GENE.str.split(r",\s*")).explode("gene")
    gw = gw.assign(uri=gw.MAPPED_TRAIT_URI.str.split(r",\s*")).explode("uri")
    efo = pd.read_csv(f"{DG}/GWAS/gwas-efo-trait-mappings.tsv", sep="\t")
    uri2par = efo.groupby("EFO URI")["Parent term"].agg(set)
    gw["parents"] = gw.uri.map(uri2par)
    gw = gw.dropna(subset=["parents"]).explode("parents")
    sets[("GWAS (P < 5e-8)", "All GWAS genes")] = set(gw.gene)
    for p in GWAS_PARENTS:
        sets[("GWAS (P < 5e-8)", p)] = set(gw[gw.parents == p].gene)

    ok = pd.read_csv(f"{DG}/Cancer/oncokb_cancerGeneList.txt", sep="\t")
    cgc = ok[ok["COSMIC CGC (v99)"] == "Yes"]
    sets[("Cancer", "COSMIC CGC (all)")] = set(cgc["Hugo Symbol"])
    sets[("Cancer", "CGC oncogene")] = set(cgc[cgc["Gene Type"].str.contains("ONCOGENE", na=False)]["Hugo Symbol"])
    sets[("Cancer", "CGC tumour suppressor")] = set(cgc[cgc["Gene Type"].str.contains("TSG", na=False)]["Hugo Symbol"])
    io = pd.read_csv(f"{DG}/Cancer/2024-06-18_IntOGen-Drivers/Compendium_Cancer_Genes.tsv", sep="\t")
    sets[("Cancer", "IntOGen drivers")] = set(io.SYMBOL)
    return {k: v & universe for k, v in sets.items()}, {k: len(v) for k, v in sets.items()}


def test(units, d, sets, cov):
    rows = []
    X0 = cov.values
    for (fam, name), gs in sets.items():
        if len(gs) < MIN_SET:
            continue
        y = d.protein.isin(gs).values.astype(int)
        for u in units.unique():
            inu = (units == u).values
            a, b = int((y & inu).sum()), int(inu.sum() - (y & inu).sum())
            c, e = int((y & ~inu).sum()), int((~inu).sum() - (y & ~inu).sum())
            orr, p = fisher_exact([[a, b], [c, e]])
            try:
                X = sm.add_constant(np.column_stack([inu.astype(float), X0]))
                m = sm.GLM(y, X, family=sm.families.Binomial()).fit()      # IRLS: more robust than Logit/Newton
                aor, ap = float(np.exp(m.params[1])), float(m.pvalues[1])
                if not np.isfinite(ap):
                    raise ValueError("no convergence")
            except Exception:
                aor, ap = np.nan, np.nan
            rows.append(dict(family=fam, gene_set=name, unit=u, n_unit=int(inu.sum()), n_set=len(gs), overlap=a,
                             expected=round(inu.sum() * len(gs) / len(d), 2), odds_ratio=orr, P=p,
                             adj_odds_ratio=aor, adj_P=ap,
                             genes=", ".join(sorted(d.protein[(y == 1) & inu]))))
    r = pd.DataFrame(rows)
    r["BH"] = r.groupby("family").P.transform(lambda x: multipletests(x, method="fdr_bh")[1])
    r["adj_BH"] = r.groupby("family").adj_P.transform(lambda x: multipletests(x.fillna(1), method="fdr_bh")[1])
    r["significant"] = (r.BH <= 0.05) & (r.adj_P <= 0.05) & (r.odds_ratio > 1)
    return r


def main():
    os.makedirs(OUT, exist_ok=True)
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t", keep_default_na=False, na_values=[""])
    comps = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t")
    universe = set(d.protein)
    sets, full = gene_sets(universe)
    gs_rows = [dict(family=f, gene_set=n, n_genes_total=full[(f, n)], n_in_map=len(g), genes=", ".join(sorted(g)))
               for (f, n), g in sets.items()]
    pd.DataFrame(gs_rows).to_csv(f"{OUT}/gene_sets.tsv", sep="\t", index=False)
    print(pd.DataFrame(gs_rows)[["family", "gene_set", "n_genes_total", "n_in_map"]].to_string(index=False))

    cov = pd.DataFrame(dict(nb=np.log10(1 + d.n_baits_binding), nq=np.log10(1 + d.n_baits_quantified.fillna(0)),
                            ann=d.uniprot_annotation_score.fillna(d.uniprot_annotation_score.median())))
    lab = dict(zip(comps.component, comps.neighbourhood))
    r = test(d.component.map(lambda c: f"{c} {lab[c]}"), d, sets, cov)
    r.to_csv(f"{OUT}/enrichment_components.tsv", sep="\t", index=False)
    rc = test(d.predicted_compartment, d, sets, cov)
    rc.to_csv(f"{OUT}/enrichment_compartments.tsv", sep="\t", index=False)
    sig = r[r.significant].sort_values(["family", "gene_set", "odds_ratio"], ascending=[True, True, False])
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(sig[["gene_set", "unit", "overlap", "expected", "odds_ratio", "adj_odds_ratio", "BH", "genes"]]
              .round(3).to_string(index=False))
    print(f"significant component x gene-set pairs: {len(sig)} of {len(r)}")
    plot(r, comps, d)


def plot(r, comps, d):
    """Heatmap: gene sets (grouped, family header rows) x neighbourhoods (grouped by compartment).
    Colour: continuity-corrected log2 odds ratio (0.5 added to each cell, so empty small cells are not saturated);
    dot = significant (BH <= 0.05 and covariate-adjusted P <= 0.05, OR > 1). 'All GWAS genes' (85% of the map) and
    organ systems / disease groups without any significant neighbourhood are left out of the figure (all in tables)."""
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    corder = ["Mitochondrion", "ER / nuclear envelope", "Golgi", "Endosome / lysosome / vesicle",
              "Plasma membrane / junction", "Cytoskeleton / centrosome", "Cytosol / RNA granules", "Nucleolus",
              "Nucleus", "No prediction (low specificity)"]
    comps = comps.assign(o=comps.compartment.map({c: i for i, c in enumerate(corder)}))
    comps = comps.sort_values(["o", "component"])
    cols = [f"{c} {n}" for c, n in zip(comps.component, comps.neighbourhood)]
    fams = [("Mendelian (OMIM)", "Mendelian, all"), ("Mendelian: organ system", "Mendelian, organ system"),
            ("Mendelian: disease group", "Mendelian, disease group"), ("ClinVar", "ClinVar"),
            ("GWAS (P < 5e-8)", "GWAS (P < 5e-8)"), ("Cancer", "Cancer genes")]
    rows = []                                    # (family, gene_set) or (family label, None) for header rows
    for f, flab in fams:
        sub = r[(r.family == f) & (r.gene_set != "All GWAS genes")]
        keep = sub.groupby("gene_set").significant.any()
        names = [g for g in keep.index if keep[g] or f in ("Mendelian (OMIM)", "ClinVar", "GWAS (P < 5e-8)", "Cancer")]
        names = sorted(names, key=lambda g: -sub[sub.gene_set == g].odds_ratio.max())
        if names:
            rows.append((flab, None))
            rows += [(f, g) for g in names]
    a = r.overlap
    b = r.n_unit - r.overlap
    c = r.n_set - r.overlap
    dd = len(d) - r.n_unit - r.n_set + r.overlap
    r = r.assign(lor_cc=np.log2((a + 0.5) * (dd + 0.5) / ((b + 0.5) * (c + 0.5))))
    idx = r.set_index(["family", "gene_set", "unit"])
    lor = np.full((len(rows), len(cols)), np.nan)
    sig = np.zeros_like(lor, dtype=bool)
    for i, (f, g) in enumerate(rows):
        if g is None:
            continue
        for j, cc in enumerate(cols):
            if (f, g, cc) in idx.index:
                x = idx.loc[(f, g, cc)]
                lor[i, j] = x.lor_cc
                sig[i, j] = bool(x.significant)
    nset = r.drop_duplicates(["family", "gene_set"]).set_index(["family", "gene_set"]).n_set
    fig, ax = plt.subplots(figsize=(180 * MM, (0.36 * len(rows) + 62) * MM))
    cmap = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efea", "#eb6834"])
    cmap.set_bad("white")
    hm = ax.imshow(np.ma.masked_invalid(np.clip(lor, -3, 3)), aspect="auto", cmap=cmap, vmin=-3, vmax=3,
                   interpolation="nearest")
    yy, xx = np.where(sig)
    ax.scatter(xx, yy, s=6, color=INK, marker="o", lw=0)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=55, ha="right", fontsize=5.4, color=INK2)
    ax.set_yticks(range(len(rows)))
    labels = []
    for f, g in rows:
        labels.append(f if g is None else f"{g} ({nset[(f, g)]})")
    ax.set_yticklabels(labels, fontsize=5.4, color=INK2)
    for t, (f, g) in zip(ax.get_yticklabels(), rows):
        if g is None:
            t.set_fontweight("bold")
            t.set_color(INK)
            t.set_fontsize(5.8)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    prevc = None
    for j, cc in enumerate(comps.compartment):
        if cc != prevc and j:
            ax.axvline(j - 0.5, color="white", lw=1.4)
        prevc = cc
    cb = fig.colorbar(hm, ax=ax, fraction=0.025, pad=0.015, shrink=0.35, anchor=(0, 1))
    cb.set_label("log2 odds ratio", fontsize=5.8, color=INK2)
    cb.ax.tick_params(labelsize=5.4, length=2)
    cb.outline.set_visible(False)
    ax.set_title(f"Disease gene sets across the {len(cols)} proximity neighbourhoods ({len(d):,} proteins)\n"
                 "dot: BH <= 0.05 and significant after adjusting for baits binding / quantifying and annotation score",
                 loc="left", fontsize=6.3, color=INK)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_disease_neighbourhoods.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
