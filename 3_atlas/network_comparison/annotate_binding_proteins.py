#!/usr/bin/env python3
"""Annotate every bait -> binding-protein pair with support from the published networks.

References (Datasets/PublishedNetwork), all symbols mapped to current HGNC symbols (approved symbol,
else unique previous symbol, else unique alias; HuRI Ensembl gene IDs via HGNC):
  BioGRID 5.0.262   physical interactions; 'Proximity Label-MS' kept apart (BioGRID_PL) from the
                    other systems (BioGRID_nonPL); systems and number of publications recorded
  BioPlex 3.0       293T and HCT116 networks
  CORUM             bait and binding protein in the same human complex (complex names)
  HuRI              binary (Y2H) interactions
  HumanCellMap v1   SAINT BFDR <= HCM_BFDR; HCM_same_data = the comparison is PXD015530/PXD015531,
                    i.e. our reanalysis of the same raw data
  IntAct/IMEx       human-human, non-negative, not 'colocalization'; type 'proximity' or PL detection methods = IntAct_PL (processed/intact_human.tsv.gz
                    from extract_intact_human.py); proximity-labelling detection methods kept apart
support_category (first that applies):
  1 Known physical (non-PL)        BioGRID_nonPL / BioPlex / HuRI / IntAct_nonPL
  2 Co-complex (CORUM)
  3 Known by proximity labelling   BioGRID_PL / IntAct_PL / HumanCellMap (independent data)
  4 HumanCellMap same raw data only
  5 Novel                          no reference support
Validation: support rate of binding proteins vs proteins tested but not called in the same
comparisons (Fisher exact test per source), all comparisons included. For comparisons from the
Human Cell Map's own source data (PXD015530/31) a Human Cell Map match is not counted as support
(also not in n_sources / supporting_sources); it stays visible in HumanCellMap_same_data.
Inputs : Results/BaitInteractomes/integrated/binary/binding_proteins.tsv.gz (binding pairs) and
         integrated/long_results.tsv.gz (all tested proteins, for the validation)
Outputs: Results/BaitInteractomes/integrated/network_support/
  binding_proteins_annotated.tsv.gz   input rows + support columns
  pair_support.tsv.gz                 unique bait x binding protein with support columns
  support_summary.tsv, validation_vs_tested.tsv
Usage: python3 annotate_binding_proteins.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import gzip
import os
from collections import defaultdict

import pandas as pd
from scipy.stats import fisher_exact

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
PN = f"{B}/Datasets/PublishedNetwork"
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/network_support"
HGNC = f"{B}/Datasets/ProxLabelTest/HGNC/hgnc_complete_set.txt"
HCM_BFDR = 0.01
HCM_DATA = {"PXD015530", "PXD015531"}
ADJ_P, LOGFC = 0.05, 0.25
PL_METHODS = ("proximity", "biotin", "bioid", "apex")


def symbol_mapper():
    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "alias_symbol", "prev_symbol",
                                                        "ensembl_gene_id"]).fillna("")
    approved = set(h.symbol)
    prev, alias, ens = defaultdict(set), defaultdict(set), {}
    for r in h.itertuples():
        for p in filter(None, r.prev_symbol.split("|")):
            prev[p.upper()].add(r.symbol)
        for a in filter(None, r.alias_symbol.split("|")):
            alias[a.upper()].add(r.symbol)
        if r.ensembl_gene_id:
            ens[r.ensembl_gene_id] = r.symbol
    up = {s.upper(): s for s in approved}
    cache = {}

    def m(s):
        if s in cache:
            return cache[s]
        k = str(s).strip().upper()
        out = up.get(k) or (next(iter(prev[k])) if len(prev.get(k, ())) == 1 else None) \
            or (next(iter(alias[k])) if len(alias.get(k, ())) == 1 else None) or str(s).strip()
        cache[s] = out
        return out
    return m, ens


def key(a, b):
    return (a, b) if a <= b else (b, a)


def load_references(m, ens):
    ref = defaultdict(lambda: defaultdict(set))          # pair -> field -> values

    bg = pd.read_csv(f"{PN}/BioGRID/BIOGRID-ORGANISM-Homo_sapiens-5.0.262.tab3.txt", sep="\t", dtype=str,
                     usecols=["Official Symbol Interactor A", "Official Symbol Interactor B", "Experimental System",
                              "Experimental System Type", "Publication Source", "Organism ID Interactor A",
                              "Organism ID Interactor B"])
    bg = bg[(bg["Experimental System Type"] == "physical") & (bg["Organism ID Interactor A"] == "9606") &
            (bg["Organism ID Interactor B"] == "9606")]
    for a, b, sysn, pub in zip(bg["Official Symbol Interactor A"], bg["Official Symbol Interactor B"],
                               bg["Experimental System"], bg["Publication Source"]):
        k = key(m(a), m(b))
        ref[k]["BioGRID_systems"].add(sysn)
        ref[k]["BioGRID_pubs"].add(pub)
        ref[k]["BioGRID_PL" if sysn == "Proximity Label-MS" else "BioGRID_nonPL"].add(1)

    for f, tag in (("BioPlex_293T_Network_10K_Dec_2019.tsv", "BioPlex_293T"),
                   ("BioPlex_HCT116_Network_5.5K_Dec_2019.tsv", "BioPlex_HCT116")):
        d = pd.read_csv(f"{PN}/BioPlex/{f}", sep="\t", dtype=str, usecols=["SymbolA", "SymbolB"])
        for a, b in zip(d.SymbolA, d.SymbolB):
            ref[key(m(a), m(b))][tag].add(1)

    c = pd.read_csv(f"{PN}/CORUM/corum_humanComplexes.txt", sep="\t", dtype=str,
                    usecols=["complex_name", "subunits_gene_name"]).fillna("")
    for name, genes in zip(c.complex_name, c.subunits_gene_name):
        g = sorted({m(x) for x in genes.split(";") if x})
        if len(g) > 60:                      # very large assemblies would pair everything with everything
            continue
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                ref[(g[i], g[j])]["CORUM"].add(name)

    hu = pd.read_csv(f"{PN}/HuRI/HuRI.tsv", sep="\t", header=None, dtype=str)
    for a, b in zip(hu[0], hu[1]):
        if a in ens and b in ens:
            ref[key(ens[a], ens[b])]["HuRI"].add(1)

    s = pd.read_csv(f"{PN}/HumanCellMap_v1/saint-v1.txt", sep="\t", dtype=str, usecols=["Bait", "PreyGene", "BFDR"])
    s["BFDR"] = s.BFDR.astype(float)
    for a, b, q in zip(s.Bait, s.PreyGene, s.BFDR):
        if q <= HCM_BFDR:
            ref[key(m(a), m(b))]["HCM"].add(round(q, 4))

    ia = f"{PN}/processed/intact_human.tsv.gz"
    with gzip.open(ia, "rt") as fh:
        next(fh)
        for line in fh:
            a, b, meth, typ, pm = line.rstrip("\n").split("\t")
            if typ == "colocalization":
                continue
            k = key(m(a), m(b))
            pl = typ == "proximity" or any(w in meth.lower() for w in PL_METHODS)
            ref[k]["IntAct_PL" if pl else "IntAct_nonPL"].add(1)
            ref[k]["IntAct_methods"].add(meth)
    return ref


def support_columns(pairs, ref):
    """pairs: DataFrame with bait (HGNC), prey (HGNC), dataset -> support columns."""
    rows = []
    for bait, prey, pxd in zip(pairs.bait_hgnc, pairs.prey_hgnc, pairs.PXD):
        r = ref.get(key(bait, prey), {})
        hcm = bool(r.get("HCM"))
        same = hcm and pxd in HCM_DATA
        d = dict(BioGRID_nonPL=bool(r.get("BioGRID_nonPL")), BioGRID_PL=bool(r.get("BioGRID_PL")),
                 BioGRID_systems=";".join(sorted(r.get("BioGRID_systems", ()))),
                 BioGRID_n_publications=len(r.get("BioGRID_pubs", ())),
                 BioPlex_293T=bool(r.get("BioPlex_293T")), BioPlex_HCT116=bool(r.get("BioPlex_HCT116")),
                 CORUM=bool(r.get("CORUM")), CORUM_complexes=";".join(sorted(r.get("CORUM", ())))[:300],
                 HuRI=bool(r.get("HuRI")), HumanCellMap=hcm,
                 HumanCellMap_BFDR=min(r["HCM"]) if hcm else None, HumanCellMap_same_data=same,
                 IntAct_nonPL=bool(r.get("IntAct_nonPL")), IntAct_PL=bool(r.get("IntAct_PL")),
                 IntAct_methods=";".join(sorted(r.get("IntAct_methods", ())))[:300])
        nonpl = d["BioGRID_nonPL"] or d["BioPlex_293T"] or d["BioPlex_HCT116"] or d["HuRI"] or d["IntAct_nonPL"]
        pl = d["BioGRID_PL"] or d["IntAct_PL"] or (hcm and not same)
        d["support_category"] = ("1 Known physical (non-PL)" if nonpl else "2 Co-complex (CORUM)" if d["CORUM"]
                                 else "3 Known by proximity labelling" if pl
                                 else "4 HumanCellMap same raw data only" if same else "5 Novel")
        srcs = [s for s, v in (("BioGRID", d["BioGRID_nonPL"] or d["BioGRID_PL"]),
                               ("BioPlex", d["BioPlex_293T"] or d["BioPlex_HCT116"]), ("CORUM", d["CORUM"]),
                               ("HumanCellMap", hcm and not same), ("HuRI", d["HuRI"]),
                               ("IntAct", d["IntAct_nonPL"] or d["IntAct_PL"])) if v]
        d["supporting_sources"] = ";".join(srcs)
        d["n_sources"] = len(srcs)
        rows.append(d)
    return pd.DataFrame(rows, index=pairs.index)


def main():
    os.makedirs(OUT, exist_ok=True)
    m, ens = symbol_mapper()
    ref = load_references(m, ens)
    print(f"reference pairs: {len(ref)}")

    bind = pd.read_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t")
    bind["PXD"] = bind.comparison_id.str.split("|").str[1]
    bind["bait_hgnc"] = bind.bait_gene.map(m)
    bind["prey_hgnc"] = bind.prey.map(m)
    ann = pd.concat([bind, support_columns(bind, ref)], axis=1)
    ann.to_csv(f"{OUT}/binding_proteins_annotated.tsv.gz", sep="\t", index=False)

    uniq = ann.sort_values("Fused_Score", ascending=False).drop_duplicates(["bait_gene", "prey"])
    agg = ann.groupby(["bait_gene", "prey"]).agg(n_comparisons=("comparison_id", "size"),
                                                  projects=("PXD", lambda x: ";".join(sorted(set(x)))))
    uniq = uniq.drop(columns=["comparison_id", "PXD", "max_logFC", "FinaladjP_FisherCorrected", "Fused_Score",
                              "Confidence"]).join(agg, on=["bait_gene", "prey"])
    uniq.to_csv(f"{OUT}/pair_support.tsv.gz", sep="\t", index=False)

    cols = ["BioGRID_nonPL", "BioGRID_PL", "BioPlex_293T", "BioPlex_HCT116", "CORUM", "HuRI", "HumanCellMap",
            "IntAct_nonPL", "IntAct_PL"]
    summ = pd.concat([ann.support_category.value_counts().rename("comparison_pairs"),
                      uniq.support_category.value_counts().rename("unique_bait_prey_pairs")], axis=1)
    summ.loc["any source"] = [(ann.n_sources > 0).sum(), (uniq.n_sources > 0).sum()]
    for c in cols:
        summ.loc[c] = [ann[c].sum(), uniq[c].sum()]
    summ.to_csv(f"{OUT}/support_summary.tsv", sep="\t")

    # validation: binding vs tested-not-binding in the same comparisons
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.prey != long.bait_gene]
    long["binding"] = (long.FinaladjP_FisherCorrected <= ADJ_P) & (long.max_logFC > LOGFC) & (long.n_methods_hit >= MIN_METHODS)
    long["PXD"] = long.comparison_id.str.split("|").str[1]
    long["bait_hgnc"] = long.bait_gene.map(m)
    long["prey_hgnc"] = long.prey.map(m)
    sup = support_columns(long, ref)
    val = []
    sup.loc[sup.HumanCellMap_same_data, "HumanCellMap"] = False   # no credit for re-finding its own data
    for c in cols + ["any"]:
        s = sup.n_sources > 0 if c == "any" else sup[c]
        t = pd.crosstab(long.binding, s).reindex(index=[True, False], columns=[True, False], fill_value=0)
        orr, p = fisher_exact(t.values)
        val.append(dict(source=c, binding_supported=t.loc[True, True], binding_total=t.loc[True].sum(),
                        frac_binding=t.loc[True, True] / t.loc[True].sum(),
                        tested_not_binding_supported=t.loc[False, True], tested_not_binding_total=t.loc[False].sum(),
                        frac_not_binding=t.loc[False, True] / t.loc[False].sum(), odds_ratio=orr, P=p))
    val = pd.DataFrame(val)
    val.to_csv(f"{OUT}/validation_vs_tested.tsv", sep="\t", index=False)

    with pd.option_context("display.width", 220):
        print(summ.to_string())
        print("\nvalidation (all comparisons; Human Cell Map not counted for its own source data):")
        print(val.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
