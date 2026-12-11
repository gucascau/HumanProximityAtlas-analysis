#!/usr/bin/env python3
"""B4 - enrichment of atlas neighbourhood pairs among the most strongly co-varying protein pairs in the human pan-tissue /
pan-cancer proteome (Yue et al., Nature 2026; PXD063370). Complements the all-pairs AUROC of tphp_atlas_analysis.py (B1).

Same processing as B1 "within": samples of a set (healthy adult N, fetal F, tumour T, paired non-tumour NT); proteins on
the atlas map with a compartment and quantified in >= 70% of the set's samples; each protein centred within tissue type
(N, F) or cancer type (T, NT); Pearson correlation between proteins.
For the top fraction f of pairs by correlation (10%, 5%, 1%, 0.5%, 0.1%): share of pairs in the same group vs the share
among all pairs -> fold enrichment. Groups:
  atlas neighbourhood (all assigned proteins; and pairs of two High / Medium / Low confidence proteins, base = all pairs
  of that tier), atlas compartment, UniProt compartment (pairs of two proteins with a UniProt location, any shared
  compartment), CORUM complex (human complexes with 2-50 subunits on the map; upper reference: complex subunits are
  co-regulated stoichiometrically); and the atlas neighbourhood after removing all pairs from the same CORUM complex
  (base = all non-CORUM pairs; the top fraction is taken over all pairs).
Output: Results/TissueProteomePXD063370/B4_top_pair_enrichment.tsv
Usage: python3 -I tphp_top_pairs.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tphp_atlas_analysis as t  # noqa: E402

CORUM = _HPA_ROOT + "/Datasets/PublishedNetwork/CORUM/corum_humanComplexes.txt"
FRACS = [0.10, 0.05, 0.01, 0.005, 0.001]


def corum_mask(genes, iu):
    idx = {g: i for i, g in enumerate(genes)}
    n = len(genes)
    keys = set()
    cor = pd.read_csv(CORUM, sep="\t", usecols=["subunits_gene_name"])
    for s in cor.subunits_gene_name.dropna():
        g = sorted({idx[x] for x in s.split(";") if x in idx})
        if 2 <= len(g) <= 50:
            for a in range(len(g)):
                for b in range(a + 1, len(g)):
                    keys.add(g[a] * n + g[b])
    return np.isin(iu[0].astype(np.int64) * n + iu[1], np.fromiter(keys, dtype=np.int64))


def main():
    atlas, info, lx, _ = t.load()
    assigned = atlas[atlas.confidence.isin(t.TIERS)]
    st, tissue, cancer = info["sample type"], info["adjusted major tissue type"], info["cancer abbr"]
    rows = []
    for code, name, grp in (("N", "healthy adult", tissue), ("F", "fetal", tissue), ("T", "tumour", cancer),
                            ("NT", "paired non-tumour", cancer)):
        cols = st.index[st == code]
        d = lx[cols].loc[lambda v: v.index.isin(assigned.index)]
        d = d[d.notna().mean(axis=1) >= 0.7]
        d = d.T.groupby(grp.reindex(d.columns).values).transform(lambda v: v - v.mean()).T
        z = d.sub(d.mean(axis=1), axis=0).div(d.std(axis=1), axis=0).fillna(0)
        C = np.corrcoef(z.values)
        iu = np.triu_indices(len(z), 1)
        c = C[iu]
        del C
        nb = assigned.component_label.reindex(z.index).values
        cp = assigned.predicted_compartment.reindex(z.index).values
        tier = assigned.confidence.reindex(z.index).values
        ups = atlas.up_set.reindex(z.index).values
        has_up = np.array([len(s) > 0 for s in ups])
        up_pair = has_up[iu[0]] & has_up[iu[1]]
        same_up = np.zeros(len(c), bool)
        w = np.where(up_pair)[0]
        same_up[w] = [bool(ups[i] & ups[j]) for i, j in zip(iu[0][w], iu[1][w])]
        cm = corum_mask(list(z.index), iu)
        groups = {"Atlas neighbourhood": (nb[iu[0]] == nb[iu[1]], None),
                  "Atlas neighbourhood, CORUM complex pairs removed": (nb[iu[0]] == nb[iu[1]], ~cm),
                  "Atlas compartment": (cp[iu[0]] == cp[iu[1]], None),
                  "UniProt compartment": (same_up, up_pair),
                  "CORUM complex": (cm, None)}
        for tr in t.TIERS:
            groups[f"Atlas neighbourhood, {tr}"] = (nb[iu[0]] == nb[iu[1]], (tier[iu[0]] == tr) & (tier[iu[1]] == tr))
        order = np.argsort(-c)
        for gname, (hit, base) in groups.items():
            b = np.ones(len(c), bool) if base is None else base
            share_all = hit[b].mean()
            for f in FRACS:
                top = np.zeros(len(c), bool)
                top[order[:int(round(f * len(c)))]] = True
                tb = top & b
                share = hit[tb].mean() if tb.any() else np.nan
                rows.append(dict(set=name, samples=len(cols), proteins=len(z), group=gname, top_fraction=f,
                                 pairs_in_base=int(b.sum()), top_pairs=int(tb.sum()), share_top=share,
                                 share_all=share_all, fold=share / share_all))
        print(name, "done", len(z), "proteins")
    out = pd.DataFrame(rows)
    out.to_csv(f"{t.OUT}/B4_top_pair_enrichment.tsv", sep="\t", index=False)
    print(out[out.top_fraction.isin([0.01, 0.001])].pivot_table(index=["group"], columns=["set", "top_fraction"],
                                                                 values="fold").round(1).to_string())


if __name__ == "__main__":
    main()
