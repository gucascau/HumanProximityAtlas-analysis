#!/usr/bin/env python3
"""Uniform reanalysis vs the authors' own hit lists.

Projects whose publication (Datasets/Annotations/project_pmids.tsv) has BioGRID 'Proximity Label-MS'
records for the project's bait genes. Authors' hits = BioGRID Proximity Label-MS interactions from that
PMID in which the bait is the bait (Interactor A; symbols mapped to HGNC). Records in which our bait is only
the prey of another bait (e.g. the 14-3-3 baits of PXD033756's paper) are not the authors' list for this bait
and are not used (2026-12-23). Reanalysis, per project x bait gene (QC-passing comparisons,
gene level): binding = adj. P <= 0.05 and logFC > 0.25 in any of the bait's comparisons in the project;
quantified = present in any of them.
Authors' hits are split into: recovered (we call binding) | missed (we quantify, not called) |
not detected (not quantified in our reanalysis). Our binding proteins not reported by the authors are
'new in reanalysis'. Independent support (non-PL physical evidence: BioGRID non-PL, BioPlex, HuRI,
IntAct non-PL; or CORUM) is compared across recovered, missed, new and tested-not-binding proteins.
Output: Results/BaitInteractomes/integrated/author_comparison/
  author_comparison_pairs.tsv.gz, author_comparison_by_bait.tsv, author_comparison_by_project.tsv,
  author_comparison_support.tsv
Usage: python3 compare_to_authors.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import annotate_binding_proteins as ab  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/author_comparison"
BG = f"{B}/Datasets/PublishedNetwork/BioGRID/BIOGRID-ORGANISM-Homo_sapiens-5.0.262.tab3.txt"
DROP = {"PXD058982"}


def main():
    os.makedirs(OUT, exist_ok=True)
    m, ens = ab.symbol_mapper()
    ref = ab.load_references(m, ens)
    pmf = f"{IN}/annotation/project_pmids_curated.tsv"   # 2026-12-23: authors' curated PMIDs (curate_project_pmids.py)
    pm = pd.read_csv(pmf if os.path.exists(pmf) else f"{B}/Datasets/Annotations/project_pmids.tsv", sep="\t", dtype=str)
    pm = pm[(pm.n_biogrid_bait_records.astype(int) > 0) & pm.biogrid_systems.str.contains("Proximity Label-MS", na=False)]
    pm = pm[~pm.PXD.isin(DROP)]

    bg = pd.read_csv(BG, sep="\t", dtype=str, usecols=["Official Symbol Interactor A", "Official Symbol Interactor B",
                                                         "Experimental System", "Publication Source"])
    bg = bg[(bg["Experimental System"] == "Proximity Label-MS")]
    bg["pmid"] = bg["Publication Source"].str.replace("PUBMED:", "", regex=False)
    bg = bg[bg.pmid.isin(set(pm.pmid))]
    bg["a"], bg["b"] = bg["Official Symbol Interactor A"].map(m), bg["Official Symbol Interactor B"].map(m)

    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").set_index("comparison_id")
    summ = summ[summ.PXD_ID.isin(set(pm.PXD))]
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit",
                                "Fused_Score"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene)].copy()
    long["PXD"] = long.comparison_id.map(summ.PXD_ID)
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    long["bait_h"], long["prey_h"] = long.bait_gene.map(m), long.prey.map(m)
    ours = long.groupby(["PXD", "bait_h", "prey_h"]).agg(bind=("bind", "max"), best_logFC=("max_logFC", "max"),
                                                         best_adjP=("FinaladjP_FisherCorrected", "min"),
                                                         best_Fused=("Fused_Score", "max")).reset_index()

    rows = []
    for r in pm.itertuples():
        a = bg[bg.pmid == r.pmid]
        for bait in sorted(ours.loc[ours.PXD == r.PXD, "bait_h"].unique()):
            auth = set(a.loc[a.a == bait, "b"]) - {bait}      # BioGRID Proximity Label-MS: Interactor A = bait
            if not auth:
                continue
            o = ours[(ours.PXD == r.PXD) & (ours.bait_h == bait)].set_index("prey_h")
            bound, tested = set(o.index[o.bind]), set(o.index)
            for p in auth | bound:
                st = ("recovered" if p in auth and p in bound else "missed (quantified, not called)" if p in auth and p in tested
                      else "not detected in reanalysis" if p in auth else "new in reanalysis")
                rows.append(dict(PXD=r.PXD, pmid=r.pmid, bait_gene=bait, prey=p, status=st,
                                 best_logFC=o.best_logFC.get(p), best_adjP=o.best_adjP.get(p), best_Fused=o.best_Fused.get(p)))
            for p in tested - bound - auth:                     # background for the support comparison
                rows.append(dict(PXD=r.PXD, pmid=r.pmid, bait_gene=bait, prey=p, status="tested, not binding (neither)",
                                 best_logFC=o.best_logFC.get(p), best_adjP=o.best_adjP.get(p), best_Fused=o.best_Fused.get(p)))
    d = pd.DataFrame(rows)
    sup = ab.support_columns(d.rename(columns={"bait_gene": "bait_hgnc", "prey": "prey_hgnc"}).assign(PXD=d.PXD), ref)
    d["independent_support"] = sup.support_category.str.startswith(("1", "2"))
    d["support_category"] = sup.support_category
    d["supporting_sources"] = sup.supporting_sources
    main_status = d[d.status != "tested, not binding (neither)"]
    main_status.to_csv(f"{OUT}/author_comparison_pairs.tsv.gz", sep="\t", index=False)

    def tally(x):
        c = x.status.value_counts()
        rec, mis, nd, new = (c.get(k, 0) for k in ("recovered", "missed (quantified, not called)",
                                                    "not detected in reanalysis", "new in reanalysis"))
        auth = rec + mis + nd
        return pd.Series(dict(author_hits=auth, recovered=rec, missed=mis, not_detected=nd, new_in_reanalysis=new,
                              our_binding=rec + new, recall=rec / auth if auth else np.nan,
                              recall_of_quantified=rec / (rec + mis) if rec + mis else np.nan,
                              frac_ours_reported=rec / (rec + new) if rec + new else np.nan))
    by_bait = main_status.groupby(["PXD", "pmid", "bait_gene"]).apply(tally, include_groups=False).reset_index()
    by_bait.to_csv(f"{OUT}/author_comparison_by_bait.tsv", sep="\t", index=False)
    by_proj = main_status.groupby(["PXD", "pmid"]).apply(tally, include_groups=False).reset_index()
    by_proj.insert(2, "n_baits", by_proj.PXD.map(by_bait.groupby("PXD").size()))
    by_proj = by_proj.sort_values("author_hits", ascending=False)
    by_proj.to_csv(f"{OUT}/author_comparison_by_project.tsv", sep="\t", index=False)

    order = ["recovered", "new in reanalysis", "missed (quantified, not called)", "not detected in reanalysis",
             "tested, not binding (neither)"]
    bgd = d[d.status == "tested, not binding (neither)"].independent_support
    srows = []
    for s in order:
        x = d.loc[d.status == s, "independent_support"]
        o, p = (fisher_exact([[x.sum(), len(x) - x.sum()], [bgd.sum(), len(bgd) - bgd.sum()]])
                if s != order[-1] else (np.nan, np.nan))
        srows.append(dict(status=s, n_pairs=len(x), independent_support=x.mean(), odds_ratio_vs_background=o, P=p))
    sup_t = pd.DataFrame(srows)
    sup_t.to_csv(f"{OUT}/author_comparison_support.tsv", sep="\t", index=False)

    tot = tally(main_status)
    print(f"projects: {main_status.PXD.nunique()} ({main_status.pmid.nunique()} papers); project x bait: {len(by_bait)}")
    print(tot.round(3).to_string())
    print(f"median per bait: recall {by_bait.recall.median():.2f}, recall of quantified {by_bait.recall_of_quantified.median():.2f}, "
          f"share of our binding proteins reported by authors {by_bait.frac_ours_reported.median():.2f}")
    with pd.option_context("display.width", 220):
        print(by_proj.round(2).to_string(index=False))
        print(sup_t.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
