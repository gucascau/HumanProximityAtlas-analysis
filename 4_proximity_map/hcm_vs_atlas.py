#!/usr/bin/env python3
"""Human Cell Map alone vs the integrated atlas, both evaluated against HPA imaging on the proteins they share.

Predictions (one coarse compartment per protein):
  Human Cell Map   HCM v1 NMF localization of each prey (MMF localization), mapped to the coarse classes; when a term
                   maps to more than one class, the first in proximity_map.COARSE order is used
  atlas            published proximity map (all projects, includes the HCM data), assigned proteins
  atlas w/o HCM    the map rebuilt without the HCM projects (sensitivity_without_HCM_projects)
Reference: HPA imaging (Enhanced/Supported/Approved; used by neither). Shared proteins = localized by HCM, assigned by
both atlas versions and annotated by HPA. Agreement, chance (the method's own predictions permuted: sum_c P(pred = c) x
P(c in HPA set)), lift = agreement - chance; paired bootstrap (proteins, 1,000) for differences from HCM. Also the
atlas on proteins HCM does not localize (coverage gain), and the atlas High + Medium tier vs HCM on the same proteins.
Output: Results/BaitInteractomes/integrated/hcm_vs_atlas/{summary.tsv, paired.tsv, summary.txt}
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402

OUT = f"{pm.IN}/hcm_vs_atlas"
C = pm.COARSE_NAMES


def first_class(text):
    s = pm.coarse_set(text)
    return next((c for c in C if c in s), None)


def stats(pred, truth):
    ok = np.array([p in t for p, t in zip(pred, truth)])
    chance = sum(np.mean(pred == c) * np.mean([c in t for t in truth]) for c in set(pred))
    return ok, chance


def main():
    os.makedirs(OUT, exist_ok=True)
    up, hpa, hcm = pm.load_annotations()
    atlas = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    nohcm = pd.read_csv(f"{pm.OUT}/sensitivity_without_HCM_projects/protein_localization_predictions.tsv",
                        sep="\t").set_index("protein")
    hcm_pred = pd.Series({g: first_class(t) for g, t in hcm["MMF localization"].items()}).dropna()
    hpa_set = {g: pm.coarse_set(t) for g, t in hpa.text.items()}
    hpa_set = {g: s for g, s in hpa_set.items() if s}
    ok_a = atlas.predicted_compartment.isin(C)
    ok_n = nohcm.predicted_compartment.isin(C)
    shared = sorted(set(hcm_pred.index) & set(atlas.index[ok_a]) & set(nohcm.index[ok_n]) & set(hpa_set))
    truth = [hpa_set[g] for g in shared]
    preds = {"Human Cell Map": hcm_pred.reindex(shared).values,
             "Integrated atlas": atlas.predicted_compartment.reindex(shared).values,
             "Integrated atlas without HCM data": nohcm.predicted_compartment.reindex(shared).values}
    rows, oks = [], {}
    for k, p in preds.items():
        ok, ch = stats(np.asarray(p, dtype=object), truth)
        oks[k] = (np.asarray(p, dtype=object), ok)
        rows.append(dict(set="shared proteins", predictor=k, n=len(shared), agreement=ok.mean(), chance=ch,
                         lift=ok.mean() - ch))
    # High+Medium tier of the atlas vs HCM on those proteins
    hm = [g for g in shared if atlas.loc[g, "confidence"] in ("High", "Medium")]
    for k, src in (("Human Cell Map", hcm_pred), ("Integrated atlas", atlas.predicted_compartment)):
        p = np.asarray(src.reindex(hm).values, dtype=object)
        ok, ch = stats(p, [hpa_set[g] for g in hm])
        rows.append(dict(set="shared, atlas High+Medium", predictor=k, n=len(hm), agreement=ok.mean(), chance=ch,
                         lift=ok.mean() - ch))
    # coverage gain: atlas proteins that HCM does not localize
    gain = sorted(set(atlas.index[ok_a]) & set(hpa_set) - set(hcm_pred.index))
    p = np.asarray(atlas.predicted_compartment.reindex(gain).values, dtype=object)
    ok, ch = stats(p, [hpa_set[g] for g in gain])
    rows.append(dict(set="atlas only (not localized by HCM)", predictor="Integrated atlas", n=len(gain),
                     agreement=ok.mean(), chance=ch, lift=ok.mean() - ch))
    summ = pd.DataFrame(rows)

    # paired bootstrap: lift(atlas) - lift(HCM) on shared proteins
    rng = np.random.default_rng(5)
    T = np.array([[c in t for c in C] for t in truth])
    ci = {c: i for i, c in enumerate(C)}

    def lift(pred, idx):
        pc = np.array([ci[x] for x in pred[idx]])
        ok = T[idx, pc]
        return ok.mean() - sum(np.mean(pc == c) * T[idx, c].mean() for c in range(len(C)))
    boots = [np.arange(len(shared))] + [rng.integers(0, len(shared), len(shared)) for _ in range(1000)]
    base = np.array([lift(oks["Human Cell Map"][0], ix) for ix in boots])
    prow = []
    for k in ("Integrated atlas", "Integrated atlas without HCM data"):
        d = np.array([lift(oks[k][0], ix) for ix in boots]) - base
        a = oks[k][1].astype(float) - oks["Human Cell Map"][1].astype(float)
        da = np.array([a[ix].mean() for ix in boots])
        prow.append(dict(predictor=k, n=len(shared), agreement_diff=da[0], agreement_lo=np.percentile(da[1:], 2.5),
                         agreement_hi=np.percentile(da[1:], 97.5), lift_diff=d[0], lift_lo=np.percentile(d[1:], 2.5),
                         lift_hi=np.percentile(d[1:], 97.5)))
    paired = pd.DataFrame(prow)
    cov = dict(hcm_localized=int(hcm_pred.size), atlas_assigned=int(ok_a.sum()),
               atlas_not_in_hcm=int(len(set(atlas.index[ok_a]) - set(hcm_pred.index))))
    summ.to_csv(f"{OUT}/summary.tsv", sep="\t", index=False)
    paired.to_csv(f"{OUT}/paired.tsv", sep="\t", index=False)
    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            print(cov, file=out)
            print(summ.round(3).to_string(index=False), file=out)
            print(paired.round(3).to_string(index=False), file=out)


if __name__ == "__main__":
    main()
