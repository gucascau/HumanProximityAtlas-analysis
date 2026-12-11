#!/usr/bin/env python3
"""Details for the Fig. 4 integration text (2026-12-08).

1. Integration gain (Fig. 4c), chance-corrected: for NMF in the setting without the Human Cell Map projects, the paired
   difference integrated - best single project on the same proteins, as raw agreement (as in Fig. 4c) and as lift =
   agreement - chance (chance = the source's own predictions permuted, analytic: sum_c P(pred = c) P(c in truth));
   1,000 paired bootstrap resamples of proteins, the chance term recomputed in every resample.
2. Coverage beyond the Human Cell Map: high- or medium-confidence atlas proteins not in the Human Cell Map (the 1,820 of
   Extended Data Fig. 8b), agreement with HPA imaging (Enhanced/Supported/Approved) where annotated; chance as above;
   bootstrap CI. Also the all-tier set used in Fig. 4f for reference.
Inputs: integrated/method_benchmark/{predictions_integrated_noHCM,predictions_single_projects}.tsv.gz (method_benchmark.py),
        proximity map predictions. Output: integrated/integration_gain_details/summary.tsv (+ printed)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import method_benchmark as mb  # noqa: E402
import proximity_map as pm  # noqa: E402

OUT = f"{pm.IN}/integration_gain_details"
N_BOOT = 1000


def chance(pred, truthsets):
    pred = np.asarray(pred, dtype=object)
    return sum(np.mean(pred == c) * np.mean([c in t for t in truthsets]) for c in set(pred) - {None})


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(11)
    up, hpa, hcm = pm.load_annotations()
    integ = pd.read_csv(f"{mb.OUT}/predictions_integrated_noHCM.tsv.gz", sep="\t")
    sp = pd.read_csv(f"{mb.OUT}/predictions_single_projects.tsv.gz", sep="\t")
    proj = set(sp.project) | set(integ.get("project", pd.Series(dtype=str)))
    proj = {p for p in proj if p not in mb.HCM_PROJ}
    best = mb.best_single(sp, proj)
    bs_ = best[best.method == "nmf"]
    it = integ[(integ.method == "nmf") & integ.protein.isin(bs_.protein)]
    common = set(bs_.protein) & set(it.protein)
    truths = {"Human Cell Map": lambda g: pm.coarse_set(hcm["MMF localization"].get(g)),
              "HPA imaging": lambda g: pm.coarse_set(hpa.text.get(g))}
    rows = []
    for ref, tf in truths.items():
        truth = {g: tf(g) for g in common}
        prots = np.array(sorted(g for g in common if truth[g]))
        ts = [truth[g] for g in prots]
        ps = bs_.set_index("protein").reindex(prots).pred.values.astype(object)
        pi = it.set_index("protein").reindex(prots).pred.values.astype(object)
        a = np.array([bool(p) and p in t for p, t in zip(ps, ts)], float)
        z = np.array([bool(p) and p in t for p, t in zip(pi, ts)], float)
        raw = z.mean() - a.mean()
        lift = (z.mean() - chance(pi, ts)) - (a.mean() - chance(ps, ts))
        braw, blift = [], []
        for _ in range(N_BOOT):
            ix = rng.integers(0, len(prots), len(prots))
            tt = [ts[i] for i in ix]
            braw.append(z[ix].mean() - a[ix].mean())
            blift.append((z[ix].mean() - chance(pi[ix], tt)) - (a[ix].mean() - chance(ps[ix], tt)))
        rows.append(dict(analysis="integration gain (integrated - best single; NMF, map without HCM)", reference=ref,
                         n=len(prots), single_agreement=a.mean(), single_chance=chance(ps, ts),
                         integrated_agreement=z.mean(), integrated_chance=chance(pi, ts),
                         raw_gain=raw, raw_lo=np.percentile(braw, 2.5), raw_hi=np.percentile(braw, 97.5),
                         chance_corrected_gain=lift, cc_lo=np.percentile(blift, 2.5), cc_hi=np.percentile(blift, 97.5)))

    atlas = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    hpa_set = {g: pm.coarse_set(t) for g, t in hpa.text.items()}
    is_t = lambda q: q.astype(str) == "True"  # noqa: E731
    sets = {"High/Medium, not in Human Cell Map (Extended Data Fig. 8b)":
            atlas[atlas.confidence.isin(["High", "Medium"]) & ~is_t(atlas.in_HumanCellMap)],
            "High, not in Human Cell Map": atlas[(atlas.confidence == "High") & ~is_t(atlas.in_HumanCellMap)],
            "all tiers, not in Human Cell Map": atlas[atlas.predicted_compartment.isin(pm.COARSE_NAMES)
                                                       & ~is_t(atlas.in_HumanCellMap)]}
    for name, d in sets.items():
        d = d[d.predicted_compartment.isin(pm.COARSE_NAMES)]
        ev = [g for g in d.index if hpa_set.get(g)]
        p = d.predicted_compartment.reindex(ev).values.astype(object)
        ts = [hpa_set[g] for g in ev]
        ok = np.array([x in t for x, t in zip(p, ts)], float)
        bt = [ok[rng.integers(0, len(ok), len(ok))].mean() for _ in range(N_BOOT)]
        rows.append(dict(analysis="HPA agreement, atlas proteins not in the Human Cell Map", reference=name,
                         n_set=len(d), n=len(ev), integrated_agreement=ok.mean(), integrated_chance=chance(p, ts),
                         raw_lo=np.percentile(bt, 2.5), raw_hi=np.percentile(bt, 97.5)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
