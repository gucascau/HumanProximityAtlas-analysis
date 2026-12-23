#!/usr/bin/env python3
"""Should the atlas switch to the method-independent QC? Atlas built with and without the comparisons that the
'> 50% of proteins called' rule removed but the raw-intensity QC passes.

Variants (ProxLabToolkit default calls: adj. P <= 0.05, logFC > 0.25, >= 3 tests; atlas construction as proximity_map.py, via
scoring_atlas_benchmark.build_map; the WT1 comparison is not in the benchmark tables and is left out of both):
  current      the comparisons that passed the toolkit QC (the published atlas set)
  + high_frac  current + comparisons removed only by the > 50% rule that pass the raw-intensity QC
  raw QC       all comparisons passing the raw-intensity QC (adds those and drops the 12 the raw QC rejects)
Evaluation as scoring_atlas_benchmark.py: Human Cell Map (setting without the HCM projects), HPA imaging; agreement,
chance, lift on each map's own proteins, its High / High+Medium tiers, and on the proteins common to both maps; plus
the proteins gained. Also the call precision of the added comparisons (localization-consistent fraction of calls).
Output: Results/BaitInteractomes/integrated/atlas_qc_variant/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import proximity_map as pm  # noqa: E402
import scoring_atlas_benchmark as sab  # noqa: E402

OUT = f"{pm.IN}/atlas_qc_variant"


def main():
    os.makedirs(OUT, exist_ok=True)
    a = pd.read_csv(f"{sab.bf.BM}/all_comparisons.tsv", sep="\t")
    a = a[~a.comparison_id.str.contains("PXD058982")]
    cur = set(a.comparison_id[a.set == "passed toolkit QC"])
    hf = set(a.comparison_id[(a.qc_toolkit == "high_frac_DEP") & (a.qc_raw == "ok")])
    raw = set(a.comparison_id[a.qc_raw == "ok"])
    variants = {"current": cur, "+ high_frac": cur | hf, "raw QC": raw}
    need = a[a.comparison_id.isin(cur | raw)]
    rows = [(r.comparison_id, r.out_dir, r.name, r.comparison_id) for r in need.itertuples()]
    f = f"{OUT}/toolkit_scores.tsv.gz"
    if os.path.exists(f):
        s = pd.read_csv(f, sep="\t")
    else:
        with Pool(10) as p:
            s = pd.concat([x for x in p.map(sab.one, rows, chunksize=4) if x is not None], ignore_index=True)
        s = s[["comparison_id", "prey", "max_logFC", "default_call"]]
        s.to_csv(f, sep="\t", index=False)
    up, hpa, hcm = pm.load_annotations()
    genes = set(s.prey) | set(s.comparison_id.str.split("|").str[0])
    up_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in genes}
    truths = {"Human Cell Map": {g: pm.coarse_set(hcm["MMF localization"].get(g)) for g in genes},
              "HPA imaging": {g: pm.coarse_set(hpa.text.get(g)) for g in genes}}

    # call precision per comparison group (localization-consistent fraction of default calls)
    bait = s.comparison_id.str.split("|").str[0]
    c = s[s.default_call & (s.prey != bait) & s.comparison_id.isin(cur | hf)].copy()   # only the two sets compared
    c["bait"] = c.comparison_id.str.split("|").str[0]
    c["loc"] = [(bool(up_sets.get(p)) and bool(up_sets.get(b))) and bool(up_sets[p] & up_sets[b]) if up_sets.get(p)
                and up_sets.get(b) else np.nan for p, b in zip(c.prey, c.bait)]
    c["group"] = np.where(c.comparison_id.isin(hf), "added (> 50% rule)", "current")
    prec = c.groupby("group").agg(calls=("prey", "size"), comparisons=("comparison_id", "nunique"),
                                  loc_consistent=("loc", "mean"))
    prec["calls_per_comparison"] = prec.calls / prec.comparisons

    maps, info = {}, []
    for v, ids in variants.items():
        b = sab.binding_table(s[s.comparison_id.isin(ids)], "ProxLabToolkit default", None, None)
        allp = set(b.PXD)
        for st, proj in (("noHCM", allp - {"PXD015530", "PXD015531"}), ("all", allp)):
            df, shape = sab.build_map(b, proj, up_sets)
            maps[(v, st)] = df
            info.append(dict(variant=v, setting=st, comparisons=b[b.PXD.isin(proj)].comparison_id.nunique(),
                             proteins_mapped=shape[0], baits=shape[1], high=int(df.confidence.eq("High").sum()),
                             high_medium=int(df.confidence.isin(["High", "Medium"]).sum())))
            print(info[-1], flush=True)
    info = pd.DataFrame(info)
    ev = []
    for st in ("noHCM", "all"):
        refs = {k: t for k, t in truths.items() if st == "noHCM" or k != "Human Cell Map"}
        base = set(maps[("current", st)].protein)
        for v in variants:
            df = maps[(v, st)]
            common = base & set(df.protein)
            gained = set(df.protein) - base
            for ref, t in refs.items():
                for subset, prots in (("own proteins", set(df.protein)),
                                      ("own High+Medium", set(df.protein[df.confidence.isin(["High", "Medium"])])),
                                      ("own High", set(df.protein[df.confidence.eq("High")])),
                                      ("proteins in the current map", common),
                                      ("proteins gained", gained)):
                    ev.append(dict(setting=st, variant=v, reference=ref, subset=subset,
                                   **sab.score(df, t, prots)))
    ev = pd.DataFrame(ev)
    info.to_csv(f"{OUT}/maps.tsv", sep="\t", index=False)
    ev.to_csv(f"{OUT}/evaluation.tsv", sep="\t", index=False)
    prec.to_csv(f"{OUT}/call_precision.tsv", sep="\t")
    with open(f"{OUT}/summary.txt", "w") as fh:
        pd.set_option("display.width", 250)
        for out in (sys.stdout, fh):
            print(f"added comparisons (> 50% rule, pass raw QC): {len(hf)}", file=out)
            print(prec.round(3).to_string(), file=out)
            print(info.to_string(index=False), file=out)
            print(ev.round(3).to_string(index=False), file=out)


if __name__ == "__main__":
    main()
