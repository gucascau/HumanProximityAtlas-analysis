#!/usr/bin/env python3
"""MiST and CRAPome fold changes on the spike-in comparisons (Results/Benchmark/spike.tsv).

Same code and bait grouping as the null splits in run_mist_crapome_benchmark.py: the project's real baits, the
pseudo-bait runs as 'PSEUDO' and the pseudo-control runs as 'CTRL', but read from the spiked combined_protein.csv.
Output: Results/Benchmark/{MiST,CRAPome_FCA,CRAPome_FCB}/spike/<dataset>_<name>.tsv
"""
import importlib.util
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mc", f"{HERE}/run_mist_crapome_benchmark.py")
mc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mc)
BM = mc.BM


def main():
    real = pd.read_csv(f"{BM}/real.tsv", sep="\t")
    null = pd.read_csv(f"{BM}/null.tsv", sep="\t").set_index(["dataset", "name"])
    spike = pd.read_csv(f"{BM}/spike.tsv", sep="\t")
    for s in spike.itertuples():
        orig = null.loc[(s.dataset, s.source_null), "inputs_dir"]
        rr = real[real.inputs_dir == orig]
        cp = pd.read_csv(f"{s.inputs_dir}/combined_protein.csv", low_memory=False)
        have = lambda runs: [r for r in runs if f"{r} Spectral Count" in cp.columns]  # noqa: E731
        ids = list(dict.fromkeys(rr.group1_cols.map(lambda x: ",".join(sorted(x.split(","))))))
        groups = {f"B{i + 1}": have(x.split(",")) for i, x in enumerate(ids)}
        groups = {k: v for k, v in groups.items() if v}
        g1, g2 = have(s.group1_cols.split(",")), have(s.group2_cols.split(","))
        gm = mc.gene_matrix(cp, sorted(set(sum(groups.values(), [])) | set(g1) | set(g2)))
        key = f"{s.dataset}|{s.name}"
        mc.write("MiST", "spike", key, mc.mist(gm, {**groups, "PSEUDO": g1, "CTRL": g2})["PSEUDO"])
        fa, fb = mc.fold_changes(gm, g1, g2)
        mc.write("CRAPome_FCA", "spike", key, fa)
        mc.write("CRAPome_FCB", "spike", key, fb)
        print(key, flush=True)


if __name__ == "__main__":
    main()
