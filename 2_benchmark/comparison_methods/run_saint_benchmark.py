#!/usr/bin/env python3
"""SAINTexpress (spectral counts) on exactly the samples of each benchmark comparison.

For every row of Results/Benchmark/{real,null}.tsv: bait runs = group1 (T), control runs = group2 (C), spectral
counts from the comparison's FragPipe combined_protein.csv ('<sample> Spectral Count'), prey length from
'Protein Length'. Same binary as the user's run_saint.py (FragPipe-bundled SAINTexpress-spc 3.6.3);
controls compressed to 4 virtual controls (-L4) when there are >= 8 control runs, as in run_saint.py.
Intensity mode (SAINTexpress-int): MaxLFQ intensities ('<sample> MaxLFQ Intensity') instead of spectral counts.
Output: Results/Benchmark/SAINT[_int]/{real,null}/<key>.tsv (Prey gene, SaintScore, BFDR, FoldChange, AvgSpec)
Usage: python3 run_saint_benchmark.py [real|null|rest|all] [task_index task_count] [spc|int]   (array-friendly)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
_SOFTWARE = _os.environ.get("SOFTWARE_DIR", _os.path.expanduser("~/Software"))  # FragPipe, SAINTexpress
import os
import re
import subprocess
import sys
import tempfile

import pandas as pd

B = _HPA_ROOT
OUT = f"{B}/Results/Benchmark/SAINT"
SAINT_DIR = _SOFTWARE + "/fragpipe/tools/SAINTexpress"
MODE = "spc"
_cache = {}


def counts(inputs_dir):
    if inputs_dir not in _cache:
        _cache.clear()
        cp = pd.read_csv(f"{inputs_dir}/combined_protein.csv", low_memory=False)
        _cache[inputs_dir] = cp
    return _cache[inputs_dir]


def run(row, kind):
    key = row.comparison_id if kind in ("real", "rest", "all") else f"{row.dataset}|{row.name}"
    out = OUT + ("_int" if MODE == "int" else "")
    fn = f"{out}/{kind}/{re.sub(r'[^A-Za-z0-9_.-]+', '_', key)}.tsv"
    if os.path.exists(fn):
        return
    cp = counts(row.inputs_dir)
    g1, g2 = row.group1_cols.split(","), row.group2_cols.split(",")
    suffix = " MaxLFQ Intensity" if MODE == "int" else " Spectral Count"
    cols = {s: f"{s}{suffix}" for s in g1 + g2}
    missing = [c for c in cols.values() if c not in cp.columns]
    if missing:
        print(f"{key}: missing columns {missing[:3]}", flush=True)
        return
    gene = cp["Gene"].fillna(cp["Protein ID"]).astype(str)
    prey = pd.DataFrame({"id": cp["Protein ID"], "len": cp["Protein Length"].fillna(500).astype(int),
                         "gene": gene}).drop_duplicates("id")
    bait = pd.DataFrame({"ip": g1 + g2, "bait": ["BAIT"] * len(g1) + ["CTRL"] * len(g2),
                         "tc": ["T"] * len(g1) + ["C"] * len(g2)})
    inter = cp[["Protein ID"] + list(cols.values())].melt(id_vars="Protein ID", var_name="ip", value_name="spc")
    inter = inter[inter.spc > 0]
    inter["ip"] = inter.ip.str.removesuffix(suffix)
    inter = inter.merge(bait[["ip", "bait"]], on="ip")[["ip", "bait", "Protein ID", "spc"]]
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as td:
        bait.to_csv(f"{td}/bait.dat", sep="\t", header=False, index=False)
        prey.to_csv(f"{td}/prey.dat", sep="\t", header=False, index=False)
        inter.to_csv(f"{td}/inter.dat", sep="\t", header=False, index=False)
        cmd = [f"{SAINT_DIR}/SAINTexpress-{MODE}"] + (["-L4"] if len(g2) >= 8 else []) + \
            ["inter.dat", "prey.dat", "bait.dat"]
        subprocess.run(cmd, cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        res = pd.read_csv(f"{td}/list.txt", sep="\t")
    keep = [c for c in ["PreyGene", "Prey", "AvgSpec", "AvgIntensity", "SaintScore", "FoldChange", "BFDR"]
            if c in res.columns]                          # -int reports intensities, not spectra
    res = res[res.Bait == "BAIT"][keep]
    res.to_csv(fn, sep="\t", index=False)


def main():
    global MODE
    kind = sys.argv[1] if len(sys.argv) > 1 else "real"
    MODE = sys.argv[4] if len(sys.argv) > 4 else "spc"
    t = pd.read_csv(f"{B}/Results/Benchmark/{kind}.tsv", sep="\t")
    if len(sys.argv) > 3:
        i, n = int(sys.argv[2]), int(sys.argv[3])
        t = t.iloc[i::n]
    os.makedirs(f"{OUT}{'_int' if MODE == 'int' else ''}/{kind}", exist_ok=True)
    t = t.sort_values("inputs_dir")                       # reuse the loaded combined_protein.csv
    for r in t.itertuples():
        try:
            run(r, kind)
        except Exception as e:                            # keep going; report failures
            print(f"FAILED {getattr(r, 'comparison_id', r.name)}: {e}", flush=True)
    print(f"{kind}: done ({len(t)} comparisons)")


if __name__ == "__main__":
    main()
