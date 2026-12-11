#!/usr/bin/env python3
"""Benchmark tables for ProxLabToolkit vs SAINTexpress and the single methods.

real.tsv : the QC-passing bait-vs-control comparisons (integrated/comparisons.tsv, qc_flag ok, PXD058982 left
           out) with their exact sample columns, inputs and toolkit output folder.
null.tsv : control-vs-control "null" comparisons for FDR calibration. For each distinct control set with
           >= 4 control runs, up to N_SPLIT random half/half splits (max 3 vs 3) into a pseudo-bait group
           and a pseudo-control group. No true interactor exists, so every call is a false positive.
           Written in run_toolkit_comparison.R format (dataset, name, group*_cols, max_na, inputs_dir,
           psm_dir, out_dir) so the toolkit runs them unchanged; max_na = control-group size, as in the real runs.
Output: Results/Benchmark/{real.tsv, null.tsv}
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd

B = _HPA_ROOT
OUT = f"{B}/Results/Benchmark"
FP = f"{B}/Results/ProxLabelTest/FragPipe"
N_SPLIT, SEED = 2, 1


def toolkit_rows():
    t = []
    p = pd.read_csv(f"{B}/Results/ProxLabelTest/ProxLabToolkit/comparisons.tsv", sep="\t")
    p["out_dir"] = B + "/Results/ProxLabelTest/ProxLabToolkit/" + p.dataset + "/" + p.name
    p["inputs_dir"] = B + "/Results/ProxLabelTest/ProxLabToolkit/" + p.dataset + "/inputs"
    p["psm_dir"] = FP + "/" + p.dataset
    t.append(p)
    for f in ["ProxLabToolkit_comparisons.tsv", "ProxLabToolkit_comparisons_extra.tsv",
              "ProxLabToolkit_comparisons_v3.tsv"]:
        t.append(pd.read_csv(f"{B}/Results/PLStream/{f}", sep="\t"))
    return pd.concat(t).drop_duplicates("out_dir", keep="last")


def main():
    os.makedirs(OUT, exist_ok=True)
    c = pd.read_csv(f"{B}/Results/BaitInteractomes/integrated/comparisons.tsv", sep="\t")
    c = c[(c.qc_flag == "ok") & ~c.comparison_id.str.contains("PXD058982")]
    rows = toolkit_rows()
    keep = ["out_dir", "dataset", "name", "group1_name", "group1_cols", "group2_name", "group2_cols", "max_na",
            "inputs_dir", "psm_dir"]
    real = c[["comparison_id", "collection", "bait_gene", "out_dir"]].merge(
        rows[keep].rename(columns={"dataset": "tk_dataset"}), on="out_dir", how="left")
    assert real.group1_cols.notna().all()
    real.to_csv(f"{OUT}/real.tsv", sep="\t", index=False)

    rng = np.random.default_rng(SEED)
    null = []
    seen = set()
    for r in real.itertuples():
        ctrl = sorted(r.group2_cols.split(","))
        key = (r.inputs_dir, tuple(ctrl))
        if len(ctrl) < 4 or key in seen:
            continue
        seen.add(key)
        h = min(3, len(ctrl) // 2)
        for k in range(N_SPLIT):
            pick = rng.permutation(ctrl)[: 2 * h]
            g1, g2 = sorted(pick[:h]), sorted(pick[h:])
            name = f"NULL{len(null) + 1:03d}_{h}v{h}"
            null.append(dict(dataset=r.tk_dataset, name=name, group1_name="PseudoBait", group1_cols=",".join(g1),
                             group2_name="Controls", group2_cols=",".join(g2), max_na=h,   # = pseudo-control size, as in the real runs
                             inputs_dir=r.inputs_dir, psm_dir=r.psm_dir,
                             out_dir=f"{OUT}/null/{r.tk_dataset}/{name}", source_comparison=r.comparison_id,
                             n_bait=h, n_ctrl=h))
    null = pd.DataFrame(null)
    null.to_csv(f"{OUT}/null.tsv", sep="\t", index=False)
    print(f"real comparisons: {len(real)}; null comparisons: {len(null)} from {len(seen)} control sets in "
          f"{null.dataset.nunique()} datasets; split sizes {null.name.str[-3:].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
