#!/usr/bin/env python3
"""Robust dependence correction (current ProxLabToolkit; Results/Rerun_robust) vs an alternative correction on all null
and spike-in splits, using rerun_eval.py unchanged: its 'original' slot = the alternative, 'partial_mnar' slot = robust.
Alternatives: brown (empirical Brown's method, sample covariance of the -2 ln p terms; Results/Rerun_brown) or kost
(mean correlation of the -2 ln p terms in the Kost-McDermott cubic; Results/Rerun_kost). Labels renamed in outputs.
Usage: python3 rerun_eval_robust_vs_brown.py [brown|kost]
Output: Results/Benchmark/rerun_robust_vs_<alt>/{summary,by_fc,per_dataset,bootstrap,per_split}.tsv
"""
import importlib.util
import os

import sys

import pandas as pd

ALT = sys.argv[1] if len(sys.argv) > 1 else "brown"

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("re", f"{HERE}/rerun_eval.py")
re_ = importlib.util.module_from_spec(spec)
spec.loader.exec_module(re_)
B = re_.B
re_.bf.TOOLKIT_RULE = "mixed"           # paths are redirected here, not by the loader
re_.OUT = f"{re_.bf.BM}/rerun_robust_vs_{ALT}"
os.makedirs(re_.OUT, exist_ok=True)
re_.VERS = {"original": lambda d: d.replace(f"{B}/", f"{B}/Rerun_{ALT}/", 1),
            "partial_mnar": lambda d: d.replace(f"{B}/", f"{B}/Rerun_robust/", 1)}
re_.main()
for f in ("summary", "by_fc", "per_dataset", "bootstrap", "per_split"):
    p = f"{re_.OUT}/{f}.tsv"
    if os.path.exists(p):
        s = open(p).read().replace("partial_mnar", "robust").replace("original", ALT)
        open(p, "w").write(s)
print("done")
