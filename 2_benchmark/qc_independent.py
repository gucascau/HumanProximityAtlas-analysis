#!/usr/bin/env python3
"""Method-independent comparison QC from raw intensities, and the full (unfiltered) comparison table.

The atlas QC (link_bait_results.qc) uses ProxLabToolkit output (bait among the called proteins; < 50 % of proteins
called). Here the same two criteria are computed from the FragPipe MaxLFQ intensities without any scoring method:
  bait enrichment   the bait protein is detected in >= half of the bait replicates and its raw log2 fold change
                    (mean log2 MaxLFQ over detected bait replicates minus mean over control replicates, missing control
                    values set to that control run's minimum observed intensity) is >= LFC_BAIT
  global shift      |median raw log2 fold change| of proteins detected in >= half of both the bait and the control
                    replicates is < MAX_SHIFT (a systematic difference between bait and control samples, e.g. batch or
                    loading, rather than enrichment of a subset). (The fraction of proteins with raw log2FC > 1 is also
                    reported, raw_frac_up, but not used: control values missing in BioID data inflate it.)
  pass = bait enrichment and no global shift (comparisons without a mappable bait gene: global shift only, as in
  the atlas QC).
Outputs (Results/Benchmark/):
  all_comparisons.tsv   all 955 done comparisons in real.tsv format (+ qc_toolkit, qc_raw and the raw metrics)
  rest.tsv              the comparisons that failed the toolkit QC, in real.tsv format, for the external tools
  qc_independent_summary.txt
Usage: python3 qc_independent.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd

B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
LFC_BAIT, MAX_SHIFT = 1.0, 1.0
_cache = {}


def intensities(inputs_dir):
    if inputs_dir not in _cache:
        f = f"{inputs_dir}/combined_protein.csv"
        _cache.clear()
        _cache[inputs_dir] = pd.read_csv(f, low_memory=False) if os.path.exists(f) else None
    return _cache[inputs_dir]


def raw_metrics(row):
    cp = intensities(row["inputs_dir"])
    out = dict(raw_bait_lfc=np.nan, raw_bait_detect=np.nan, raw_bait_rank_pct=np.nan, raw_frac_up=np.nan,
               raw_n_proteins=0, raw_note="")
    if cp is None:
        out["raw_note"] = "no combined_protein.csv"
        return out
    g1, g2 = row["group1_cols"].split(","), row["group2_cols"].split(",")

    def col(s):
        for c in (f"{s} MaxLFQ Intensity", f"{s} Intensity"):
            if c in cp:
                return c
        return None
    c1, c2 = [col(s) for s in g1], [col(s) for s in g2]
    if None in c1 or None in c2:
        out["raw_note"] = "intensity columns missing"
        return out
    X1 = np.log2(cp[c1].astype(float).where(lambda v: v > 0))
    X2 = np.log2(cp[c2].astype(float).where(lambda v: v > 0))
    det1, det2 = X1.notna().mean(axis=1), X2.notna().mean(axis=1)
    m1 = X1.mean(axis=1)
    m2 = X2.fillna(X2.min(axis=0)).mean(axis=1)
    lfc = m1 - m2
    elig = (det1 >= 0.5) | (det2 >= 0.5)
    up = (lfc > 1) & (det1 >= 0.5)
    out["raw_n_proteins"] = int(elig.sum())
    both = (det1 >= 0.5) & (det2 >= 0.5)
    out["raw_median_lfc_shared"] = float((X1.mean(axis=1) - X2.mean(axis=1))[both].median()) if both.any() else np.nan
    out["raw_frac_bait_only"] = float(((det1 >= 0.5) & (det2 == 0))[elig].mean()) if elig.any() else np.nan
    out["n_bait_reps"], out["n_ctrl_reps"] = len(g1), len(g2)
    out["ctrl_detected_median"] = float(X2.notna().sum(axis=0).median())
    out["bait_detected_median"] = float(X1.notna().sum(axis=0).median())
    out["raw_frac_up"] = float(up[elig].mean()) if elig.any() else np.nan
    genes = set(str(row["bait_gene"]).replace("-", ";").split(";")) - {"", "_markers", "_unmapped"}
    if genes:
        gcol = cp["Gene"].astype(str)
        hit = gcol.isin(genes)
        if hit.any():
            i = lfc[hit].idxmax() if lfc[hit].notna().any() else hit[hit].index[0]
            out["raw_bait_lfc"] = float(lfc[i]) if pd.notna(lfc[i]) else np.nan
            out["raw_bait_detect"] = float(det1[i])
            ok = elig & lfc.notna()
            out["raw_bait_rank_pct"] = float((lfc[ok] > lfc[i]).mean()) if pd.notna(lfc[i]) else np.nan
        else:
            out["raw_note"] = "bait not quantified"
    else:
        out["raw_note"] = "no bait gene"
    return out


def main():
    real = pd.read_csv(f"{BM}/real.tsv", sep="\t")
    rest = pd.read_csv(f"{BM}/rest_qc_failed.tsv", sep="\t")
    idx = pd.read_csv(f"{B}/Results/BaitInteractomes/bait_index.tsv", sep="\t", keep_default_na=False)
    qc = pd.read_csv(f"{BM}/rerun_partial_mnar/qc_comparison.tsv", sep="\t", keep_default_na=False)
    qc["key"] = qc.dataset + "|" + qc.comparison
    idx["key"] = idx.dataset.str.split("_").str[0] + "|" + idx.comparison
    rest["key"] = rest.dataset.str.split("_").str[0] + "|" + rest.name
    rest = rest.merge(idx[["key", "bait_gene", "collection"]].drop_duplicates("key"), on="key", how="left")
    rest["comparison_id"] = rest.bait_gene + "|" + rest.dataset.str.split("_").str[0] + "|" + rest.name
    rest["tk_dataset"] = rest.dataset
    rest = rest[real.columns]
    real["key"] = real.tk_dataset.str.split("_").str[0] + "|" + real.name
    rest["key"] = rest.tk_dataset.str.split("_").str[0] + "|" + rest.name
    qc["key"] = qc.dataset.str.split("_").str[0] + "|" + qc.comparison
    allc = pd.concat([real.assign(set="passed toolkit QC"), rest.assign(set="failed toolkit QC")], ignore_index=True)
    allc = allc.merge(qc[["key", "qc_old", "qc_new"]], on="key", how="left")
    allc = allc.sort_values("inputs_dir").reset_index(drop=True)
    mets = [raw_metrics(r) for r in allc.to_dict("records")]
    allc = pd.concat([allc, pd.DataFrame(mets)], axis=1)
    has_bait = ~allc.raw_note.isin(["no bait gene"])
    bait_ok = (allc.raw_bait_detect >= 0.5) & (allc.raw_bait_lfc >= LFC_BAIT)
    shift_ok = allc.raw_median_lfc_shared.abs() < MAX_SHIFT
    allc["qc_raw"] = np.select([allc.raw_note.isin(["no combined_protein.csv", "intensity columns missing"]),
                                ~shift_ok, has_bait & ~bait_ok], ["not computable", "global_shift",
                                                                   "bait_not_enriched"], "ok")
    fail_flag = allc.qc_old.where(allc.qc_old.ne("ok"), allc.qc_new)
    allc["qc_toolkit"] = np.where(allc.set == "passed toolkit QC", "ok", fail_flag)
    allc.drop(columns="key").to_csv(f"{BM}/all_comparisons.tsv", sep="\t", index=False)
    rest.drop(columns="key").to_csv(f"{BM}/rest.tsv", sep="\t", index=False)

    ct = pd.crosstab(allc.qc_toolkit, allc.qc_raw, margins=True)
    a = allc.qc_toolkit.eq("ok")
    b = allc.qc_raw.eq("ok")
    po = (a == b).mean()
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    with open(f"{BM}/qc_independent_summary.txt", "w") as f:
        for out in (None, f):
            p = (lambda *x: print(*x, file=out)) if out else print
            p(f"comparisons: {len(allc)} (passed toolkit QC {int(a.sum())}, failed {int((~a).sum())})")
            p(f"raw-intensity QC: bait detected in >= half of bait replicates and raw log2FC >= {LFC_BAIT}; "
              f"|median raw log2FC of shared proteins| < {MAX_SHIFT}")
            p(ct.to_string())
            p(f"agreement (pass/fail) {po:.3f}; Cohen's kappa {(po - pe) / (1 - pe):.3f}")
            p(f"passed both {int((a & b).sum())}; toolkit only {int((a & ~b).sum())}; raw only {int((~a & b).sum())}")
            p("raw metrics by toolkit QC flag (median):")
            p(allc.groupby("qc_toolkit")[["raw_bait_lfc", "raw_bait_detect", "raw_frac_up", "raw_median_lfc_shared",
                                          "raw_frac_bait_only", "n_bait_reps", "n_ctrl_reps", "bait_detected_median",
                                          "ctrl_detected_median"]].median().round(3).to_string())


if __name__ == "__main__":
    main()
