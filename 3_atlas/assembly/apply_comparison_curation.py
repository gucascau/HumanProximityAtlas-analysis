#!/usr/bin/env python3
"""Curation of atlas comparisons after the 2026-12-22 audit (run once, before integrate_ok_results.py).

1. Five atlas comparisons (plus nine QC-failed ones, added 2026-12-23: eight FLAG-IP comparisons in PXD001667
   and the GSK3B AP-MS in PXD038864) are not valid proximity-labelling comparisons and are removed from the atlas and from the
   real-data benchmark (qc_flag set to "not_proximity_labelling" in bait_index.tsv; rows dropped from
   Results/Benchmark/real.tsv and all_comparisons.tsv):
     GSK3A|PXD038864|KCormierAPMS_GSK3A          FLAG affinity purification (AP-MS), no biotin labelling
     TBC1D22B|PXD060457|LL_TC1D22B               HA co-immunoprecipitation, no labelling
     NDC80|PXD038811|TID3                        TurboID-only control runs scored against TurboID-only controls
     HBEGF|PXD056431|DTR_CT_ARN8_HBEGFOE         ARN8 10-min runs scored against HEK293T 60-min controls of another
                                                 experiment (matched ARN8 controls exist but were not used)
     COIL|PXD005799|COIL_BioID_NS (not _NS5)        controls are other viral-bait samples incl. FLAG-IP runs
2. Bait relabel: PXD016404 RAB18_vs_controls is BioID2-SEC22A expressed in RAB18-null cells -> bait gene SEC22A.

Null splits and spike-ins (control-vs-control within one control group) are not changed.
Idempotent: re-running leaves the tables unchanged.
"""
import os as _os
import sys

import pandas as pd

_CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
B = _os.environ.get("HPA_ROOT", _CODE)
BI = f"{B}/Results/BaitInteractomes"
BM = f"{B}/Results/Benchmark"

NOT_PL = {  # (dataset prefix, comparison) -> reason
    ("PXD038864", "KCormierAPMS_GSK3A_vs_controls"): "FLAG AP-MS, no biotin labelling",
    ("PXD060457", "LL_TC1D22B_vs_controls"): "HA co-IP, no labelling",
    ("PXD038811", "TID3_vs_controls"): "control vs control (TurboID-only runs)",
    ("PXD056431", "DTR_CT_ARN8_HBEGFOE_10mB_Bdp_mdRP_h10p_JA_vs_controls"): "mismatched controls (other cell line/time)",
    # COIL_BioID_NS5_vs_controls (same project, proper BioID controls) is kept
    ("PXD005799", "COIL_BioID_NS_vs_controls"): "controls are other viral-bait samples incl. FLAG-IP runs",
    # 2026-12-23: further non-labelling comparisons; all had failed toolkit QC, so they were never in the atlas, but
    # they entered the analyses run on all comparisons (Extended Data Fig. 4, QC atlas variants)
    ("PXD001667", "FlagBirA_FBXW11_Flag_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "FlagBirA_FBXW11_Flag_MG132_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_ITCH_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_ITCH_MG132_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_HRD1_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_HRD1_MG132_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_FZR1_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD001667", "Control_Flag_FlagBirA_FZR1_MG132_vs_controls"): "FLAG immunoprecipitation (FlagIP runs), no labelling",
    ("PXD038864", "KCormierAPMS_GSK3B_vs_controls"): "FLAG AP-MS, no biotin labelling",
}
RELABEL = {("PXD016404", "RAB18_vs_controls"): "SEC22A"}


def reason(dataset, comparison):
    d = str(dataset).split("_")[0]
    return NOT_PL.get((d, comparison))


def main():
    idx = pd.read_csv(f"{BI}/bait_index.tsv", sep="\t")
    rs = [reason(a, b) for a, b in zip(idx.dataset, idx.comparison)]
    hit = pd.Series([r is not None for r in rs], index=idx.index)
    print("bait_index: not-PL comparisons found:", int(hit.sum()))
    print(idx.loc[hit, ["bait_gene", "dataset", "comparison", "qc_flag"]].to_string())
    idx.loc[hit, "qc_flag"] = "not_proximity_labelling"
    if "curation_note" not in idx:
        idx["curation_note"] = ""
    idx["curation_note"] = idx.curation_note.fillna("")
    idx.loc[hit, "curation_note"] = [r for r in rs if r is not None]
    for (d, c), g in RELABEL.items():
        sel = (idx.dataset.str.split("_").str[0] == d) & (idx.comparison == c)
        if sel.sum() != 1:
            sys.exit(f"relabel target not found once: {d} {c}")
        old = idx.loc[sel, "bait_gene"].iloc[0]
        if old != g:
            idx.loc[sel, "curation_note"] = f"bait relabelled {old} -> {g} (BioID2-{g} in {old}-null cells)"
            idx.loc[sel, "bait_gene"] = g
            # bait rank recomputed for the true bait: SEC22A is the top DEP by max_logFC (11.1); RAB18 is depleted
            dd = pd.read_csv(idx.loc[sel, "deps_csv"].iloc[0], usecols=["ID", "max_logFC"])
            dd = dd.sort_values("max_logFC", ascending=False).reset_index(drop=True)
            idx.loc[sel, "bait_rank"] = int(dd.index[dd.ID == g][0]) + 1
            print(f"relabel {d} {c}: {old} -> {g}")
    idx.to_csv(f"{BI}/bait_index.tsv", sep="\t", index=False)
    print("ok comparisons now:", int((idx.qc_flag == "ok").sum()))

    for f in ("real.tsv", "all_comparisons.tsv"):
        p = f"{BM}/{f}"
        t = pd.read_csv(p, sep="\t")
        key = t.comparison_id.str.split("|")
        ds, cmp_ = key.str[1], key.str[2]
        drop = pd.Series([reason(a, b) is not None for a, b in zip(ds, cmp_)], index=t.index)
        n0 = len(t)
        t = t[~drop].copy()
        for (d, c), g in RELABEL.items():
            sel = (t.comparison_id.str.split("|").str[1] == d) & (t.comparison_id.str.split("|").str[2] == c)
            t.loc[sel, "comparison_id"] = g + "|" + d + "|" + c
            if "bait_gene" in t:
                t.loc[sel, "bait_gene"] = g
        t.to_csv(p, sep="\t", index=False)
        print(f"{f}: {n0} -> {len(t)} rows")


if __name__ == "__main__":
    main()
