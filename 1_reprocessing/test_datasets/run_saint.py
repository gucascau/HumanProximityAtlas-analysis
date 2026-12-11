#!/usr/bin/env python3
"""Score proximity interactors with SAINTexpress (spectral counts) for each ProxLabelTest dataset.

Input : FragPipe reprint.spc.tsv + sample_annotation.tsv (control/bait per run)
Output: Results/ProxLabelTest/FragPipe/<dataset>/SAINT/<group>/{bait,prey,inter}.dat, list.txt
        Results/ProxLabelTest/FragPipe/<dataset>/SAINT/saint_all.tsv           all scored bait-prey pairs
        Results/ProxLabelTest/FragPipe/proximity_interactors_BFDR0.01.tsv      high-confidence preys, all datasets
        Results/ProxLabelTest/FragPipe/proximity_interactor_counts.tsv         # preys per bait
Each bait is scored only against controls of the same SAINT group: the whole dataset, except
PXD048043 where APEX2 / miniTurbo and each labeling protocol (S10/M10/M20/M40/Std) are separate.
Datasets still running in FragPipe (no reprint.spc.tsv) are skipped; re-run once they finish.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
_SOFTWARE = _os.environ.get("SOFTWARE_DIR", _os.path.expanduser("~/Software"))  # FragPipe, SAINTexpress
import os
import subprocess

import pandas as pd

RES = _HPA_ROOT + "/Results/ProxLabelTest/FragPipe"
SAINT = _SOFTWARE + "/fragpipe/tools/SAINTexpress/SAINTexpress-spc"
DATASETS = ["PXD015530_MSV000084359", "PXD015531_MSV000084360", "PXD030970",
            "PXD036769_MSV000090338", "PXD048043_MSV000093705", "PXD067868", "PXD070586"]
# many controls: compress to the 4 highest-count virtual controls (Gingras-lab practice)
COMPRESS = {"PXD015530_MSV000084359": 4, "PXD015531_MSV000084360": 4}
BFDR = [0.01, 0.05]
# bait label -> current HGNC symbol of the bait protein (for the bait self-detection check)
BAIT_GENE = {"SMN": "SMN1", "SMN-Y109C": "SMN1", "Nterm_SOX10": "SOX10", "SOX10_Cterm": "SOX10",
             "SLX4M1A_NB2F": "SLX4", "SLX4_CB2F": "SLX4", "HIST1H2BG": "H2BC21",
             "HIST1H3A": "H3C1", "GPATCH4_N140": "GPATCH4", "RPL4_N266": "RPL4",
             "Pxn": "PXN", "CD3EAP": "POLR1G", "MLLT4": "AFDN", "KIAA1429": "VIRMA"}


def saint_group(ds, ann):
    if ds == "PXD048043_MSV000093705":
        return ann.method + "_" + ann.protocol
    return pd.Series(ds, index=ann.index)


def run_group(spc, ann, outdir, n_ctrl):
    os.makedirs(outdir, exist_ok=True)
    samples = ann["sample"].tolist()
    bait = pd.DataFrame({"ip": samples, "bait": ann.condition,
                         "tc": ann.sample_type.map({"control": "C", "bait": "T"})})
    prey = spc[["PROTID", "PROTLEN", "GENEID"]].drop_duplicates("PROTID")
    inter = spc.melt(id_vars="PROTID", value_vars=[s + "_SPC" for s in samples],
                     var_name="ip", value_name="spc")
    inter = inter[inter.spc > 0]
    inter["ip"] = inter.ip.str.removesuffix("_SPC")
    inter = inter.merge(bait[["ip", "bait"]], on="ip")[["ip", "bait", "PROTID", "spc"]]
    inter = inter[inter.PROTID.isin(prey.PROTID)]
    bait.to_csv(f"{outdir}/bait.dat", sep="\t", header=False, index=False)
    prey.to_csv(f"{outdir}/prey.dat", sep="\t", header=False, index=False)
    inter.to_csv(f"{outdir}/inter.dat", sep="\t", header=False, index=False)
    cmd = [SAINT] + ([f"-L{n_ctrl}"] if n_ctrl else []) + ["inter.dat", "prey.dat", "bait.dat"]
    subprocess.run(cmd, cwd=outdir, check=True, stdout=subprocess.DEVNULL)
    return pd.read_csv(f"{outdir}/list.txt", sep="\t")


def main():
    all_hits, counts = [], []
    for ds in DATASETS:
        f = f"{RES}/{ds}/reprint.spc.tsv"
        if not os.path.exists(f):
            print(f"{ds}: FragPipe still running, skipped")
            continue
        spc = pd.read_csv(f, sep="\t").iloc[1:]                  # row 2 = condition labels
        spc = spc[spc.PROTLEN.astype(str).str.isdigit()]
        for c in spc.columns[3:]:
            spc[c] = pd.to_numeric(spc[c])
        ann = pd.read_csv(f"{RES}/{ds}/sample_annotation.tsv", sep="\t")
        ann["sample"] = ann.condition + "_" + ann.bioreplicate.astype(str)
        ann["group"] = saint_group(ds, ann)

        res = []
        for g, a in ann.groupby("group"):
            if not (a.sample_type == "control").any() or not (a.sample_type == "bait").any():
                print(f"{ds}/{g}: needs both bait and control runs, skipped")
                continue
            r = run_group(spc, a, f"{RES}/{ds}/SAINT/{g}", COMPRESS.get(ds, 0))
            r.insert(0, "saint_group", g)
            res.append(r)
        res = pd.concat(res)
        res.insert(0, "dataset", ds)
        res.to_csv(f"{RES}/{ds}/SAINT/saint_all.tsv", sep="\t", index=False)

        hits = res[res.BFDR <= BFDR[0]]
        all_hits.append(hits)
        ann_b = ann[ann.sample_type == "bait"].drop_duplicates("condition")
        for _, b in ann_b.iterrows():
            r = res[res.Bait == b.condition]
            gene = BAIT_GENE.get(b.bait, b.bait.split("_")[0])
            counts.append(dict(dataset=ds, bait_condition=b.condition, bait=b.bait,
                               labeling=b.method, replicates=(ann.condition == b.condition).sum(),
                               **{f"preys_BFDR<={t}": int((r.BFDR <= t).sum()) for t in BFDR},
                               bait_self_detected=bool((r.PreyGene == gene).any()),
                               bait_self_BFDR=r.loc[r.PreyGene == gene, "BFDR"].min()))
        print(f"{ds}: {len(ann_b)} baits, {len(hits)} bait-prey pairs at BFDR<={BFDR[0]}")

    pd.concat(all_hits).to_csv(f"{RES}/proximity_interactors_BFDR0.01.tsv", sep="\t", index=False)
    pd.DataFrame(counts).to_csv(f"{RES}/proximity_interactor_counts.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
