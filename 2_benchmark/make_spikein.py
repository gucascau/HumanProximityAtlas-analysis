#!/usr/bin/env python3
"""Semi-synthetic spike-in benchmark: known true interactors planted in real control-vs-control data.

Every null split (Results/Benchmark/null.tsv; pseudo-bait runs vs pseudo-control runs drawn from the same control
set, so nothing is truly enriched) is copied, and in the pseudo-bait runs only, K = 100 randomly chosen proteins are
raised by a known fold change, 20 proteins at each log2 FC of 0.75, 1, 1.5, 2 and 3. The rest of the matrix,
including its missing values, noise and batch structure, stays as measured. These 100 proteins are the true
positives and every other protein is a true negative, so sensitivity and the false discovery proportion are both
known exactly.

Eligible proteins: human, a gene symbol that occurs once in the file, not a carboxylase or contaminant, and a
MaxLFQ intensity > 0 in at least 2 of the split's runs.
In each pseudo-bait run, for a spiked protein with fold change f = 2^log2FC:
  MaxLFQ Intensity, Intensity    x f; a run where the protein is missing gets the geometric mean of its observed
                                 values in the split's runs x f x lognormal noise (SD 0.2 on the log2 scale), so the
                                 spiked protein becomes detectable as a real interactor would
  Total Spectral Count           Poisson(count x f) (count = mean over the split's runs if 0); Spectral Count and
                                 Unique Spectral Count are binomial thinnings that keep their original ratios
  MSstats features (MSstats input) intensity x f; a missing feature gets its mean observed intensity x f
psm.tsv files (used only for DEqMS's PSM-count covariate) and combined_peptide.tsv (QC column only) are not changed.
The full combined_protein.csv, including the other baits' runs, is kept, because the multi-bait scores (MiST,
CompPASS) score the pseudo-bait against them.
Output: Results/Benchmark/spike.tsv (null.tsv format, so every tool runs it unchanged; keys <dataset>|SPIKEnnn_*),
        Results/Benchmark/spike/inputs/<dataset>__<name>/ (spiked inputs), spike/truth/<dataset>__<name>.tsv
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import numpy as np
import pandas as pd

B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
SP = f"{BM}/spike"
LFC = [0.75, 1, 1.5, 2, 3]
PER_LEVEL, SEED = 20, 7
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}


def spike_counts(cp, rows, g1, all_runs, f, rng):
    for s in g1:
        tot, spc, unq = f"{s} Total Spectral Count", f"{s} Spectral Count", f"{s} Unique Spectral Count"
        if tot not in cp:
            continue
        base = cp.loc[rows, tot].astype(float).values
        mean_all = cp.loc[rows, [f"{r} Total Spectral Count" for r in all_runs
                                 if f"{r} Total Spectral Count" in cp]].astype(float).mean(axis=1).values
        lam = np.where(base > 0, base, mean_all) * f
        new_tot = rng.poisson(lam)
        old_spc = cp.loc[rows, spc].astype(float).values if spc in cp else base
        p_spc = np.where(base > 0, np.clip(old_spc / np.maximum(base, 1), 0, 1), 1.0)
        new_spc = rng.binomial(new_tot, p_spc)
        cp.loc[rows, tot] = new_tot
        if spc in cp:
            cp.loc[rows, spc] = new_spc
        if unq in cp:
            old_unq = cp.loc[rows, unq].astype(float).values
            p_unq = np.where(old_spc > 0, np.clip(old_unq / np.maximum(old_spc, 1), 0, 1), 1.0)
            cp.loc[rows, unq] = rng.binomial(new_spc, p_unq)


def spike_intensity(cp, rows, g1, all_runs, f, rng):
    lfq_all = cp.loc[rows, [f"{r} MaxLFQ Intensity" for r in all_runs]].astype(float).replace(0, np.nan)
    gmean = np.exp2(np.log2(lfq_all).mean(axis=1)).values
    for col_suffix in (" MaxLFQ Intensity", " Intensity"):
        for s in g1:
            c = f"{s}{col_suffix}"
            if c not in cp:
                continue
            v = cp.loc[rows, c].astype(float).values
            fill = gmean * np.exp2(rng.normal(0, 0.2, len(rows)))
            cp.loc[rows, c] = np.where(v > 0, v, fill) * f


def main():
    null = pd.read_csv(f"{BM}/null.tsv", sep="\t")
    os.makedirs(f"{SP}/truth", exist_ok=True)
    rng = np.random.default_rng(SEED)
    out = []
    for inp, nn in null.groupby("inputs_dir", sort=False):
        cp0 = pd.read_csv(f"{inp}/combined_protein.csv", low_memory=False)
        gene = cp0.Gene.fillna("").astype(str)
        uniq = gene.map(gene.value_counts()) == 1
        ok_base = (cp0.Organism == "Homo sapiens") & uniq & (gene != "") & ~gene.isin(BACKGROUND) & \
            ~cp0.Protein.astype(str).str.contains("contam_|Cont_|Reverse", regex=True)
        for n in nn.itertuples():
            g1, g2 = n.group1_cols.split(","), n.group2_cols.split(",")
            runs = g1 + g2
            name = n.name.replace("NULL", "SPIKE")
            tag = f"{n.dataset}__{name}"
            idir = f"{SP}/inputs/{tag}"
            if os.path.exists(f"{idir}/DONE"):
                out.append(dict(n._asdict(), name=name, inputs_dir=idir, out_dir=f"{SP}/{n.dataset}/{name}",
                                source_null=n.name))
                continue
            os.makedirs(f"{idir}/msstats", exist_ok=True)
            lfq = cp0[[f"{r} MaxLFQ Intensity" for r in runs]].astype(float)
            elig = np.flatnonzero((ok_base & ((lfq > 0).sum(axis=1) >= 2)).values)
            k = PER_LEVEL * len(LFC)
            pick = rng.choice(elig, size=min(k, len(elig)), replace=False)
            lev = np.repeat(LFC, PER_LEVEL)[: len(pick)]
            cp = cp0.copy()
            for L in LFC:
                rows = cp.index[pick[lev == L]]
                spike_counts(cp, rows, g1, runs, 2.0 ** L, rng)
                spike_intensity(cp, rows, g1, runs, 2.0 ** L, rng)
            cp.to_csv(f"{idir}/combined_protein.csv", index=False)
            truth = pd.DataFrame({"Gene": gene.values[pick], "Protein": cp0.Protein.values[pick], "log2FC": lev,
                                  "baseline_log2_lfq": np.log2(lfq.iloc[pick, len(g1):].replace(0, np.nan))
                                  .mean(axis=1).values,
                                  "n_detected_before": (lfq.iloc[pick] > 0).sum(axis=1).values})
            truth.to_csv(f"{SP}/truth/{tag}.tsv", sep="\t", index=False)
            fcmap = dict(zip(truth.Protein, 2.0 ** truth.log2FC))
            for s in runs:
                src = f"{inp}/msstats/{s}.csv"
                dst = f"{idir}/msstats/{s}.csv"
                if not os.path.exists(src):
                    continue
                if s not in g1:
                    if not os.path.lexists(dst):
                        os.symlink(src, dst)
                    continue
                ms = pd.read_csv(src, low_memory=False)
                fc = ms.ProteinName.map(fcmap)
                hit = fc.notna()
                if hit.any():
                    # missing features get the feature's mean observed intensity over the split's runs
                    feat = ["ProteinName", "PeptideSequence", "PrecursorCharge"]
                    allf = pd.concat([pd.read_csv(f"{inp}/msstats/{r}.csv", low_memory=False,
                                                  usecols=feat + ["Intensity"]).query("ProteinName in @fcmap")
                                      for r in runs if os.path.exists(f"{inp}/msstats/{r}.csv")])
                    fmean = allf.groupby(feat).Intensity.mean()
                    key = pd.MultiIndex.from_frame(ms.loc[hit, feat])
                    base = ms.loc[hit, "Intensity"].astype(float)
                    base = base.where(base > 0, pd.Series(fmean.reindex(key).values, index=base.index))
                    ms.loc[hit, "Intensity"] = base * fc[hit]
                ms.to_csv(dst, index=False)
            if os.path.exists(f"{inp}/combined_peptide.tsv") and not os.path.lexists(f"{idir}/combined_peptide.tsv"):
                os.symlink(f"{inp}/combined_peptide.tsv", f"{idir}/combined_peptide.tsv")
            open(f"{idir}/DONE", "w").close()
            out.append(dict(n._asdict(), name=name, inputs_dir=idir, out_dir=f"{SP}/{n.dataset}/{name}",
                            source_null=n.name))
            print(tag, len(pick), "spiked of", len(elig), "eligible", flush=True)
    t = pd.DataFrame(out).drop(columns="Index")
    t.to_csv(f"{BM}/spike.tsv", sep="\t", index=False)
    print(f"{len(t)} spike-in comparisons")


if __name__ == "__main__":
    main()
