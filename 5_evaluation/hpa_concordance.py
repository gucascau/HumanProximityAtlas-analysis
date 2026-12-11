#!/usr/bin/env python3
"""Agreement of proximity-map localisation with Human Protein Atlas imaging, as a function of prediction strength,
for proteins the Human Cell Map does not cover (the atlas's new localisations).

HPA imaging (subcellular_location.tsv; Enhanced / Supported / Approved) is independent of all proximity data and was
never used to build or name the map (components are named from UniProt). Predictions from
protein_localization_predictions.tsv (proximity_map.py). Agreement = predicted coarse compartment among the
protein's HPA coarse compartments. Baseline: predictions permuted among the proteins of the same bin (keeps the
compartment mix), 500 permutations.
Groups: all predictions; not in Human Cell Map v1; not in HCM and no UniProt location; each by NMF score bin
(component share) and by confidence tier; also restricted to HPA Enhanced/Supported reliability.
Figure (plot mode): FigS_hpa_concordance.{png,pdf} - left, agreement by confidence tier for the three groups (95% Wilson
CI; dash = permuted baseline; n above each point); right, agreement by NMF score bin, observed vs baseline, for all
proteins and proteins not in HCM. Uses all HPA reliability grades (Enhanced/Supported/Approved) so the smallest group
has usable numbers. Assembled into ED_atlas_validation by ed_atlas_figures.py.
Output: Results/BaitInteractomes/integrated/hpa_concordance/{by_score.tsv, by_confidence.tsv, summary.txt, FigS_*}
Usage: python3 hpa_concordance.py   |   python3 hpa_concordance.py plot   (figure only, from the saved tables)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proximity_map import IN, NO_PRED, coarse_set  # noqa: E402

OUT = f"{IN}/hpa_concordance"
BINS = [0, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0001]
BIN_LABELS = ["<0.3", "0.3-0.4", "0.4-0.5", "0.5-0.6", "0.6-0.8", ">=0.8"]


def agree(d, rng, n_perm=500):
    pr = d.predicted_compartment.values
    truth = [coarse_set(t) for t in d.HPA_location]
    obs = np.mean([p in t for p, t in zip(pr, truth)])
    perm = [np.mean([p in t for p, t in zip(rng.permutation(pr), truth)]) for _ in range(n_perm)]
    return obs, float(np.mean(perm)), float(np.percentile(perm, 97.5))


def wilson(p, n, z=1.96):
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def main():
    os.makedirs(OUT, exist_ok=True)
    df = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t")
    df = df[~df.predicted_compartment.isin([NO_PRED, "Unassigned"]) & df.HPA_location.notna()
            & df.HPA_reliability.isin(["Enhanced", "Supported", "Approved"])].copy()
    df = df[df.HPA_location.map(lambda t: bool(coarse_set(t)))]
    df["score_bin"] = pd.cut(df.score, BINS, labels=BIN_LABELS, right=False)
    groups = {"all": df, "not in HCM": df[~df.in_HumanCellMap],
              "not in HCM, no UniProt location": df[~df.in_HumanCellMap & df.no_UniProt_location]}
    rng = np.random.default_rng(5)
    rows, crows = [], []
    for rel_name, rel in (("Enhanced/Supported/Approved", None), ("Enhanced/Supported", ["Enhanced", "Supported"])):
        for g, d0 in groups.items():
            d0 = d0 if rel is None else d0[d0.HPA_reliability.isin(rel)]
            for b, d in d0.groupby("score_bin", observed=True):
                if len(d) < 15:
                    continue
                o, bl, bh = agree(d, rng)
                lo, hi = wilson(o, len(d))
                rows.append(dict(hpa_reliability=rel_name, group=g, score_bin=b, n=len(d), agreement=o, lo=lo, hi=hi,
                                 baseline=bl, baseline_hi=bh))
            for c in ("High", "Medium", "Low"):
                d = d0[d0.confidence == c]
                if len(d) < 15:
                    continue
                o, bl, bh = agree(d, rng)
                lo, hi = wilson(o, len(d))
                crows.append(dict(hpa_reliability=rel_name, group=g, confidence=c, n=len(d), agreement=o, lo=lo, hi=hi,
                                  baseline=bl, fold=o / bl))
    bs, bc = pd.DataFrame(rows), pd.DataFrame(crows)
    bs.to_csv(f"{OUT}/by_score.tsv", sep="\t", index=False)
    bc.to_csv(f"{OUT}/by_confidence.tsv", sep="\t", index=False)
    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            print("HPA imaging agreement by confidence (baseline = permuted within tier)", file=out)
            print(bc.round(3).to_string(index=False), file=out)
            print("\nby NMF score bin", file=out)
            print(bs.round(3).to_string(index=False), file=out)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
    COL = {"all": "#184f95", "not in HCM": "#eb6834", "not in HCM, no UniProt location": "#8a8983"}
    LAB = {"all": "all proteins", "not in HCM": "not in Human Cell Map",
           "not in HCM, no UniProt location": "not in HCM, no UniProt location"}
    REL = "Enhanced/Supported/Approved"
    # drawn large because ED pages scale every panel to the page width (other panels are 13-17 in wide):
    # canvas x W, text/marks x F -> about 5 pt once placed on the 7.2 in page, like the neighbouring panels
    W, F = 1.8, 1.25
    bc = pd.read_csv(f"{OUT}/by_confidence.tsv", sep="\t")
    bs = pd.read_csv(f"{OUT}/by_score.tsv", sep="\t")
    bc, bs = bc[bc.hpa_reliability == REL], bs[bs.hpa_reliability == REL]

    def style(ax):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(MUTED)
            ax.spines[sp].set_linewidth(0.5)
        ax.tick_params(colors=INK2, labelsize=6 * F, length=2, width=0.5)
        ax.grid(axis="y", color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)

    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2 * W, 2.3 * W), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.3))
    tiers = ["High", "Medium", "Low"]
    for j, g in enumerate(COL):
        d = bc[bc.group == g].set_index("confidence").reindex(tiers)
        xx = np.arange(3) + (j - 1) * 0.24
        a1.errorbar(xx, 100 * d.agreement, yerr=[100 * (d.agreement - d.lo), 100 * (d.hi - d.agreement)], fmt="o",
                    ms=4 * F, color=COL[g], mec="white", mew=0.5, lw=0.8 * F, capsize=1.5 * F, label=LAB[g])
        a1.plot(xx, 100 * d.baseline, "_", ms=8 * F, mew=1.2 * F, color=COL[g], alpha=0.55)
        for x, r in zip(xx, d.itertuples()):
            a1.text(x, 100 * r.hi + 2, f"{r.n}", ha="center", fontsize=4.8 * F, color=INK2)
    a1.set_xticks(range(3))
    a1.set_xticklabels(tiers)
    a1.set_xlim(-0.5, 2.5)
    a1.set_ylim(0, 100)
    a1.set_xlabel("Confidence tier", fontsize=6.5 * F, color=INK2)
    a1.set_ylabel("Agrees with HPA imaging (%)", fontsize=6.5 * F, color=INK2)
    a1.legend(fontsize=5.4 * F, frameon=False, loc="upper right", handletextpad=0.3)
    a1.text(0.02, 0.03, "dash = permuted baseline; numbers = proteins", transform=a1.transAxes, fontsize=5 * F, color=MUTED)
    a1.set_title("Agreement by confidence tier", loc="left", fontsize=7 * F, color=INK, fontweight="bold")
    style(a1)

    for g in ("all", "not in HCM"):
        d = bs[bs.group == g]
        x = np.arange(len(d))
        a2.fill_between(x, 100 * d.lo, 100 * d.hi, color=COL[g], alpha=0.15, lw=0)
        a2.plot(x, 100 * d.agreement, "-o", ms=3 * F, lw=1.2 * F, color=COL[g], label=f"{LAB[g]}, observed")
        a2.plot(x, 100 * d.baseline, "--", lw=1 * F, color=COL[g], alpha=0.7, label=f"{LAB[g]}, permuted")
    labs = list(bs[bs.group == "all"].score_bin)
    a2.set_xticks(range(len(labs)))
    a2.set_xticklabels(labs)
    a2.set_ylim(0, 100)
    a2.set_xlabel("NMF component share (score)", fontsize=6.5 * F, color=INK2)
    a2.set_ylabel("Agrees with HPA imaging (%)", fontsize=6.5 * F, color=INK2)
    a2.legend(fontsize=5.2 * F, frameon=False, loc="lower left", ncol=2, columnspacing=0.8)
    a2.set_title("Agreement by prediction score", loc="left", fontsize=7 * F, color=INK, fontweight="bold")
    style(a2)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/FigS_hpa_concordance.{ext}", dpi=300, bbox_inches="tight")
    print(f"{OUT}/FigS_hpa_concordance.png")


if __name__ == "__main__":
    if sys.argv[1:] == ["plot"]:
        plot()
    else:
        main()
        plot()
