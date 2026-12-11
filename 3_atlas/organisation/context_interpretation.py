#!/usr/bin/env python3
"""Interpreting context-dependent binding proteins.

Comparisons: QC-passing, >= MIN_CALLS binding proteins (adj. P <= 0.05, logFC > 0.25), PXD058982 left out,
background carboxylases and the bait removed.
1 Neighbourhood vs protein agreement, per pair of comparisons:
    protein     Jaccard of binding proteins
    compartment cosine similarity of the binding proteins' primary UniProt localization composition
    complex     Jaccard of CORUM complexes with >= 2 bound subunits
  pair groups: same bait within study | same bait between studies | different baits, same bait
  localization | different baits, random (N_RANDOM sampled pairs)
2 Why a protein bound in comparison i is not called in comparison j of the same bait: state in j =
    not quantified | sub-threshold (logFC > 0.25 and 0.05 < adj. P <= 0.2, or adj. P <= 0.05 and
    0 < logFC <= 0.25) | not enriched (otherwise)
  split by within- vs between-study pairs; per bait, and overall as the mean of the per-bait shares.
Output: Results/BaitInteractomes/integrated/context_interpretation/ (tables) and
        Results/BaitInteractomes/figures/fig_context_interpretation.{pdf,png}
Usage: python3 context_interpretation.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import itertools
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

sys.path.insert(0, _CODE + "/3_atlas/network_comparison")
import annotate_binding_proteins as ab  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/context_interpretation"
FIG = f"{B}/Results/BaitInteractomes/figures"
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_CALLS, N_RANDOM, SEED = 10, 3000, 0
MM = 1 / 25.4
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"
GROUPS = ["same bait, within study", "same bait, between studies", "different baits, same localization",
          "different baits, random"]
GCOL = ["#184f95", "#eb6834", "#86b6ef", "#b4b2a9"]


def main():
    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans", "axes.edgecolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6})
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(DROP)].set_index("comparison_id")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene) & ~long.prey.isin(BACKGROUND)]
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    calls = long.groupby("comparison_id").bind.sum()
    keep = calls.index[calls >= MIN_CALLS]
    long = long[long.comparison_id.isin(keep)]
    meta = summ.loc[keep, ["bait_gene", "PXD_ID"]]
    meta["bait_loc"] = meta.bait_gene.map(ann.location_class)

    bound = long[long.bind].groupby("comparison_id").prey.apply(frozenset)
    # compartment composition vectors
    locs = sorted(ann.location_class.dropna().unique())
    li = {l: i for i, l in enumerate(locs)}
    comp = {}
    for cid, s in bound.items():
        v = np.zeros(len(locs))
        for p in s:
            l = ann.location_class.get(p)
            if isinstance(l, str):
                v[li[l]] += 1
        comp[cid] = v / (np.linalg.norm(v) or 1)
    # CORUM complexes with >= 2 bound subunits
    m, _ = ab.symbol_mapper()
    cor = pd.read_csv(f"{B}/Datasets/PublishedNetwork/CORUM/corum_humanComplexes.txt", sep="\t", dtype=str,
                      usecols=["complex_name", "subunits_gene_name"]).fillna("")
    members = {}
    for name, genes in zip(cor.complex_name, cor.subunits_gene_name):
        for g in {m(x) for x in genes.split(";") if x}:
            members.setdefault(g, set()).add(name)
    cplx = {}
    for cid, s in bound.items():
        cnt = {}
        for p in s:
            for c in members.get(m(p), ()):
                cnt[c] = cnt.get(c, 0) + 1
        cplx[cid] = frozenset(c for c, k in cnt.items() if k >= 2)

    def jac(a, b):
        return len(a & b) / len(a | b) if (a | b) else np.nan

    def sims(i, j):
        return jac(bound[i], bound[j]), float(comp[i] @ comp[j]), jac(cplx[i], cplx[j])

    rows = []
    by_bait = meta.groupby("bait_gene").groups
    for bait, ids in by_bait.items():
        for i, j in itertools.combinations(sorted(ids), 2):
            grp = GROUPS[0] if meta.loc[i, "PXD_ID"] == meta.loc[j, "PXD_ID"] else GROUPS[1]
            rows.append((bait, i, j, grp, *sims(i, j)))
    rng = np.random.default_rng(SEED)
    ids = np.array(meta.index)
    n_same_loc = n_rand = 0
    while n_same_loc < N_RANDOM or n_rand < N_RANDOM:
        i, j = rng.choice(ids, 2, replace=False)
        if meta.loc[i, "bait_gene"] == meta.loc[j, "bait_gene"]:
            continue
        same_loc = meta.loc[i, "bait_loc"] == meta.loc[j, "bait_loc"] and isinstance(meta.loc[i, "bait_loc"], str)
        if same_loc and n_same_loc < N_RANDOM:
            rows.append(("", i, j, GROUPS[2], *sims(i, j)))
            n_same_loc += 1
        elif n_rand < N_RANDOM:
            rows.append(("", i, j, GROUPS[3], *sims(i, j)))
            n_rand += 1
    pairs = pd.DataFrame(rows, columns=["bait_gene", "comparison_A", "comparison_B", "group", "protein", "compartment",
                                        "complex"])
    pairs.to_csv(f"{OUT}/pair_similarity.tsv.gz", sep="\t", index=False)

    # gene-level medians for same-bait groups (each bait counts once), pair-level for baselines
    gl = pairs[pairs.group.isin(GROUPS[:2])].groupby(["group", "bait_gene"])[["protein", "compartment", "complex"]].median()
    base = pairs[pairs.group.isin(GROUPS[2:])]
    summary = []
    for g in GROUPS:
        x = gl.loc[g] if g in GROUPS[:2] else base[base.group == g]
        summary.append(dict(group=g, n=len(x), **{f"median_{k}": x[k].median() for k in ("protein", "compartment", "complex")}))
    summary = pd.DataFrame(summary)
    # between-study retention relative to within-study, and above random baseline
    w, bt, rnd = (summary.set_index("group").loc[g] for g in (GROUPS[0], GROUPS[1], GROUPS[3]))
    for k in ("protein", "compartment", "complex"):
        summary.loc[summary.group == GROUPS[1], f"retained_{k}"] = (bt[f"median_{k}"] - rnd[f"median_{k}"]) / \
            (w[f"median_{k}"] - rnd[f"median_{k}"])
    both = gl.loc[GROUPS[0]].join(gl.loc[GROUPS[1]], lsuffix="_w", rsuffix="_b", how="inner")
    summary.to_csv(f"{OUT}/similarity_summary.tsv", sep="\t", index=False)

    # 2 absence decomposition
    st = long.set_index(["comparison_id", "prey"])
    absent = []
    for bait, ids in by_bait.items():
        ids = sorted(ids)
        for i, j in itertools.permutations(ids, 2):
            miss = bound[i] - bound[j]
            if not miss:
                continue
            same = meta.loc[i, "PXD_ID"] == meta.loc[j, "PXD_ID"]
            q = st.reindex(pd.MultiIndex.from_product([[j], sorted(miss)]))
            lfc, padj = q.max_logFC.values, q.FinaladjP_FisherCorrected.values
            notq = np.isnan(lfc)
            sub = ~notq & (((lfc > 0.25) & (padj > 0.05) & (padj <= 0.2)) | ((padj <= 0.05) & (lfc > 0) & (lfc <= 0.25)))
            absent.append(dict(bait_gene=bait, pair="within study" if same else "between studies", n=len(miss),
                               not_quantified=int(notq.sum()), sub_threshold=int(sub.sum()),
                               not_enriched=int((~notq & ~sub).sum())))
    ab_df = pd.DataFrame(absent)
    dec = ab_df.groupby(["bait_gene", "pair"])[["not_quantified", "sub_threshold", "not_enriched"]].sum()
    dec = dec.div(dec.sum(axis=1), axis=0)
    dec.to_csv(f"{OUT}/absence_decomposition_by_bait.tsv", sep="\t")
    overall = dec.groupby("pair").mean()                         # each bait counts once; shares sum to 1
    overall.to_csv(f"{OUT}/absence_decomposition_overall.tsv", sep="\t")

    print(f"comparisons used: {len(meta)} ({meta.bait_gene.nunique()} baits); same-bait baits within {gl.loc[GROUPS[0]].shape[0]}, "
          f"between {gl.loc[GROUPS[1]].shape[0]}, both {len(both)}")
    print(summary.round(3).to_string(index=False))
    for k in ("protein", "compartment", "complex"):
        p = mannwhitneyu(both[f"{k}_w"], both[f"{k}_b"]).pvalue if len(both) > 3 else np.nan
        print(f"  {k}: within {both[f'{k}_w'].median():.2f} vs between {both[f'{k}_b'].median():.2f} (genes with both; MWU P={p:.2g})")
    print("absence decomposition (mean of per-bait shares):")
    print(overall.round(3).to_string())

    # figure
    fig, axes = plt.subplots(1, 3, figsize=(180 * MM, 62 * MM), gridspec_kw={"width_ratios": [1.1, 0.85, 1.15], "wspace": 0.6})
    ax = axes[0]
    lv = ["protein", "complex", "compartment"]
    x = np.arange(len(lv))
    wdt = 0.2
    for k, (g, c) in enumerate(zip(GROUPS, GCOL)):
        vals = [summary.set_index("group").loc[g, f"median_{l}"] for l in lv]
        ax.bar(x + (k - 1.5) * wdt, vals, wdt * 0.92, color=c, label=g)
    ax.set_xticks(x)
    ax.set_xticklabels(["Proteins\n(Jaccard)", "Complexes\n(Jaccard)", "Compart-\nments\n(cosine)"], fontsize=5.8)
    ax.set_ylabel("Median similarity between comparisons")
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, fontsize=5.3, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, handlelength=1,
              columnspacing=0.8)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title("a  Similarity by level", loc="left", fontweight="bold", color=INK, fontsize=7)

    ax = axes[1]
    ret = [summary.set_index("group").loc[GROUPS[1], f"retained_{l}"] for l in lv]
    ax.bar(x, ret, 0.55, color=["#86b6ef", "#4f8fdb", "#184f95"])
    for i, v in enumerate(ret):
        ax.text(i, v + 0.02, f"{v:.0%}", ha="center", va="bottom", fontsize=6, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(["Proteins", "Complexes", "Compart-\nments"], fontsize=5.8)
    ax.set_ylim(0, 1.1)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_ylabel("Between-study similarity retained\n(above random, relative to within study)")
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title("b  Neighbourhood is conserved\n    better than proteins", loc="left", fontweight="bold", color=INK, fontsize=7)

    ax = axes[2]
    cats = [("not_quantified", "not quantified", "#ffffff"), ("sub_threshold", "sub-threshold", "#86b6ef"),
            ("not_enriched", "quantified, not enriched", "#184f95")]
    for r, pair in enumerate(["within study", "between studies"]):
        left = 0
        for k, lab, c in cats:
            v = overall.loc[pair, k]
            ax.barh(r, v, left=left, color=c, edgecolor="#b4b2a9" if c == "#ffffff" else "white", lw=0.6, height=0.6,
                    label=lab if r == 0 else None)
            if v > 0.06:
                ax.text(left + v / 2, r, f"{v:.0%}", ha="center", va="center", fontsize=6,
                        color="white" if c == "#184f95" else INK)
            left += v
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Within study", "Between\nstudies"])
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_xlabel("Binding proteins missing in another comparison\nof the same bait (mean over baits)")
    ax.legend(frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.45, -0.32), ncol=2, handlelength=1)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title("c  Why a binding protein is missing", loc="left", fontweight="bold", color=INK, fontsize=7)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_context_interpretation.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
