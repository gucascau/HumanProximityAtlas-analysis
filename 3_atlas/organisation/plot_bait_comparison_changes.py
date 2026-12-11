#!/usr/bin/env python3
"""How a bait's binding proteins change across its QC-passing comparisons (conditions, mutants, tags,
projects), for baits with many comparisons.

Per bait: rows = comparisons (label: condition, project), columns = proteins binding in >= MIN_K of the
bait's comparisons (top MAX_COLS by frequency, then median logFC); cell = logFC if binding (adj. P <= 0.05,
logFC > 0.25), light grey if quantified but not binding, white if not quantified. Rows and columns are
clustered on the binding pattern (Jaccard, average linkage). Side bar: binding proteins per comparison.
Summary per bait: core proteins (binding in >= CORE of comparisons where quantified... and >= CORE of all),
variable proteins, median pairwise Jaccard.
PXD058982 (re-deposit of PXD013527) is left out.
Output: Results/BaitInteractomes/integrated/bait_comparison_changes/
  <BAIT>_comparison_heatmap.{pdf,png}, <BAIT>_matrix.tsv, summary.tsv
Usage: python3 plot_bait_comparison_changes.py [BAIT ...]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from scipy.cluster.hierarchy import dendrogram, linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/bait_comparison_changes"
BAITS = ["VHL", "TARDBP", "TPMT", "TERF2IP", "PPP3CA", "LMNA", "EXD2"]
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_K, MAX_COLS, CORE = 2, 60, 0.8
INK, INK2 = "#2b2a27", "#52514e"
TESTED, NOTQ = "#e8e7e2", "#ffffff"
MM = 1 / 25.4


def order(mat):
    if len(mat) < 3:
        return list(range(len(mat)))
    d = pdist(mat.astype(bool).values, "jaccard")
    d = np.nan_to_num(d, nan=1.0)
    return dendrogram(linkage(d, "average"), no_plot=True)["leaves"]


def main():
    baits = sys.argv[1:] or BAITS
    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.bait_gene.isin(baits) & ~summ.PXD_ID.isin(DROP)].set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene) & ~long.prey.isin(BACKGROUND)]
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)

    rows = []
    for bait in baits:
        comps = summ[summ.bait_gene == bait]
        if len(comps) < 2:
            continue
        d = long[long.comparison_id.isin(comps.index)]
        lfc = d.pivot(index="comparison_id", columns="prey", values="max_logFC")
        bnd = d.pivot(index="comparison_id", columns="prey", values="bind").reindex_like(lfc)
        tested = lfc.notna()
        bound = bnd.eq(True)
        nbind = bound.sum(axis=1)
        freq = bound.sum()
        frac_tested = bound.sum() / tested.sum()
        core = freq.index[(freq >= CORE * len(comps))]
        variable = freq.index[(freq >= 1) & (freq < CORE * len(comps))]
        jac = 1 - pdist(bound.loc[:, freq > 0].values, "jaccard")
        rows.append(dict(bait_gene=bait, n_comparisons=len(comps), projects=";".join(sorted(comps.PXD_ID.unique())),
                         technologies=";".join(sorted(comps.technology.dropna().unique())),
                         binding_per_comparison_median=int(nbind.median()),
                         binding_per_comparison_range=f"{nbind.min()}-{nbind.max()}",
                         union_binding=int((freq > 0).sum()), core_proteins=len(core),
                         core_examples=", ".join(freq[core].sort_values(ascending=False).index[:12]),
                         variable_proteins=len(variable), median_pairwise_jaccard=float(np.median(jac))))

        cols = freq[freq >= MIN_K].index
        med = lfc.where(bound).median()
        cols = sorted(cols, key=lambda p: (-freq[p], -med[p]))[:MAX_COLS]
        b = bound[cols]
        ri, ci = order(b), order(b.T)
        rix, cix = b.index[ri], [cols[i] for i in ci]
        lab = [f"{comps.loc[c, 'bait_condition']}  [{comps.loc[c, 'PXD_ID']}]" for c in rix]
        state = np.where(bound.loc[rix, cix], lfc.loc[rix, cix].clip(0, 6), np.where(tested.loc[rix, cix], -1, -2))
        pd.DataFrame(state, index=lab, columns=cix).to_csv(f"{OUT}/{bait}_matrix.tsv", sep="\t")

        h = max(30, 3.6 * len(rix) + 22)
        w = max(70, 2.3 * len(cix) + 70)
        fig = plt.figure(figsize=(w * MM, h * MM))
        gs = fig.add_gridspec(1, 3, width_ratios=[len(cix), max(3, len(cix) * 0.12), 1.2], wspace=0.04)
        ax = fig.add_subplot(gs[0])
        blues = sns.light_palette("#184f95", n_colors=64)
        cmap = ListedColormap([NOTQ, TESTED] + [matplotlib.colors.to_hex(c) for c in blues[8:]])
        # map: -2 -> not quantified, -1 -> tested, 0..6 logFC -> blues
        norm_state = np.where(state < 0, state + 2, 2 + state / 6 * (len(blues) - 9))
        ax.imshow(norm_state, aspect="auto", cmap=cmap, vmin=0, vmax=len(blues) - 7, interpolation="nearest")
        ax.set_yticks(range(len(rix)))
        ax.set_yticklabels(lab, fontsize=5.2 if len(rix) > 15 else 6, color=INK2)
        ax.set_xticks(range(len(cix)))
        ax.set_xticklabels(cix, rotation=90, fontsize=5.2, color=INK2)
        ax.tick_params(length=0, pad=1.5)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"{bait}: {len(rix)} comparisons ({rows[-1]['projects']}); {len(cix)} of {int((freq > 0).sum())} "
                     f"binding proteins shown (bound in >= {MIN_K} comparisons); core (>= {CORE:.0%}) = {len(core)}",
                     loc="left", fontsize=6.5, color=INK)
        axb = fig.add_subplot(gs[1], sharey=ax)
        axb.barh(range(len(rix)), nbind.loc[rix].values, color="#2a78d6", height=0.7)
        axb.tick_params(left=False, labelleft=False, labelsize=5.5, length=2)
        axb.set_xlabel("binding\nproteins", fontsize=5.5, color=INK2)
        for sp in ("top", "right", "left"):
            axb.spines[sp].set_visible(False)
        cax = fig.add_subplot(gs[2])
        cax.set_axis_off()
        cb_ax = cax.inset_axes([0.2, 0.45, 0.6, 0.5])
        sm = matplotlib.cm.ScalarMappable(cmap=ListedColormap([matplotlib.colors.to_hex(c) for c in blues[8:]]),
                                          norm=matplotlib.colors.Normalize(0, 6))
        cb = fig.colorbar(sm, cax=cb_ax)
        cb.set_label("logFC (binding)", fontsize=5.5, color=INK2)
        cb.ax.tick_params(labelsize=5, length=2)
        cb.outline.set_visible(False)
        cax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=TESTED, label="tested,\nnot binding"),
                            plt.Rectangle((0, 0), 1, 1, facecolor=NOTQ, edgecolor="#b4b2a9", label="not\nquantified")],
                   loc="lower center", fontsize=5, frameon=False, bbox_to_anchor=(0.5, 0.0))
        for ext in ("pdf", "png"):
            fig.savefig(f"{OUT}/{bait}_comparison_heatmap.{ext}", dpi=350, bbox_inches="tight")
        plt.close(fig)

    s = pd.DataFrame(rows)
    s.to_csv(f"{OUT}/summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 80):
        print(s.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
