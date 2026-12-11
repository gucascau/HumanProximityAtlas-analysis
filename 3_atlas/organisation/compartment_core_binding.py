#!/usr/bin/env python3
"""Core binding proteins of each subcellular compartment, defined from the baits' UniProt localization.

Baits: bait genes of QC-passing comparisons (PXD058982 left out) grouped by primary UniProt localization
class; compartments with >= MIN_BAITS baits. Gene level: a bait binds a protein if any of its comparisons
calls it (adj. P <= 0.05, logFC > 0.25); quantified = present in any of its comparisons. Bait and background
carboxylases excluded.
Core binding protein of compartment C:
  share of C's baits binding, among C's baits that quantified it, >= MIN_SHARE, and >= MIN_N baits
  bound by baits from >= MIN_PROJ projects
  enriched vs baits of all other compartments (Fisher exact, one-sided; BH <= 0.05; odds ratio >= MIN_OR)
Output: Results/BaitInteractomes/integrated/compartment_core/
  compartment_core_binding.tsv (all tested protein x compartment rows with statistics), compartment_core_list.tsv
  (core proteins), and figures/fig_compartment_core.{pdf,png} (compartments x top core proteins ranked by the
  Wilson lower 95% bound of the share; value = share of the compartment's baits binding)
Usage: python3 compartment_core_binding.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/compartment_core"
FIG = f"{B}/Results/BaitInteractomes/figures"
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_BAITS, MIN_SHARE, MIN_N, MIN_PROJ, MIN_OR, N_SHOW = 15, 0.25, 5, 2, 3, 8
RENAME = {"Plasma membrane/junction": "Plasma membrane", "Endoplasmic reticulum": "ER"}
MM = 1 / 25.4
INK, INK2 = "#2b2a27", "#52514e"


def main():
    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(DROP)].set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene) & ~long.prey.isin(BACKGROUND)]
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    long["PXD"] = long.comparison_id.map(summ.PXD_ID)

    g = long.groupby(["prey", "bait_gene"]).bind.max().unstack()       # NaN = not quantified
    tested, bound = g.notna(), g.eq(True)
    loc = pd.Series(g.columns.map(ann.location_class), index=g.columns).replace(RENAME)
    comps = [c for c, n in loc.value_counts().items() if n >= MIN_BAITS and c not in ("Other/unclassified", "Not in UniProt")]
    bait_proj = long[long.bind].groupby(["prey", "bait_gene"]).PXD.first()

    rows = []
    for c in comps:
        inc = (loc == c).values
        nb, nt = bound.loc[:, inc].sum(axis=1), tested.loc[:, inc].sum(axis=1)
        ob, ot = bound.loc[:, ~inc].sum(axis=1), tested.loc[:, ~inc].sum(axis=1)
        cbaits = set(loc.index[inc])
        for p in nb.index[nb > 0]:
            o, pv = fisher_exact([[nb[p], nt[p] - nb[p]], [ob[p], ot[p] - ob[p]]], alternative="greater")
            pr = bait_proj.loc[p] if p in bait_proj.index.get_level_values(0) else pd.Series(dtype=str)
            nproj = pr[pr.index.isin(cbaits)].nunique()
            rows.append(dict(compartment=c, protein=p, n_compartment_baits=int(inc.sum()), n_binding=int(nb[p]),
                             n_quantified=int(nt[p]), share=nb[p] / nt[p], n_projects=int(nproj),
                             share_other_compartments=ob[p] / ot[p] if ot[p] else np.nan, odds_ratio=o, P=pv,
                             protein_location=ann.location_class.get(p)))
    r = pd.DataFrame(rows)
    z = 1.96                                                    # Wilson lower bound: ranks by share AND support
    n, ph = r.n_quantified, r.share
    r["share_lower95"] = (ph + z * z / (2 * n) - z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))) / (1 + z * z / n)
    r["BH"] = r.groupby("compartment").P.transform(lambda x: multipletests(x, method="fdr_bh")[1])
    r["core"] = ((r.share >= MIN_SHARE) & (r.n_binding >= MIN_N) & (r.n_projects >= MIN_PROJ) & (r.BH <= 0.05)
                 & (r.odds_ratio >= MIN_OR))
    r["protein_location_matches"] = r.protein_location.replace(RENAME) == r.compartment
    r = r.sort_values(["compartment", "core", "share_lower95"], ascending=[True, False, False])
    r.to_csv(f"{OUT}/compartment_core_binding.tsv", sep="\t", index=False)
    core = r[r.core].copy()
    core.to_csv(f"{OUT}/compartment_core_list.tsv", sep="\t", index=False)

    summ_c = core.groupby("compartment").agg(n_core=("protein", "size"), same_location=("protein_location_matches", "mean"),
                                             median_share=("share", "median"))
    summ_c.insert(0, "n_baits", [int((loc == c).sum()) for c in summ_c.index])
    order = [c for c in loc.value_counts().index if c in summ_c.index]
    print(summ_c.loc[order].round(2).to_string())
    for c in order:
        top = core[core.compartment == c].sort_values("share_lower95", ascending=False).head(12)
        print(f"  {c}: " + ", ".join(f"{p} ({b}/{q})" for p, b, q in zip(top.protein, top.n_binding, top.n_quantified)))

    # figure: compartments x top core proteins (share of the compartment's baits binding)
    cols, owner = [], []
    for c in order:
        top = core[core.compartment == c].sort_values("share_lower95", ascending=False)
        top = [p for p in top.protein if p not in cols][:N_SHOW]
        cols += top
        owner += [c] * len(top)
    mat = pd.DataFrame(0.0, index=order, columns=cols)
    for c in order:
        inc = (loc == c).values
        nb = bound.loc[cols, inc].sum(axis=1)
        nt = tested.loc[cols, inc].sum(axis=1)
        mat.loc[c] = (nb / nt).where(nt >= 3).values           # < 3 baits quantified it: not shown
    mat.to_csv(f"{FIG}/fig_compartment_core_source_data.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(max(110, 2.3 * len(cols) + 40) * MM, 48 * MM))
    cmap = sns.light_palette("#184f95", as_cmap=True)
    cmap.set_bad("#ffffff")
    hm = ax.imshow(np.ma.masked_invalid(mat.values.astype(float)), aspect="auto", cmap=cmap, vmin=0, vmax=1,
                   interpolation="nearest")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{c} ({int(summ_c.loc[c, 'n_baits'])} baits; {int(summ_c.loc[c, 'n_core'])} core)" for c in order],
                       fontsize=6, color=INK2)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=90, fontsize=5.2, color=INK2)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    start = 0
    for i, c in enumerate(order):
        k = owner.count(c)
        ax.add_patch(plt.Rectangle((start - 0.5, i - 0.5), k, 1, fill=False, edgecolor=INK, lw=0.6))
        if start:
            ax.axvline(start - 0.5, color="white", lw=0.8)
        start += k
    for i in range(len(order) - 1):
        ax.axhline(i + 0.5, color="white", lw=0.8)
    cb = fig.colorbar(hm, ax=ax, fraction=0.015, pad=0.01)
    cb.set_label("Share of compartment\nbaits binding", fontsize=5.8, color=INK2)
    cb.ax.tick_params(labelsize=5.5, length=2)
    cb.outline.set_visible(False)
    ax.set_xlabel(f"Top {N_SHOW} core binding proteins per compartment (bound by >= {MIN_SHARE:.0%} of the compartment's "
                  f"baits, >= {MIN_PROJ} projects, enriched vs other compartments); white = quantified in < 3 baits of the row",
                  fontsize=6, color=INK2)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_compartment_core.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
