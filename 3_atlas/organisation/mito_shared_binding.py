#!/usr/bin/env python3
"""Shared binding proteins of the mitochondrial bait genes.

Mitochondrial baits: bait genes whose primary UniProt localization class is Mitochondrion (QC-passing
comparisons; PXD058982, a re-deposit of PXD013527, left out); sub-compartment from UniProt keywords
(outer membrane, inner membrane, else matrix/other). Gene level: a bait binds a protein if any of its
comparisons calls it (adj. P <= 0.05, logFC > 0.25); tested = quantified in any of its comparisons.
Per binding protein:
  frac_mito      mitochondrial baits binding / mitochondrial baits that quantified it
  frac_nonmito   same for all other baits
  odds ratio + Fisher P (BH) of binding by mito vs non-mito baits (among baits that quantified it)
  frac_mito_PXD018196 / frac_mito_other: the large mitochondrial study vs mito baits of other projects
  class (frac_mito >= SHARE and n >= MIN_N = shared):
         shared mito-specific         BH <= 0.05 and OR >= 4 vs non-mito baits
         shared, not testable         quantified in < MIN_NONMITO non-mito baits (specificity cannot be tested)
         shared, also non-mito baits  otherwise (e.g. outer-membrane / ER-contact proteins facing the cytosol)
Output: Results/BaitInteractomes/integrated/mito_baits/
  mito_baits.tsv, mito_shared_binding.tsv, heatmap_mito_shared.{png,pdf}
Usage: python3 mito_shared_binding.py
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
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/mito_baits"
CRAP = f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/crapome-matrix-v1.txt"
DROP = {"PXD058982"}
BIG = "PXD018196"
SHARE, MIN_N, MIN_NONMITO = 0.5, 10, 10
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#d3d1c7"
STATES = ["#ffffff", "#e8e7e2", "#184f95"]
INK, INK2 = "#2b2a27", "#52514e"


def subcompartment(kw):
    kw = str(kw)
    return ("outer membrane" if "Mitochondrion outer membrane" in kw else
            "inner membrane" if "Mitochondrion inner membrane" in kw else "matrix/other")


def main():
    os.makedirs(OUT, exist_ok=True)
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(DROP)].set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene)]
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)

    baits = sorted(summ.bait_gene.unique())
    mito = [g for g in baits if ann.location_class.get(g) == "Mitochondrion"]
    mb = pd.DataFrame({"bait_gene": mito})
    mb["subcompartment"] = mb.bait_gene.map(lambda g: subcompartment(ann.keywords.get(g)))
    mb["projects"] = mb.bait_gene.map(summ.groupby("bait_gene").PXD_ID.apply(lambda x: ";".join(sorted(set(x)))))
    mb["n_binding_proteins"] = mb.bait_gene.map(long[long.bind].groupby("bait_gene").prey.nunique()).fillna(0).astype(int)
    mb.to_csv(f"{OUT}/mito_baits.tsv", sep="\t", index=False)

    # gene-level: tested (1) / binding (2)
    g = long.groupby(["prey", "bait_gene"]).bind.max().unstack()      # NaN = not quantified
    tested, bound = g.notna(), g.eq(True)
    is_m = pd.Series(g.columns.isin(mito), index=g.columns)
    big = pd.Series(g.columns.isin(mb[mb.projects.str.contains(BIG)].bait_gene), index=g.columns)
    res = pd.DataFrame({
        "n_mito_binding": bound.loc[:, is_m].sum(axis=1), "n_mito_tested": tested.loc[:, is_m].sum(axis=1),
        "n_nonmito_binding": bound.loc[:, ~is_m].sum(axis=1), "n_nonmito_tested": tested.loc[:, ~is_m].sum(axis=1),
        "n_mito_PXD018196_binding": bound.loc[:, is_m & big].sum(axis=1),
        "n_mito_PXD018196_tested": tested.loc[:, is_m & big].sum(axis=1),
        "n_mito_other_binding": bound.loc[:, is_m & ~big].sum(axis=1),
        "n_mito_other_tested": tested.loc[:, is_m & ~big].sum(axis=1)})
    res = res[res.n_mito_binding > 0]
    for k in ("mito", "nonmito", "mito_PXD018196", "mito_other"):
        res[f"frac_{k}"] = res[f"n_{k}_binding"] / res[f"n_{k}_tested"].replace(0, np.nan)
    ors, ps = [], []
    for r in res.itertuples():
        t = [[r.n_mito_binding, r.n_mito_tested - r.n_mito_binding],
             [r.n_nonmito_binding, r.n_nonmito_tested - r.n_nonmito_binding]]
        o, p = fisher_exact(t, alternative="greater")
        ors.append(o)
        ps.append(p)
    res["odds_ratio_mito_vs_nonmito"], res["P"] = ors, ps
    res["BH"] = multipletests(res.P, method="fdr_bh")[1]
    crap = pd.read_csv(CRAP, sep="\t")
    res["HCM_control_frequency"] = res.index.map(crap.groupby("GENE").NUM_EXPT.max() / (crap.shape[1] - 4))
    res["prey_location_class"] = res.index.map(ann.location_class)
    res["prey_mito_subcompartment"] = [subcompartment(ann.keywords.get(p)) if ann.location_class.get(p) == "Mitochondrion"
                                       else "" for p in res.index]
    res["prey_function_class"] = res.index.map(ann.function_class)
    shared = (res.frac_mito >= SHARE) & (res.n_mito_binding >= MIN_N)
    specific = shared & (res.BH <= 0.05) & (res.odds_ratio_mito_vs_nonmito >= 4)
    untestable = shared & ~specific & (res.n_nonmito_tested < MIN_NONMITO)
    res["class"] = np.select([specific, untestable, shared],
                             ["shared mito-specific", "shared, not testable", "shared, also non-mito baits"], "")
    order = {"shared mito-specific": 0, "shared, not testable": 1, "shared, also non-mito baits": 2, "": 3}
    res = res.assign(_o=res["class"].map(order)).sort_values(["_o", "frac_mito"], ascending=[True, False]).drop(columns="_o")
    res.to_csv(f"{OUT}/mito_shared_binding.tsv", sep="\t")

    sel = res.index[res["class"] != ""]
    print(f"mitochondrial baits: {len(mito)} ({mb.subcompartment.value_counts().to_dict()}); "
          f"{(mb.projects.str.contains(BIG)).sum()} from {BIG}")
    print(f"binding proteins of mito baits: {len(res)}; shared (>= {SHARE:.0%} of mito baits that quantified it, "
          f">= {MIN_N} baits): {shared.sum()}; mito-specific: {specific.sum()}")
    sp = res[res["class"] == "shared mito-specific"]
    print("mito-specific shared: localization", sp.prey_location_class.value_counts().head(4).to_dict(),
          "| mito sub-compartment", sp.prey_mito_subcompartment.replace("", "non-mito").value_counts().to_dict())
    print(f"  median frac in {BIG} mito baits {sp.frac_mito_PXD018196.median():.2f}, in other projects' mito baits "
          f"{sp.frac_mito_other.median():.2f}; non-mito baits {sp.frac_nonmito.median():.2f}")
    for c in ("shared, not testable", "shared, also non-mito baits"):
        print(f"{c}: {(res['class'] == c).sum()}:", res.index[res["class"] == c].tolist())
    cols = ["n_mito_binding", "n_mito_tested", "frac_mito", "frac_mito_other", "frac_nonmito",
            "odds_ratio_mito_vs_nonmito", "prey_mito_subcompartment"]
    with pd.option_context("display.width", 220):
        print(sp[cols].head(30).round(2).to_string())

    # heatmap: shared proteins x mitochondrial baits (gene level, three states)
    m = (tested.astype(int) + bound.astype(int)).reindex(index=sel, columns=mito).fillna(0).astype(int)
    rl = linkage(pdist((m == 2).values, "jaccard"), "average")
    cl = linkage(pdist((m == 2).values.T, "jaccard"), "average")
    sub = mb.set_index("bait_gene").subcompartment
    sub_map = {"matrix/other": SLOTS[0], "inner membrane": SLOTS[1], "outer membrane": SLOTS[2]}
    src = pd.Series(np.where(mb.set_index("bait_gene").projects.str.contains(BIG), BIG, "other projects"), index=sub.index)
    src_map = {BIG: "#8f8d85", "other projects": SLOTS[3]}
    col_colors = pd.DataFrame({"Bait sub-compartment": sub.map(sub_map), "Project": src.map(src_map)}).loc[mito]
    prey_sub = res.loc[sel, "prey_mito_subcompartment"].replace("", "not mitochondrial")
    prey_map = {**sub_map, "not mitochondrial": OTHER}
    cls_map = {"shared mito-specific": "#184f95", "shared, not testable": "#b4b2a9", "shared, also non-mito baits": "#e34948"}
    greys = sns.light_palette(INK2, as_cmap=True)
    row_colors = pd.DataFrame({"Class": res.loc[sel, "class"].map(cls_map), "Protein sub-compartment": prey_sub.map(prey_map),
                               "Control freq.": res.loc[sel, "HCM_control_frequency"].map(
                                   lambda v: matplotlib.colors.to_hex(greys(v)) if pd.notna(v) else "#ffffff")})
    gm = sns.clustermap(m, row_linkage=rl, col_linkage=cl, cmap=ListedColormap(STATES), vmin=0, vmax=2,
                        row_colors=row_colors, col_colors=col_colors, cbar_pos=None, xticklabels=True, yticklabels=True,
                        figsize=(18, max(9, 0.11 * len(sel) + 3)), dendrogram_ratio=(0.06, 0.07),
                        colors_ratio=(0.01, 0.015))
    gm.ax_heatmap.set_xticklabels(gm.ax_heatmap.get_xticklabels(), fontsize=5, rotation=90, color=INK2)
    gm.ax_heatmap.set_yticklabels(gm.ax_heatmap.get_yticklabels(), fontsize=4.5, color=INK2)
    gm.ax_heatmap.set_xlabel(f"{len(mito)} mitochondrial bait genes", color=INK2)
    gm.ax_heatmap.set_ylabel("")
    gm.ax_row_colors.set_xticklabels(gm.ax_row_colors.get_xticklabels(), fontsize=7, color=INK2)
    gm.fig.suptitle(f"Shared binding proteins of mitochondrial baits ({len(sel)} proteins bound by >= {SHARE:.0%} of the "
                    f"mitochondrial baits that quantified them, >= {MIN_N} baits)", x=0.02, ha="left", y=1.01,
                    fontsize=13, color=INK)
    fig = gm.fig
    for handles, title, y in (
            ([Patch(color=STATES[2], label="binding"), Patch(facecolor=STATES[1], label="tested, not binding"),
              Patch(facecolor=STATES[0], edgecolor="#b4b2a9", label="not quantified")], "Cell", 0.97),
            ([Patch(color=c, label=k) for k, c in cls_map.items()], "Protein class", 0.86),
            ([Patch(color=c, label=k) for k, c in prey_map.items()], "Sub-compartment (bait / protein)", 0.78),
            ([Patch(color=c, label=k) for k, c in src_map.items()], "Bait project", 0.66)):
        fig.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=(1.0, y), fontsize=7,
                   title_fontsize=8, frameon=False)
    cax = fig.add_axes([1.01, 0.30, 0.012, 0.15])
    cb = plt.colorbar(matplotlib.cm.ScalarMappable(cmap=greys, norm=matplotlib.colors.Normalize(0, 1)), cax=cax)
    cb.set_label("Frequency in Human Cell Map\nnegative controls (86)", fontsize=7, color=INK2)
    cb.ax.tick_params(labelsize=7)
    for ext in ("png", "pdf"):
        gm.savefig(f"{OUT}/heatmap_mito_shared.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    print(f"heatmap: {m.shape[0]} proteins x {m.shape[1]} mitochondrial baits")


if __name__ == "__main__":
    main()
