#!/usr/bin/env python3
"""Binding proteins shared by most baits WITHIN a project (project-level common binders).

Projects with >= MIN_BAITS bait genes among the QC-passing comparisons (PXD058982, a re-deposit of
PXD013527, left out). For each project and binding protein: fraction of the project's bait genes that
bind it (a bait gene binds if any of its comparisons in the project calls the protein at adj. P <= 0.05
and logFC > 0.25; the protein itself is not counted as one of its own baits). Shared in a project =
fraction > SHARE. Proteins shared in >= MIN_PROJECTS projects are drawn:
  heatmap_project_shared_by_project.{png,pdf}     proteins x projects, fraction of baits binding
  heatmap_project_shared_by_comparison.{png,pdf}  proteins x comparisons: binding / tested, not binding /
                                                  not quantified
Tables: project_shared_fraction.tsv (protein x project fractions, all projects >= MIN_BAITS baits),
        project_shared_proteins.tsv (proteins shared in >= 1 project, with counts and annotation)
Output: Results/BaitInteractomes/integrated/shared_binding/
Usage: python3 project_shared_binding.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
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

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/shared_binding"
DROP = {"PXD058982"}
MIN_BAITS, SHARE, MIN_PROJECTS = 5, 0.8, 1
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#d3d1c7"
STATES = ["#ffffff", "#e8e7e2", "#184f95"]
INK, INK2 = "#2b2a27", "#52514e"


def palette(values):
    order = [v for v in pd.Series(values).value_counts().index
             if v not in ("Other/unclassified", "Not in UniProt", "NA", "")][:len(SLOTS)]
    return {v: SLOTS[i] for i, v in enumerate(order)}


def legend(fig, cmap, title, x, y):
    h = [Patch(color=c, label=v) for v, c in cmap.items()] + [Patch(color=OTHER, label="other / unclassified")]
    fig.legend(handles=h, title=title, loc="upper left", bbox_to_anchor=(x, y), fontsize=7, title_fontsize=8,
               frameon=False)


def main():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t").set_index("comparison_id")
    summ = summ[~summ.PXD_ID.isin(DROP)]
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    share = pd.read_csv(f"{OUT}/protein_sharing.tsv", sep="\t", index_col=0)
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.index) & (long.prey != long.bait_gene)]
    long["PXD"] = long.comparison_id.map(summ.PXD_ID)
    long["bind"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)

    baits = summ.groupby("PXD_ID").bait_gene.apply(set)
    projects = sorted(p for p, s in baits.items() if len(s) >= MIN_BAITS)
    rows = {}
    for p in projects:
        g = long[long.PXD == p].groupby(["prey", "bait_gene"]).bind.any().unstack(fill_value=False)
        g = g.reindex(columns=sorted(baits[p]), fill_value=False)
        n = pd.Series(len(baits[p]), index=g.index) - g.index.isin(baits[p]).astype(int)   # exclude self
        rows[p] = g.sum(axis=1) / n
    frac = pd.DataFrame(rows)                       # protein x project (NaN = not quantified there)
    frac.to_csv(f"{OUT}/project_shared_fraction.tsv", sep="\t")
    shared = frac > SHARE
    n_sh = shared.sum(axis=1)
    tab = pd.DataFrame({"n_projects_shared": n_sh, "n_projects_quantified": frac.notna().sum(axis=1),
                        "projects_shared": shared.apply(lambda r: ";".join(r.index[r]), axis=1),
                        "mean_fraction_where_quantified": frac.mean(axis=1)})
    tab = tab[tab.n_projects_shared >= 1].join(share[["n_projects_binding", "n_baits_binding", "HCM_control_frequency",
                                                      "location_class", "function_class"]])
    tab = tab.sort_values(["n_projects_shared", "mean_fraction_where_quantified"], ascending=False)
    tab.to_csv(f"{OUT}/project_shared_proteins.tsv", sep="\t")
    sel = tab.index[tab.n_projects_shared >= MIN_PROJECTS]
    print(f"projects with >= {MIN_BAITS} bait genes: {len(projects)} (of {summ.PXD_ID.nunique()}); "
          f"bait genes per project median {int(np.median([len(baits[p]) for p in projects]))}")
    print(f"proteins shared by > {SHARE:.0%} of a project's baits: {len(tab)} in >= 1 project, {len(sel)} in >= "
          f"{MIN_PROJECTS}; per project median {int(shared.sum().median())} (max {shared.sum().max()})")
    print("most shared:", tab.head(30)[["n_projects_shared", "n_projects_quantified", "HCM_control_frequency"]]
          .round(2).to_string())

    ctrl = tab.loc[sel, "HCM_control_frequency"]
    greys = sns.light_palette(INK2, as_cmap=True)
    fun = tab.loc[sel, "function_class"].fillna("NA")
    fun_map = palette(fun)
    row_colors = pd.DataFrame({"Function": fun.map(lambda v: fun_map.get(v, OTHER)),
                               "Control freq.": ctrl.map(lambda v: matplotlib.colors.to_hex(greys(v))
                                                         if pd.notna(v) else "#ffffff")}, index=sel)

    # 1. proteins x projects (fraction of the project's baits binding)
    f = frac.loc[sel]
    f = f.loc[:, f.notna().any()]
    fz = f.fillna(0)
    rl = linkage(fz.values, "average", metric="euclidean")
    cl = linkage(fz.values.T, "average", metric="euclidean")
    nb = pd.Series({p: len(baits[p]) for p in f.columns})
    tech = summ.drop_duplicates("PXD_ID").set_index("PXD_ID").technology.reindex(f.columns).fillna("NA")
    tech_map = {t: SLOTS[i] for i, t in enumerate(["BioID", "TurboID", "APEX"]) if t in set(tech)}
    col_colors = pd.DataFrame({"Technology": tech.map(lambda v: tech_map.get(v, OTHER))}, index=f.columns)
    blues = sns.light_palette("#184f95", as_cmap=True)
    blues.set_bad("#ffffff")
    g = sns.clustermap(f, row_linkage=rl, col_linkage=cl, cmap=blues, vmin=0, vmax=1, mask=f.isna(),
                       row_colors=row_colors, col_colors=col_colors, xticklabels=[f"{p} ({nb[p]})" for p in f.columns],
                       yticklabels=True, figsize=(16, max(8, 0.13 * len(sel) + 3)), dendrogram_ratio=(0.08, 0.08),
                       colors_ratio=(0.015, 0.02), cbar_pos=(1.02, 0.35, 0.015, 0.2),
                       cbar_kws={"label": "Fraction of the project's baits binding"}, linewidths=0)
    g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=6, rotation=90, color=INK2)
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=5, color=INK2)
    g.ax_heatmap.set_xlabel(f"{f.shape[1]} projects with >= {MIN_BAITS} bait genes (n bait genes)", color=INK2)
    g.ax_heatmap.set_ylabel("")
    g.fig.suptitle(f"Binding proteins shared by > {SHARE:.0%} of a project's baits in >= {MIN_PROJECTS} projects "
                   f"({len(sel)} proteins; white = not quantified)", x=0.02, ha="left", y=1.01, fontsize=13, color=INK)
    legend(g.fig, fun_map, "Protein function", 1.0, 0.97)
    legend(g.fig, tech_map, "Technology", 1.0, 0.70)
    cax = g.fig.add_axes([1.12, 0.35, 0.015, 0.2])
    cb = plt.colorbar(matplotlib.cm.ScalarMappable(cmap=greys, norm=matplotlib.colors.Normalize(0, 1)), cax=cax)
    cb.set_label("Frequency in Human Cell Map\nnegative controls (86)", fontsize=7, color=INK2)
    cb.ax.tick_params(labelsize=7)
    for ext in ("png", "pdf"):
        g.savefig(f"{OUT}/heatmap_project_shared_by_project.{ext}", dpi=300 if ext == "png" else None,
                  bbox_inches="tight")
    plt.close(g.fig)

    # 2. proteins x comparisons (three states), comparisons of the projects shown
    lc = long[long.prey.isin(sel) & long.PXD.isin(f.columns)]
    m = lc.assign(state=np.where(lc.bind, 2, 1)).pivot_table(index="prey", columns="comparison_id", values="state",
                                                             aggfunc="max")
    m = m.reindex(index=sel).fillna(0).astype(int)
    m = m.loc[:, (m == 2).any()]
    b = (m == 2)
    rl2 = linkage(pdist(b.values, "jaccard"), "average")
    cmeta = summ.loc[m.columns]
    proj_order = list(f.columns[g.dendrogram_col.reordered_ind]) if hasattr(g, "dendrogram_col") else list(f.columns)
    order = sorted(m.columns, key=lambda c: (proj_order.index(cmeta.loc[c, "PXD_ID"]), cmeta.loc[c, "bait_gene"]))
    m = m[order]
    band = (cmeta.loc[order, "PXD_ID"] != cmeta.loc[order, "PXD_ID"].shift()).cumsum() % 2
    bait_loc = cmeta.loc[order, "bait_gene"].map(ann.location_class).fillna("NA")
    loc_map = palette(bait_loc)
    cc = pd.DataFrame({"Project": band.map({0: "#8f8d85", 1: "#d3d1c7"}).values,
                       "Bait localization": bait_loc.map(lambda v: loc_map.get(v, OTHER)).values}, index=order)
    g2 = sns.clustermap(m, row_linkage=rl2, col_cluster=False, cmap=ListedColormap(STATES), vmin=0, vmax=2,
                        row_colors=row_colors, col_colors=cc, cbar_pos=None, xticklabels=False, yticklabels=True,
                        figsize=(20, max(8, 0.13 * len(sel) + 3)), dendrogram_ratio=(0.06, 0.04),
                        colors_ratio=(0.012, 0.02))
    g2.ax_heatmap.set_yticklabels(g2.ax_heatmap.get_yticklabels(), fontsize=5, color=INK2)
    g2.ax_heatmap.set_xlabel(f"{m.shape[1]} bait comparisons, grouped by project (grey bands; project order as in "
                             "the by-project heatmap)", color=INK2)
    g2.ax_heatmap.set_ylabel("")
    g2.fig.suptitle(f"Binding proteins shared by > {SHARE:.0%} of a project's baits in >= {MIN_PROJECTS} projects, "
                    "across bait comparisons", x=0.02, ha="left", y=1.01, fontsize=13, color=INK)
    g2.fig.legend(handles=[Patch(color=STATES[2], label="binding"), Patch(facecolor=STATES[1], label="tested, not binding"),
                           Patch(facecolor=STATES[0], edgecolor="#b4b2a9", label="not quantified")],
                  title="Cell", loc="upper left", bbox_to_anchor=(1.0, 0.97), fontsize=7, title_fontsize=8, frameon=False)
    legend(g2.fig, loc_map, "Bait localization", 1.0, 0.85)
    legend(g2.fig, fun_map, "Protein function", 1.0, 0.55)
    for ext in ("png", "pdf"):
        g2.savefig(f"{OUT}/heatmap_project_shared_by_comparison.{ext}", dpi=300 if ext == "png" else None,
                   bbox_inches="tight")
    plt.close(g2.fig)
    print(f"by-comparison heatmap: {m.shape[0]} proteins x {m.shape[1]} comparisons")


if __name__ == "__main__":
    main()
