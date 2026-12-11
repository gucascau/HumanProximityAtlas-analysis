#!/usr/bin/env python3
"""Supplementary figure: published-network support of the bait binding proteins.

  a  support rate per resource: binding vs tested-but-not-binding proteins (log scale), odds ratio
  b  support rate by Fused_Score bin and by confidence tier (any source / non-PL independent source)
  c  support rate by the number of projects that detect the bait-binding-protein pair
  d  share of binding proteins in the bait's compartment, by support category vs background
All comparisons included; for PXD015530/PXD015531 (the Human Cell Map's source data) a Human Cell Map
match is not counted as support (see annotate_binding_proteins.py).
Inputs : Results/BaitInteractomes/integrated/network_support/ (annotate_binding_proteins.py),
         integrated/long_results.tsv.gz, integrated/annotation/protein_function_classes.tsv
Outputs: network_support/FigS_network_support.{png,pdf} + FigS_network_support_source_data.xlsx
Usage: python3 plot_support_figure.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
NS = f"{IN}/network_support"
ADJ_P, LOGFC = 0.05, 0.25
BLUE, AQUA, GREY = "#2a78d6", "#1baf7a", "#b4b2a9"     # dataviz slots 1 and 3; neutral for background
INK, INK2, GRID = "#2b2a27", "#52514e", "#e8e7e2"
SOURCES = [("any", "Any resource"), ("BioPlex_HCT116", "BioPlex HCT116"), ("BioPlex_293T", "BioPlex 293T"),
           ("CORUM", "CORUM"), ("HuRI", "HuRI"), ("IntAct_nonPL", "IntAct (non-PL)"),
           ("BioGRID_nonPL", "BioGRID (non-PL)"), ("HumanCellMap", "Human Cell Map"),
           ("IntAct_PL", "IntAct (PL)"), ("BioGRID_PL", "BioGRID (PL)")]
CONF = {"High": "High", "Standard": "Standard", "Count_only": "Count\nonly", "NA": "Below\nvote"}


def style(ax, grid_axis="x"):
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)


def pct(v, _=None):
    return f"{v * 100:.0f}%" if v >= 0.01 else f"{v * 100:.2g}%"


def panel_a(ax, val):
    v = val.set_index("source").loc[[s for s, _ in SOURCES]]
    y = np.arange(len(v))
    h = 0.36
    ax.barh(y - h / 2 - 0.02, v.frac_binding, h, color=BLUE, label="Binding proteins")
    ax.barh(y + h / 2 + 0.02, v.frac_not_binding, h, color=GREY, label="Tested, not binding")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, 12)                                # room inside the axes for the odds-ratio column
    ax.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1])
    ax.xaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_yticks(y)
    ax.set_yticklabels([lab for _, lab in SOURCES], fontsize=8, color=INK2)
    ax.invert_yaxis()
    for i, r in enumerate(v.itertuples()):
        ax.text(2.0, i, f"{r.odds_ratio:.1f}", va="center", ha="left", fontsize=8, color=INK)
    ax.axhline(0.5, color=GRID, lw=1)
    ax.text(2.0, -0.85, "Odds\nratio", fontsize=7, color=INK2, ha="left", va="bottom")
    ax.set_xlabel("Pairs with published support (log scale)", color=INK2, fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    style(ax)


def bars(ax, labels, any_, indep, n):
    x = np.arange(len(labels))
    w = 0.38
    ax.bar(x - w / 2 - 0.02, any_, w, color=BLUE, label="Any resource")
    ax.bar(x + w / 2 + 0.02, indep, w, color=AQUA, label="Independent of PL\n(non-PL physical or CORUM)")
    for i in range(len(x)):
        ax.text(x[i] - w / 2 - 0.02, any_[i] + 0.01, pct(any_[i]), ha="center", va="bottom", fontsize=7, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{l}\nn={k:,}" for l, k in zip(labels, n)], fontsize=7, color=INK2)
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    style(ax, "y")


def main():
    val = pd.read_csv(f"{NS}/validation_vs_tested.tsv", sep="\t")
    a = pd.read_csv(f"{NS}/binding_proteins_annotated.tsv.gz", sep="\t")
    a = a.copy()
    a["any"] = a.n_sources > 0
    a["indep"] = a.support_category.str.startswith(("1", "2"))

    # b: fused score bins and confidence tiers
    a["fs"] = pd.cut(a.Fused_Score, [0, 0.5, 0.8, 0.95, 1.0001], labels=["<0.5", "0.5–0.8", "0.8–0.95", "≥0.95"],
                     right=False)
    fs = a.groupby("fs", observed=True).agg(n=("any", "size"), any=("any", "mean"), indep=("indep", "mean"))
    # tiers at the level of unique bait gene-protein pairs (a pair is High if any of its calls is High), so that panel
    # b and the project-reproducibility panel count the same units (2026-11-15)
    pr = a.assign(hi=a.Confidence.eq("High")).groupby(["bait_gene", "prey"]).agg(hi=("hi", "any"), any=("any", "max"),
                                                                               indep=("indep", "max"))
    pr["c"] = pr.hi.map({True: "High", False: "Standard"})
    cf = pr.groupby("c").agg(n=("any", "size"), any=("any", "mean"), indep=("indep", "mean")).reindex(
        [c for c in CONF if c in set(pr.c)])
    # c: reproducibility across projects (unique pairs, all comparisons outside the HCM data)
    u = a.groupby(["bait_gene", "prey"]).agg(nproj=("PXD", "nunique"), any=("any", "max"), indep=("indep", "max"))
    u["k"] = u.nproj.clip(upper=3).map({1: "1", 2: "2", 3: "≥3"})
    rp = u.groupby("k").agg(n=("any", "size"), any=("any", "mean"), indep=("indep", "mean")).loc[["1", "2", "≥3"]]
    # d: compartment coherence with the bait
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene").location_class
    bad = {"Other/unclassified", "Not in UniProt"}
    bl = a.bait_gene.map(ann)
    keep = bl.notna() & ~bl.isin(bad) & a.location_class.notna()
    a["same"] = a.location_class == bl
    cats = {"1": "Known\nphysical", "3": "Known\nby PL", "5": "No\nsupport"}
    co = [dict(group=lab, n=int((keep & a.support_category.str.startswith(k)).sum()),
               share=a.loc[keep & a.support_category.str.startswith(k), "same"].mean()) for k, lab in cats.items()]
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.prey != long.bait_gene]
    nb = long[~((long.FinaladjP_FisherCorrected <= ADJ_P) & (long.max_logFC > LOGFC) & (long.n_methods_hit >= MIN_METHODS))]
    nbl, nl = nb.bait_gene.map(ann), nb.prey.map(ann)
    ok = nbl.notna() & ~nbl.isin(bad) & nl.notna()
    co.append(dict(group="Tested,\nnot bound", n=int(ok.sum()), share=((nl == nbl) & ok).sum() / ok.sum()))
    co = pd.DataFrame(co)

    fig = plt.figure(figsize=(15, 10.5))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1, 1], hspace=0.55, wspace=0.35)
    ax_a = fig.add_subplot(gs[:, 0])
    panel_a(ax_a, val)
    ax_b1 = fig.add_subplot(gs[0, 1])
    bars(ax_b1, list(fs.index), fs["any"].values, fs.indep.values, fs.n.values)
    ax_b1.set_xlabel("Fused score", color=INK2, fontsize=9)
    ax_b2 = fig.add_subplot(gs[0, 2], sharey=ax_b1)
    bars(ax_b2, [CONF[c] for c in cf.index], cf["any"].values, cf.indep.values, cf.n.values)
    ax_b2.set_xlabel("Confidence tier", color=INK2, fontsize=9)
    ax_b1.legend(fontsize=7, frameon=False, loc="upper left")
    ax_c = fig.add_subplot(gs[1, 1])
    bars(ax_c, list(rp.index), rp["any"].values, rp.indep.values, rp.n.values)
    ax_c.set_xlabel("Projects detecting the pair", color=INK2, fontsize=9)
    ax_c.set_ylim(0, 1.05)
    ax_d = fig.add_subplot(gs[1, 2])
    x = np.arange(len(co))
    ax_d.bar(x, co.share, 0.6, color=[BLUE] * 3 + [GREY])
    for i, r in co.iterrows():
        ax_d.text(i, r.share + 0.01, pct(r.share), ha="center", va="bottom", fontsize=7, color=INK)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels([f"{g}\nn={k:,}" for g, k in zip(co.group, co.n)], fontsize=7, color=INK2)
    ax_d.yaxis.set_major_formatter(FuncFormatter(pct))
    ax_d.set_ylim(0, max(co.share) * 1.25)
    style(ax_d, "y")
    for ax, y in ((ax_b1, "Pairs with published support"), (ax_c, "Pairs with published support"),
                  (ax_d, "In the bait's compartment")):
        ax.set_ylabel(y, color=INK2, fontsize=9)
    for ax, letter, title in ((ax_a, "a", "Support by resource"), (ax_b1, "b", "Support by confidence"),
                              (ax_c, "c", "Support by reproducibility"), (ax_d, "d", "Compartment agreement")):
        ax.set_title(f"{letter}  {title}", loc="left", fontsize=11, color=INK, fontweight="bold", pad=10)
    fig.text(0.01, -0.01, "Binding pairs: adj. P <= 0.05 and logFC > 0.25 in 698 QC-passing comparisons; "
             "for PXD015530/PXD015531 (Human Cell Map source data) a Human Cell Map match is not counted. PL = proximity labelling.\n"
             "Confidence: High = supported by both intensity and spectral-count branches; Standard = intensity consensus "
             "only; Count only = spectral-count branch only; Below vote = adj. P and logFC pass but < 3 methods agree.\n"
             "d: Known physical = non-PL physical evidence; Known by PL = proximity-labelling evidence only; compartment = "
             "primary UniProt localization class.", fontsize=7, color=INK2, va="top")
    for ext in ("png", "pdf"):
        fig.savefig(f"{NS}/FigS_network_support.{ext}", dpi=300, bbox_inches="tight")

    with pd.ExcelWriter(f"{NS}/FigS_network_support_source_data.xlsx") as xw:
        val.to_excel(xw, sheet_name="a_by_resource", index=False)
        fs.reset_index().to_excel(xw, sheet_name="b_fused_score", index=False)
        cf.reset_index().replace({"NA": "Below method vote"}).to_excel(xw, sheet_name="b_confidence", index=False)
        rp.reset_index().to_excel(xw, sheet_name="c_reproducibility", index=False)
        co.assign(group=co.group.str.replace("\n", " ")).to_excel(xw, sheet_name="d_compartment", index=False)
    print(fs.round(3), cf.round(3), rp.round(3), co.round(3), sep="\n\n")


if __name__ == "__main__":
    main()
