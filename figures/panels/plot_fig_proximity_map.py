#!/usr/bin/env python3
"""Figure: proximity map of binding proteins (from proximity_map.py outputs).

a  t-SNE of the 7,133 binding proteins (NMF component shares), coloured by predicted compartment; component numbers
   at their medians (key below). Low-confidence proteins drawn smaller and lighter.
b  agreement of predicted compartment with UniProt (cross-fitted), HPA imaging and Human Cell Map v1 by confidence;
   tick = permuted baseline; HCM also shown without the HCM projects (PXD015530/31) in the input.
c  coverage: proteins assigned, confidence, not localised by HCM, poorly characterised.
d  examples: poorly characterised proteins (no UniProt location) with High-confidence predictions.
Output: Results/BaitInteractomes/figures/fig_proximity_map.{pdf,png} + fig_proximity_map_examples.tsv
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

B = _HPA_ROOT
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
FIG = f"{B}/Results/BaitInteractomes/figures"
MM = 1 / 25.4
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
DISPLAY = {"Mitochondrion": "Mitochondrion", "ER / nuclear envelope": "ER / nuclear envelope",
           "Golgi": "Golgi / endolysosome", "Endosome / lysosome / vesicle": "Golgi / endolysosome",
           "Plasma membrane / junction": "Plasma membrane / junction",
           "Cytoskeleton / centrosome": "Cytoskeleton / centrosome", "Cytosol / RNA granules": "Cytosol / RNA granules",
           "Nucleus": "Nucleus", "Nucleolus": "Nucleolus", "No prediction (low specificity)": "No prediction"}
COL = {"Mitochondrion": "#eb6834", "ER / nuclear envelope": "#1baf7a", "Plasma membrane / junction": "#eda100",
       "Cytoskeleton / centrosome": "#e87ba4", "Cytosol / RNA granules": "#6250d6", "Nucleus": "#2a78d6",
       "Nucleolus": "#008300", "Golgi / endolysosome": "#e34948", "No prediction": "#d3d1c7"}
TIER = {"High": "#184f95", "Medium": "#5b8fd0", "Low": "#b3cbea"}


def clean(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.8, length=2, width=0.5)


def main():
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    comps = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t")
    ts = pd.read_csv(f"{PM}/tsne_coordinates.tsv", sep="\t", index_col=0).reindex(d.index)
    val = pd.read_csv(f"{PM}/validation.tsv", sep="\t")
    val_s = pd.read_csv(f"{PM}/sensitivity_without_HCM_projects/validation.tsv", sep="\t")
    d["display"] = d.predicted_compartment.map(DISPLAY)

    fig = plt.figure(figsize=(180 * MM, 205 * MM))
    gs = fig.add_gridspec(3, 3, width_ratios=[0.85, 0.75, 0.95], height_ratios=[1, 0.36, 0.62], wspace=0.32,
                          hspace=0.3)

    # a: map
    ax = fig.add_subplot(gs[0, 0])
    order = ["No prediction"] + [c for c in COL if c != "No prediction"]
    for c in order:
        for tier, sz, al in (("Low", 1.2, 0.35), ("Medium", 2.2, 0.75), ("High", 2.2, 0.9), ("Not assigned", 1.2, 0.5)):
            s = d[(d.display == c) & (d.confidence == tier)]
            if len(s):
                ax.scatter(ts.loc[s.index, "tSNE1"], ts.loc[s.index, "tSNE2"], s=sz, c=COL[c], alpha=al, lw=0,
                           rasterized=True)
    for comp, g in d.groupby("component"):
        x, y = ts.loc[g.index].median()
        ax.text(x, y, str(comp), fontsize=6, color=INK, ha="center", va="center", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8))
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"a  Proximity map of {len(d):,} binding proteins (513 baits, NMF k = {d.component.max()})",
                 loc="left", fontsize=7, color=INK)
    n_by = d.display.value_counts()
    handles = [Line2D([], [], marker="o", ls="", ms=3.5, color=COL[c], label=f"{c} ({n_by.get(c, 0):,})") for c in COL]
    axl = fig.add_subplot(gs[0, 1])
    axl.set_axis_off()
    axl.legend(handles=handles, loc="center left", fontsize=5.2, frameon=False, title="Predicted compartment",
               title_fontsize=5.8, handletextpad=0.2, labelspacing=0.45, borderaxespad=0, alignment="left")

    # component key (under panel a)
    axk = fig.add_subplot(gs[1, :])
    axk.set_axis_off()
    axk.set_title("Components (numbers in a)", loc="left", fontsize=6.5, color=INK)
    rows = comps.sort_values("component")
    half = (len(rows) + 2) // 3
    for i, r in enumerate(rows.itertuples()):
        col, row = divmod(i, half)
        c = DISPLAY.get(r.compartment, "No prediction")
        x0, y0 = [0, 0.31, 0.665][col], 1 - (row + 0.6) / (half + 0.4)
        axk.scatter([x0 + 0.012], [y0], s=10, c=COL[c], transform=axk.transAxes, clip_on=False)
        axk.text(x0 + 0.035, y0, f"{r.component}  {r.neighbourhood} ({r.n_preys})", transform=axk.transAxes,
                 fontsize=5.2, color=INK2, va="center")

    # b: validation
    axb = fig.add_subplot(gs[0, 2])
    srcs = [("UniProt (cross-fitted)", val, "UniProt\n(cross-\nfitted)"), ("HPA imaging", val, "HPA\n(all)"),
            ("HPA imaging (Enhanced/Supported)", val, "HPA\n(Enh./\nSupp.)"),
            ("Human Cell Map v1", val, "HCM\nv1"), ("Human Cell Map v1", val_s, "HCM v1\n(HCM data\nleft out)")]
    tiers = ["High", "Medium", "Low"]
    w = 0.22
    for i, (src, v, lab) in enumerate(srcs):
        for j, t in enumerate(tiers):
            r = v[(v.subset == t) & (v.source == src)].iloc[0]
            x = i + (j - 1) * (w + 0.03)
            axb.bar(x, r.agreement * 100, width=w, color=TIER[t], label=t if i == 0 else None)
            axb.plot([x - w / 2, x + w / 2], [r.permuted_baseline * 100] * 2, color=INK, lw=1)
            if t == "High":
                axb.text(x, r.agreement * 100 + 1.5, f"{r.agreement:.0%}", ha="center", fontsize=5.2, color=INK2)
    axb.set_xticks(range(len(srcs)))
    axb.set_xticklabels([s[2] for s in srcs], fontsize=5.6)
    axb.set_ylim(0, 100)
    axb.set_ylabel("Agreement with reference (% of proteins)", fontsize=6, color=INK2, labelpad=1)
    axb.yaxis.grid(True, color=GRID, lw=0.5)
    axb.set_axisbelow(True)
    clean(axb)
    h, lab = axb.get_legend_handles_labels()
    h.append(Line2D([], [], color=INK, lw=1))
    lab.append("permuted baseline")
    axb.legend(h, lab, fontsize=5.3, frameon=False, ncol=4, loc="upper left", bbox_to_anchor=(0, 1.08),
               handlelength=1.2, columnspacing=0.8)
    axb.set_title("b  Validation by confidence", loc="left", fontsize=7, color=INK, pad=12)

    # c + d share the lower-right cell
    axc = fig.add_subplot(gs[2, 0])
    assigned = d[d.confidence != "Not assigned"]
    hm = assigned[assigned.confidence.isin(["High", "Medium"])]
    bars = [("Assigned", len(assigned)), ("High/Medium conf.", len(hm)),
            ("- not in HCM", int((~hm.in_HumanCellMap).sum())),
            ("- no UniProt location", int(hm.no_UniProt_location.sum())),
            ("- poorly characterised", int(hm.poorly_characterised.sum()))]
    y = np.arange(len(bars))[::-1]
    axc.barh(y, [b[1] for b in bars], color=["#184f95"] + ["#5b8fd0"] * 4, height=0.62)
    for yi, (lab, n) in zip(y, bars):
        axc.text(n + 60, yi, f"{n:,}", va="center", fontsize=5.5, color=INK2)
    axc.set_yticks(y)
    axc.set_yticklabels([b[0] for b in bars], fontsize=5.6)
    axc.set_xlim(0, len(d) * 1.12)
    axc.set_box_aspect(0.6)
    axc.set_xlabel("Proteins", fontsize=6, color=INK2)
    clean(axc)
    axc.tick_params(axis="y", length=0)
    axc.set_title(f"c  Coverage (of {len(d):,} proteins)", loc="left", fontsize=7, color=INK)

    # d: examples
    axd = fig.add_subplot(gs[2, 1:])
    axd.set_axis_off()
    ex = d[d.no_UniProt_location & d.confidence.eq("High")].copy()
    ex["rank"] = ex.n_baits_binding * ex.score
    ex = ex.sort_values("rank", ascending=False).groupby("display").head(2)
    ex = ex.sort_values(["display", "rank"], ascending=[True, False]).head(12)
    ex[["component_label", "predicted_compartment", "score", "n_baits_binding", "n_projects_binding",
        "HPA_location", "HPA_reliability", "HCM_localization", "neighbours", "uniprot_annotation_score"]].to_csv(
        f"{FIG}/fig_proximity_map_examples.tsv", sep="\t")
    axd.set_title("d  Proteins without a UniProt location: High-confidence predictions", loc="left",
                  fontsize=7, color=INK)
    hdr = ["Protein", "Predicted neighbourhood", "Baits (PXD)", "HPA", "Nearest neighbours"]
    xs = [0.0, 0.12, 0.50, 0.65, 0.745]
    for x, h in zip(xs, hdr):
        axd.text(x, 1.0, h, fontsize=5.5, color=INK, fontweight="bold", transform=axd.transAxes, va="top")
    for i, (p, r) in enumerate(ex.iterrows()):
        yy = 0.91 - i * 0.075
        hpa = "-" if pd.isna(r.agrees_HPA) else ("agrees" if r.agrees_HPA else "differs")
        cells = [p, r.component_label, f"{r.n_baits_binding} ({r.n_projects_binding})", hpa,
                 ", ".join(r.neighbours.split(", ")[:3])]
        axd.scatter([-0.02], [yy - 0.025], s=8, c=COL[r.display], transform=axd.transAxes, clip_on=False)
        for x, c in zip(xs, cells):
            axd.text(x, yy, c, fontsize=5.2, color=INK2, transform=axd.transAxes, va="top")
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig_proximity_map.{ext}", dpi=400, bbox_inches="tight")
    print(ex[["component_label", "n_baits_binding", "n_projects_binding", "HPA_location", "agrees_HPA"]].to_string())
    print(bars)


if __name__ == "__main__":
    main()
