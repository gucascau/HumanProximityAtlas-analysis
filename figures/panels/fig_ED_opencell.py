#!/usr/bin/env python
"""Extended Data figure: orthogonal imaging validation with OpenCell (Cho et al., Science 2022; live-cell imaging of
~1,300 endogenously tagged proteins in HEK293T). Nature Methods style, as Extended Data Fig. 8 (organelle-IP).

 a  coverage: OpenCell-imaged proteins among atlas sets (High/Medium; new assignments; gap-filling; differs from
    UniProt; not in the Human Cell Map; poorly characterised)
 b  agreement with OpenCell localization (grade 2-3) by atlas confidence; line, permuted baseline
 c  agreement by subset (High/Medium), with 95% Wilson CI and permuted baseline (scored as for HPA)
 d,e  t-SNE of cytoself image embeddings coloured by OpenCell label (d) and by atlas compartment (e)
 f  image-embedding similarity: AUROC of cosine similarity for same-neighbourhood / same-compartment pairs (atlas),
    same-compartment pairs (UniProt) and CORUM complexes (positive control)
 g  atlas assignments that differ from UniProt: which does OpenCell support?
 h  imaging status of High/Medium new assignments (OpenCell or HPA) and top candidates not yet imaged
Inputs: opencell_validation.py outputs   Output: Results/BaitInteractomes/figures/ED_opencell.{pdf,png},
        ED_opencell_panels/, ED_opencell_source_data.xlsx
Usage: python3 fig_ED_opencell.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

B = _HPA_ROOT
OC = f"{B}/Results/BaitInteractomes/integrated/opencell_validation"
FIG = f"{B}/Results/BaitInteractomes/figures"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


nm = _load("nm_style", f"{_CODE}/figures/nm_style.py")
INK, INK2, GREY, GREY_D = nm.INK, nm.INK2, nm.GREY, nm.GREY_D
DARK, MID, LIGHT = nm.NAVY[3], nm.NAVY[2], nm.NAVY[1]
MM = nm.MM
CCOL = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
        "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
        "Nucleolus": "#56B4E9", "Golgi": "#882255", "Endosome / lysosome / vesicle": "#882255"}
SHORT = {"Mitochondrion": "Mitochondrion", "ER / nuclear envelope": "ER / nuclear env.",
         "Plasma membrane / junction": "Plasma membrane", "Cytoskeleton / centrosome": "Cytoskeleton / centrosome",
         "Cytosol / RNA granules": "Cytosol", "Nucleus": "Nucleus", "Nucleolus": "Nucleolus",
         "Golgi": "Golgi / vesicles", "Endosome / lysosome / vesicle": "Golgi / vesicles"}
# OpenCell simplified grade-3 label -> atlas compartment colour
OCMAP = {"nucleus": "Nucleus", "nucleolus": "Nucleolus", "cytoplasm": "Cytosol / RNA granules",
         "vesicles": "Golgi", "Golgi": "Golgi", "plasma_membrane": "Plasma membrane / junction",
         "ER": "ER / nuclear envelope", "nuclear_membrane": "ER / nuclear envelope",
         "cytoskeleton": "Cytoskeleton / centrosome", "centrosome": "Cytoskeleton / centrosome",
         "mitochondria": "Mitochondrion"}
BG = "#e4e3de"


def style(ax):
    nm.clean(ax)
    ax.tick_params(labelsize=5.5, length=2, width=0.5)


def main():
    cov = pd.read_csv(f"{OC}/coverage.tsv", sep="\t")
    bt = pd.read_csv(f"{OC}/agreement_by_tier.tsv", sep="\t")
    bs = pd.read_csv(f"{OC}/agreement_by_subset.tsv", sep="\t")
    conf = pd.read_csv(f"{OC}/conflicts.tsv", sep="\t", index_col=0).n
    ea = pd.read_csv(f"{OC}/embedding_auroc.tsv", sep="\t")
    ts = pd.read_csv(f"{OC}/embedding_tsne.tsv", sep="\t", index_col=0)
    cand = pd.read_csv(f"{OC}/imaging_candidates.tsv", sep="\t", index_col=0)

    with plt.rc_context():
        nm.rc()
        fig = plt.figure(figsize=(183 * MM, 205 * MM))
        gs = fig.add_gridspec(3, 1, hspace=0.62, left=0.135, right=0.965, top=0.955, bottom=0.05,
                              height_ratios=[1, 1.15, 1])
        r1 = gs[0].subgridspec(1, 3, wspace=1.05, width_ratios=[1.05, 0.7, 1.0])
        r2 = gs[1].subgridspec(1, 3, wspace=0.35, width_ratios=[1, 1, 0.95])
        r3 = gs[2].subgridspec(1, 2, wspace=0.45, width_ratios=[0.7, 1.6])

        # a coverage
        axa = ax = fig.add_subplot(r1[0])
        c = cov.dropna(subset=["in_atlas"]).iloc[::-1].reset_index(drop=True)
        lab = {"High/Medium": "High/Medium", "new assignments (High/Medium)": "New assignments",
               "  gap-filling (no UniProt location)": "  No UniProt location",
               "  differs from UniProt": "  Differs from UniProt",
               "not in Human Cell Map (High/Medium)": "Not in Human Cell Map",
               "poorly characterised (High/Medium)": "Poorly characterised"}
        y = np.arange(len(c))
        ax.barh(y, c.in_atlas, 0.66, color=LIGHT, lw=0, label="In atlas (High/Medium)")
        ax.barh(y, c.covered_by_OpenCell, 0.66, color=DARK, lw=0, label="Imaged by OpenCell")
        for yi, (a, b) in enumerate(zip(c.covered_by_OpenCell, c.in_atlas)):
            ax.text(b + 60, yi, f"{a:,} / {b:,.0f} ({100 * a / b:.0f}%)", va="center", fontsize=5.0, color=INK2)
        ax.set_yticks(y)
        ax.set_yticklabels([lab[s] for s in c.set], fontsize=5.5)
        ax.set_xlim(0, c.in_atlas.max() * 1.55)
        ax.set_xlabel("Proteins")
        ax.legend(**{**nm.KEY, "ncol": 1})
        style(ax)

        # b agreement by tier
        axb = ax = fig.add_subplot(r1[1])
        t = bt[bt.reference == "grade 2-3"].set_index("tier").loc[["High", "Medium", "Low"]]
        x = np.arange(3)
        ax.bar(x, 100 * t.agreement, 0.64, color=[DARK, MID, LIGHT], lw=0)
        ax.errorbar(x, 100 * t.agreement, yerr=[100 * (t.agreement - t.ci_lo), 100 * (t.ci_hi - t.agreement)],
                    fmt="none", ecolor=INK, elinewidth=0.6, capsize=1.5)
        ax.scatter(x, 100 * t.permuted, marker="_", s=150, color=INK, lw=1.0, zorder=3)
        for xi, (v, n) in enumerate(zip(t.agreement, t.n)):
            ax.text(xi, 100 * t.ci_hi.iloc[xi] + 2, f"{100 * v:.0f}%", ha="center", fontsize=5.3, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{k}\n({n})" for k, n in zip(t.index, t.n)])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Agrees with OpenCell (%)")
        ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Permuted")], **{**nm.KEY, "ncol": 1})
        style(ax)

        # c agreement by subset
        axc = ax = fig.add_subplot(r1[2])
        names = [("all High/Medium", "All High/Medium"), ("supported by UniProt or HCM", "Agrees with UniProt or HCM"),
                 ("new assignments", "New assignments"),
                 ("  gap-filling (no UniProt location)", "  No UniProt location"),
                 ("  differs from UniProt", "  Differs from UniProt"),
                 ("not in Human Cell Map", "Not in Human Cell Map"), ("poorly characterised", "Poorly characterised")]
        s = bs.set_index("subset").loc[[k for k, _ in names]]
        y = np.arange(len(s))[::-1]
        sig = s.ci_lo > s.permuted
        col = [DARK if g else GREY_D for g in sig]
        for yi, (_, r), cc in zip(y, s.iterrows(), col):
            ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [yi, yi], color=cc, lw=0.8)
            ax.scatter(100 * r.agreement, yi, s=14, color=cc, zorder=3, lw=0)
            ax.scatter(100 * r.permuted, yi, marker="|", s=40, color=INK, lw=0.9, zorder=3)
            ax.text(102, yi, f"{100 * r.agreement:.0f}% ({int(r.n)})", va="center",
                    fontsize=5.0, color=cc)
        ax.set_yticks(y)
        ax.set_yticklabels([v for _, v in names], fontsize=5.5)
        for tl, cc in zip(ax.get_yticklabels(), col):
            tl.set_color(INK if cc == DARK else GREY_D)
        ax.set_xlim(0, 128)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.spines["bottom"].set_bounds(0, 100)
        ax.set_xlabel("Agrees with OpenCell (%, 95% CI)", x=100 / 128 / 2)
        ax.legend(handles=[Line2D([], [], color=INK, lw=0, marker="|", markersize=5, label="Permuted")],
                  **{**nm.KEY, "ncol": 1})
        style(ax)

        # d,e t-SNE of image embeddings
        axd = fig.add_subplot(r2[0])
        axe = fig.add_subplot(r2[1])
        for ax, col_name, title in ((axd, "OpenCell_label", "OpenCell image labels"),
                                    (axe, "atlas_compartment", "Atlas compartments (High/Medium)")):
            ax.scatter(ts.x, ts.y, s=1.2, color=BG, lw=0, rasterized=True)
            lab_c = ts[col_name].map(OCMAP) if col_name == "OpenCell_label" else ts[col_name]
            for comp, cc in CCOL.items():
                q = ts[lab_c == comp]
                ax.scatter(q.x, q.y, s=2.0, color=cc, lw=0, rasterized=True)
            ax.set_title(title, fontsize=6, color=INK, pad=2)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
        axd.legend(handles=[Patch(color=cc, lw=0, label=SHORT[k]) for k, cc in CCOL.items()],
                   loc="upper left", bbox_to_anchor=(0, -0.01), ncol=4, fontsize=5.0, frameon=False,
                   handlelength=0.8, columnspacing=0.8, handletextpad=0.4)
        both = ts.dropna(subset=["atlas_compartment"])
        both = both[both.OpenCell_label.map(OCMAP).notna()]
        pass

        # f embedding AUROC
        axf = ax = fig.add_subplot(r2[2])
        rows = [("same atlas neighbourhood", "atlas, High/Medium", "Same\nneighbour-\nhood", DARK),
                ("same atlas compartment", "atlas, all assigned", "Same\ncompart-\nment", MID),
                ("same UniProt compartment", "UniProt (single compartment)", "UniProt\ncompart-\nment", GREY),
                ("CORUM complex co-members", "positive control", "CORUM\ncomplex", GREY_D)]
        e = ea.set_index(["pairs", "reference"])
        v = [e.loc[(a, b), "AUROC"] for a, b, _, _ in rows]
        x = np.arange(len(rows))
        ax.bar(x, v, 0.62, color=[r[3] for r in rows], lw=0)
        for xi, vv in zip(x, v):
            ax.text(xi, vv + 0.006, f"{vv:.2f}", ha="center", fontsize=5.3, color=INK)
        ax.axhline(0.5, color=GREY_D, ls="--", lw=0.6)
        ax.set_ylim(0.45, 0.75)
        ax.set_xticks(x)
        ax.set_xticklabels([r[2] for r in rows], fontsize=5.3)
        ax.set_ylabel("Image-profile similarity of pairs (AUROC)")
        style(ax)

        # g conflicts
        axg = ax = fig.add_subplot(r3[0])
        order = [("atlas", "Atlas", DARK), ("both", "Both", MID), ("UniProt", "UniProt", GREY_D),
                 ("neither", "Neither", GREY)]
        vals = [int(conf.get(k, 0)) for k, _, _ in order]
        x = np.arange(len(order))
        ax.bar(x, vals, 0.62, color=[o[2] for o in order], lw=0)
        for xi, vv in zip(x, vals):
            ax.text(xi, vv + 1, str(vv), ha="center", fontsize=5.3, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels([o[1] for o in order])
        ax.set_ylabel(f"Proteins (n = {sum(vals)})")
        ax.set_xlabel("OpenCell supports")
        ax.set_ylim(0, max(vals) * 1.2)
        style(ax)

        # h imaging status + candidates
        sub = r3[1].subgridspec(1, 2, wspace=0.08, width_ratios=[0.55, 1])
        axh = ax = fig.add_subplot(sub[0])
        st = cand.imaging_status.value_counts().reindex(["confirmed by imaging", "imaged, disagrees",
                                                         "not imaged"]).fillna(0).astype(int)
        cols = [DARK, GREY, "#eba071"]
        left = 0
        for (k, v_), cc in zip(st.items(), cols):
            ax.bar(0, v_, 0.55, bottom=left, color=cc, lw=0)
            ax.text(0.34, left + v_ / 2, f"{k.capitalize()}\n{v_} ({100 * v_ / st.sum():.0f}%)", va="center",
                    fontsize=5.0, color=INK)
            left += v_
        ax.set_xlim(-0.4, 1.6)
        ax.set_ylim(0, st.sum() * 1.02)
        ax.set_xticks([])
        ax.set_ylabel(f"New assignments, High/Medium (n = {st.sum()})")
        ax.text(0, -0.04, "OpenCell or HPA", transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=5.3, color=INK2)
        style(ax)
        ax.spines["bottom"].set_visible(False)
        axh2 = fig.add_subplot(sub[1])
        axh2.axis("off")
        top = cand[(cand.imaging_status == "not imaged") & ~cand.index.str.match(r"^KRT\d")].head(14)
        axh2.text(0, 1.0, "Not yet imaged: top candidates", fontsize=5.8, fontweight="bold", color=INK, va="top",
                  transform=axh2.transAxes)
        for i, (g, r) in enumerate(top.iterrows()):
            flags = "".join(["*" if r.no_UniProt_location else "", "†" if r.poorly_characterised else ""])
            yy = 0.9 - i * 0.064
            axh2.scatter(0.015, yy, s=7, color=CCOL.get(r.predicted_compartment, GREY), lw=0,
                         transform=axh2.transAxes, clip_on=False)
            axh2.text(0.05, yy, f"{g}{flags}", fontsize=5.2, color=INK, va="center", transform=axh2.transAxes,
                      fontstyle="italic")
            axh2.text(0.36, yy, f"{SHORT.get(r.predicted_compartment, r.predicted_compartment)} · {r.confidence}",
                      fontsize=5.0, color=INK2, va="center", transform=axh2.transAxes)
        axh2.text(0, 0.9 - 14 * 0.064, "* no UniProt location;  † poorly characterised", fontsize=4.8, color=INK2,
                  va="center", transform=axh2.transAxes)

        for axx, ch, dx in [(axa, "a", -0.125), (axb, "b", -0.07), (axc, "c", -0.16), (axd, "d", -0.1),
                            (axe, "e", -0.02), (axf, "f", -0.07), (axg, "g", -0.07), (axh, "h", -0.07)]:
            nm.letter(fig, axx, ch, dx=dx, dy=0.025)
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/ED_opencell.{ext}", dpi=300)
        nm.save_panels(fig, {"a": axa, "b": axb, "c": axc, "d": axd, "e": axe, "f": axf, "g": axg, "h": [axh, axh2]},
                       f"{FIG}/ED_opencell_panels", "ED_opencell_")
        plt.close(fig)

    with pd.ExcelWriter(f"{FIG}/ED_opencell_source_data.xlsx") as xw:
        cov.to_excel(xw, sheet_name="a_coverage", index=False)
        bt.to_excel(xw, sheet_name="b_by_tier", index=False)
        bs.to_excel(xw, sheet_name="c_by_subset", index=False)
        ts.to_excel(xw, sheet_name="d_e_tsne")
        ea.to_excel(xw, sheet_name="f_embedding_auroc", index=False)
        conf.to_frame().to_excel(xw, sheet_name="g_conflicts")
        cand.to_excel(xw, sheet_name="h_imaging_candidates")
    print(f"{FIG}/ED_opencell.pdf")


if __name__ == "__main__":
    main()
