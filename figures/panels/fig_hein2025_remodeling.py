#!/usr/bin/env python
"""Draft figure: the atlas anticipates where proteins relocate on coronavirus infection, drawn in the visual language
of Hein, Peng et al. (Cell 2025, Fig. 5): their organelle map, trajectories of relocating proteins and a Sankey of
compartment transitions, with the atlas prediction overlaid. Map coordinates, infection hits and compartment
annotations are from their Supplementary Table 7 (bioRxiv v1); the atlas is from proximity_map/.

 a  design: atlas (proximity labelling across studies) -> top and runner-up neighbourhood -> test on organelle-IP of
    uninfected vs OC43-infected HEK293T (not used to build the atlas)
 b  their uninfected organelle map, proteins coloured by atlas compartment (High/Medium confidence)
 c  trajectories of the relocating proteins (uninfected -> infected map position), coloured by whether the atlas
    top / runner-up neighbourhood is the post-infection compartment
 d  Sankey: pre- -> post-infection compartment of the relocating proteins; ribbons dark where the destination is the
    atlas top neighbourhood
 e  quantification vs expected (destinations permuted within origin), with UniProt and HPA as references
 f  examples: atlas neighbourhood composition (NMF weights by compartment) and the observed relocation
Style: Nature Methods (183 mm, Arial 5-7 pt); compartments in the Okabe-Ito colour-blind-safe palette.
Inputs: fig_hein2025_validation.py stats + source data; Hein Supplementary Table 7; proximity_map outputs
Output: Results/BaitInteractomes/figures/Fig_hein2025_remodeling.{pdf,png} + _source_data.xlsx
Usage: python -I fig_hein2025_remodeling.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig_hein2025_validation as fv  # noqa: E402
import hein2025_validation as hv  # noqa: E402

ed, NAVY, INK, INK2, MM, KEY = fv.ed, fv.NAVY, fv.INK, fv.INK2, fv.MM, fv.KEY
GREY, GREY_D, BG = fv.GREY, fv.GREY_D, "#e4e3de"
PM_IN = f"{hv.B}/Results/BaitInteractomes/integrated/proximity_map"
FIG = fv.FIG
NUC, NO, CYTO, PM, ER, MITO, CSK = hv.NUC, hv.NO, hv.CYTO, hv.PM, hv.ER, hv.MITO, hv.CSK
# Okabe-Ito (colour-blind safe)
CCOL = {NUC: "#0072B2", NO: "#56B4E9", CYTO: "#E69F00", PM: "#D55E00", ER: "#009E73", MITO: "#CC79A7",
        CSK: "#999999"}
CSHORT = {NUC: "Nucleus", NO: "Nucleolus", CYTO: "Cytosol / RNA granules", PM: "Plasma membrane / Golgi / endosome",
          ER: "ER", MITO: "Mitochondrion", CSK: "Cytoskeleton"}
C_TOP, C_RUN, C_NO = NAVY[3], NAVY[1], "#cfcec8"
SHORT8 = {NUC: "Nucleus", NO: "Nucleolus", CYTO: "Cytosol", PM: "PM / Golgi / endo.", ER: "ER", MITO: "Mitochondrion",
          CSK: "Cytoskeleton"}
SHORT5 = {NUC: "Nucleus", CYTO: "Cytosol", PM: "PM", ER: "ER", MITO: "Mito."}


def load():
    atlas = pd.read_csv(hv.ATLAS, sep="\t").drop_duplicates("protein").set_index("protein")
    comp_of = dict(zip(atlas.component.astype(str), atlas.predicted_compartment))
    atlas["runner"] = atlas.second_component.map(lambda k: comp_of.get(str(int(k))) if pd.notna(k) else None)
    inf = pd.read_excel(f"{hv.SUPPL}/media-7.xlsx", sheet_name="infection_data").rename(columns={"Unnamed: 1": "gene"})
    inf = inf.drop_duplicates("gene", keep=False).set_index("gene")
    mv = fv.movers(atlas, inf, ["High", "Medium", "Low"])          # confirmed relocations (see fv.movers)
    mv["pred"] = np.where(mv.to == mv.top, "top", np.where(mv.to == mv.run, "runner", "none"))
    return atlas, inf, mv


def schematic(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    def box(x, y, w, h, txt, fc="white", ec=NAVY[2], bold=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.03", fc=fc, ec=ec,
                                    lw=0.5, clip_on=False))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=5.5, color=INK, linespacing=1.3,
                fontweight="bold" if bold else "normal")

    def arr(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.5,
                                     color=NAVY[2], clip_on=False))
    box(0.0, 0.7, 0.44, 0.24, "Proximity atlas\n(public proximity-\nlabelling studies)", fc=NAVY[0])
    box(0.56, 0.7, 0.44, 0.24, "Organelle-IP proteomics\nHEK293T (Hein et al.)\nnot used in the atlas", fc="#f1f0ec",
        ec=GREY_D)
    arr(0.22, 0.7, 0.22, 0.56)
    arr(0.78, 0.7, 0.78, 0.56)
    box(0.0, 0.32, 0.44, 0.24, "Top and runner-up\nneighbourhood\nper protein")
    box(0.56, 0.32, 0.44, 0.24, "Uninfected → OC43\n(48 h): relocating\nproteins", ec=GREY_D)
    arr(0.22, 0.32, 0.42, 0.16)
    arr(0.78, 0.32, 0.58, 0.16)
    box(0.18, 0.0, 0.64, 0.16, "Is the destination the\natlas neighbourhood?", bold=True)


def sankey(ax, mv):
    order = [NUC, CYTO, PM, ER, MITO]
    gap, n = 3.0, len(mv)
    lft = {c: (mv["from"] == c).sum() for c in order}
    rgt = {c: (mv.to == c).sum() for c in order}

    def stack(cnt):
        pos, y = {}, 0.0
        for c in order[::-1]:
            pos[c] = [y, y + cnt[c]]
            y += cnt[c] + gap
        return pos
    L, R = stack(lft), stack(rgt)
    lcur = {c: L[c][1] for c in order}
    rcur = {c: R[c][1] for c in order}
    X0, X1, NW = 0.27, 0.65, 0.08                                  # left node x, right node x, node width
    xs = np.linspace(X0 + NW, X1, 60)
    sm = (1 - np.cos(np.pi * (xs - X0 - NW) / (X1 - X0 - NW))) / 2
    for f in order:
        for t in order:
            for kind, col in [("top", C_TOP), ("runner", C_RUN), ("none", C_NO)]:
                k = int(((mv["from"] == f) & (mv.to == t) & (mv.pred == kind)).sum())
                if not k:
                    continue
                y0t, y1t = lcur[f], rcur[t]
                top = y0t + (y1t - y0t) * sm
                ax.fill_between(xs, top - k, top, color=col, lw=0, alpha=0.9)
                lcur[f] -= k
                rcur[t] -= k
    for c in order:
        for x0, pos in [(X0, L), (X1, R)]:
            if pos[c][1] > pos[c][0]:
                ax.add_patch(plt.Rectangle((x0, pos[c][0]), NW, pos[c][1] - pos[c][0], color=CCOL[c], lw=0))
        ax.text(X0 - 0.02, np.mean(L[c]), f"{SHORT5[c]} ({lft[c]})", ha="right", va="center", fontsize=5.5)
        ax.text(X1 + NW + 0.02, np.mean(R[c]), f"{SHORT5[c]} ({rgt[c]})", ha="left", va="center", fontsize=5.5)
    ax.text(X0 + NW / 2, max(v[1] for v in L.values()) + 1.5, "Uninfected", ha="center", va="bottom", fontsize=5.5,
            color=INK2)
    ax.text(X1 + NW / 2, max(v[1] for v in R.values()) + 1.5, "OC43", ha="center", va="bottom", fontsize=5.5,
            color=INK2)
    ax.set_xlim(0, 1)
    ax.set_ylim(-1, max(sum(lft.values()), sum(rgt.values())) + gap * 4 + 5)
    ax.axis("off")


def _load_nm():
    import importlib.util
    spec = importlib.util.spec_from_file_location("nm_style", f"{os.path.dirname(os.path.abspath(__file__))}"
                                                  "/../nm_style.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    atlas, inf, mv = load()
    st = pd.read_csv(f"{FIG}/ED_hein2025_validation_stats.tsv", sep="\t")
    w = pd.read_csv(f"{PM_IN}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    comps = pd.read_csv(f"{PM_IN}/nmf_components.tsv", sep="\t").set_index("component")
    # examples: atlas top = destination, strongest relocation, supported by >= 4 baits from >= 3 projects
    ev = atlas.loc[mv.index, ["n_baits_binding", "n_projects_binding"]]
    # ... and whose summed neighbourhood weight is also largest in the destination compartment (panel f shows the
    # summed composition, so an example whose top single neighbourhood is outweighed by another compartment would
    # read as a contradiction)
    ccomp0 = {f"C{k}": comps.loc[k, "compartment"] for k in comps.index}
    cand = mv[(mv.pred == "top") & (ev.n_baits_binding >= 4) & (ev.n_projects_binding >= 3)]
    dom = {g: w.loc[g].groupby(w.columns.map(ccomp0)).sum().idxmax() for g in cand.index if g in w.index}
    ok = [g for g in cand.index if dom.get(g) == cand.loc[g, "to"]]
    ex = cand.loc[ok].sort_values("subcellular_remodeling_score", ascending=False).head(4)
    if len(ex) < 4:
        ex = cand.sort_values("subcellular_remodeling_score", ascending=False).head(4)

    with plt.rc_context():
        ed.nm_rc()
        fig = plt.figure(figsize=(183 * MM, 205 * MM))
        gs = fig.add_gridspec(3, 3, hspace=0.42, wspace=0.42, left=0.04, right=0.975, top=0.93, bottom=0.05,
                              width_ratios=[1.1, 1.0, 1.05], height_ratios=[1, 1, 0.7])

        axa = fig.add_subplot(gs[0, 0])
        schematic(axa)

        # b  small multiples: one mini-map per atlas compartment (High/Medium), plus the authors' own labels
        hm = atlas[atlas.confidence.isin(["High", "Medium"])].predicted_compartment
        m = inf.join(hm.rename("atlas_comp"), how="left")
        m["hein"] = m.low_resolution_annotation_uninfected.map(hv.LOWRES2COARSE)
        sub = gs[0, 1:].subgridspec(2, 4, wspace=0.06, hspace=0.25)
        panels = [NUC, NO, CYTO, PM, ER, MITO, CSK, "hein"]
        axb, axbs = None, []
        for k, c in enumerate(panels):
            ax = fig.add_subplot(sub[k // 4, k % 4])
            axb = axb or ax
            axbs.append(ax)
            ax.scatter(m.UMAP_uninf_1, m.UMAP_uninf_2, s=0.15, color=BG, lw=0, rasterized=True)
            if c == "hein":
                for cc in [CYTO, NUC, PM, ER, MITO]:
                    q = m[m.hein == cc]
                    ax.scatter(q.UMAP_uninf_1, q.UMAP_uninf_2, s=0.25, color=CCOL[cc], lw=0, rasterized=True)
                ax.set_title("Organelle-IP\nlabels (reference)", fontsize=5.5, pad=1.5, color=INK2, linespacing=1.15)
            else:
                q = m[m.atlas_comp == c]
                ax.scatter(q.UMAP_uninf_1, q.UMAP_uninf_2, s=0.6, color=CCOL[c], lw=0, rasterized=True)
                ax.set_title(f"{SHORT8[c]}\n({len(q):,})", fontsize=5.5, pad=1.5, color=INK, linespacing=1.15)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.set_aspect("equal", adjustable="box")

        # c  trajectories
        axc = ax = fig.add_subplot(gs[1, 0])
        ax.scatter(inf.UMAP_uninf_1, inf.UMAP_uninf_2, s=0.6, color=BG, lw=0, rasterized=True)
        for kind, col, z in [("none", "#c9c8c2", 2), ("runner", C_RUN, 3), ("top", C_TOP, 4)]:
            s = mv[mv.pred == kind]
            for _, r in s.iterrows():
                ax.add_patch(FancyArrowPatch((r.UMAP_uninf_1, r.UMAP_uninf_2), (r.UMAP_inf_1, r.UMAP_inf_2),
                                             arrowstyle="-|>", mutation_scale=4, lw=0.6 if kind == "top" else 0.4,
                                             color=col, zorder=z,
                                             shrinkA=0, shrinkB=0))
        for g, r in ex.iterrows():
            ax.text(r.UMAP_inf_1, r.UMAP_inf_2, f" {g}", fontsize=5, color=INK, va="center", zorder=5)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP 1 (uninfected → infected)")
        ax.set_ylabel("UMAP 2")
        ed.nm_style(ax)
        ax.legend(handles=[Line2D([], [], color=C_TOP, lw=1, label="Destination = atlas top"),
                           Line2D([], [], color=C_RUN, lw=1, label="= atlas runner-up"),
                           Line2D([], [], color="#c9c8c2", lw=1, label="Not predicted")],
                  **{**KEY, "ncol": 2, "fontsize": 5, "columnspacing": 0.8})

        # d  Sankey
        axd = fig.add_subplot(gs[1, 1])
        sankey(axd, mv)
        axd.legend(handles=[Patch(color=C_TOP, label="Atlas top"), Patch(color=C_RUN, label="Atlas runner-up"),
                            Patch(color=C_NO, label="Not predicted")],
                   **{**KEY, "ncol": 3, "fontsize": 5, "columnspacing": 0.8})

        # e  quantification
        axe = ax = fig.add_subplot(gs[1, 2])
        names = ["Atlas top", "Atlas top two", "UniProt locations", "HPA locations"]
        d = st[st.panel == "d"].set_index("test").loc[names]
        x = np.arange(len(names))
        ax.bar(x, 100 * d.observed, 0.6, color=[NAVY[3], NAVY[3], GREY, GREY], lw=0)
        ax.scatter(x, 100 * d.expected, marker="_", s=150, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(["Atlas\ntop", "Atlas\ntop two", "UniProt", "HPA"])
        ax.set_ylim(0, 100)
        ax.set_ylabel(f"Destination predicted (%; n = {len(mv)})")
        ax.legend(handles=[Line2D([], [], color=INK, lw=1, label="Expected (permuted)")],
                  **{**KEY, "ncol": 1, "fontsize": 5})
        ed.nm_style(ax)

        # f  examples: atlas neighbourhood composition and relocation
        fsub = gs[2, 0:2].subgridspec(1, 2, width_ratios=[0.2, 1], wspace=0)
        axf = ax = fig.add_subplot(fsub[0, 1])
        ccomp = {f"C{k}": comps.loc[k, "compartment"] for k in comps.index}
        y = np.arange(len(ex))[::-1]
        for yi, (g, r) in zip(y, ex.iterrows()):
            ww = w.loc[g] / w.loc[g].sum()
            by = ww.groupby(ww.index.map(ccomp)).sum().sort_values(ascending=False)
            left = 0.0
            for c, v in by.items():
                if v > 0:
                    ax.barh(yi, v, left=left, color=CCOL.get(c, GREY), height=0.55, lw=0)
                    left += v
        ax.set_yticks(y)
        ax.set_yticklabels([f"{g}\n{SHORT5[r['from']].split(' /')[0]} → {SHORT5[r.to].split(' /')[0]}"
                            for g, r in ex.iterrows()], fontsize=5.5, linespacing=1.2)
        ax.set_xlim(0, 1)
        ax.set_ylim(-0.6, len(ex) - 0.4)
        ax.set_xticks([0, 0.5, 1])
        ax.set_xlabel("Atlas neighbourhood weight (share)")
        ed.nm_style(ax)
        axk = fig.add_subplot(gs[2, 2])
        axk.axis("off")
        axk.legend(handles=[Patch(color=CCOL[c], lw=0, label=CSHORT[c]) for c in [NUC, NO, CYTO, PM, ER, MITO, CSK]]
                   + [Patch(color=GREY, lw=0, label="Low specificity (f)")],
                   loc="center left", frameon=False, fontsize=5.5, handlelength=0.9, title="Compartment (b, d, f)",
                   title_fontsize=5.5, alignment="left")

        for axx, letter, dx, dy in [(axa, "a", -0.02, 0.01), (axb, "b", -0.03, 0.035), (axc, "c", -0.03, 0.045),
                                    (axd, "d", -0.03, 0.045), (axe, "e", -0.05, 0.045), (axf, "f", -0.13, 0.02)]:
            bb = axx.get_position()
            fig.text(bb.x0 + dx, min(bb.y1 + dy, 0.985), letter, fontsize=8, fontweight="bold", va="bottom")
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/Fig_hein2025_remodeling.{ext}", dpi=300)
        _nm = _load_nm()
        _nm.save_panels(fig, {"a": axa, "b": axbs, "c": axc, "d": axd, "e": axe, "f": [axf, axk]},
                        f"{FIG}/Fig_hein2025_remodeling_panels", "hein_remodeling_")
        plt.close(fig)

    with pd.ExcelWriter(f"{FIG}/Fig_hein2025_remodeling_source_data.xlsx") as xw:
        mv[["predicted_compartment", "runner", "confidence", "from", "to", "pred", "UMAP_uninf_1", "UMAP_uninf_2",
            "UMAP_inf_1", "UMAP_inf_2", "subcellular_remodeling_score"]].to_excel(xw, sheet_name="movers")
        pd.crosstab([mv["from"], mv.to], mv.pred).to_excel(xw, sheet_name="d_sankey")
        ex.to_excel(xw, sheet_name="f_examples")
    print("examples:", list(ex.index))
    print(f"{FIG}/Fig_hein2025_remodeling.pdf")


if __name__ == "__main__":
    main()
