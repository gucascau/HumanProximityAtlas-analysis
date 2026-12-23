#!/usr/bin/env python3
"""Supplementary Fig. 10 - WT1 query (Fig. 7): data quality and robustness.

 a  volcano plot of the atlas WT1 comparison (induced WT1 vs mock): calls (adj. P <= 0.05, logFC > 0.25), the 53
    high-confidence partners of Fig. 6f (fused score >= 0.95) and WT1 itself
 b  WT1 MaxLFQ intensity in the samples of the comparison (induced mock and WT1 cells), and the correlation of
    log2 MaxLFQ intensities between samples (proteins quantified in all of them)
 c  held-out map (built without WT1) vs the published map: correlation of protein weights between components, held-out
    components ordered by their matched published component; text = mean matched r and protein assignment agreement
 d  nearest baits by two measures: partner overlap (Fig. 6e) vs similarity of neighbourhood weights (cosine between the
    WT1 bait's NNLS weights and each bait's weights in the held-out map)
 e  the high-confidence partners: log2 fold change, number of other atlas baits binding, neighbourhood
Inputs: integrated/wt1_query/, Results/WT1Proximity/{PreProcessed/combined_protein.csv, ProxLabToolkit/partial_mnar/*/STATUS}
Output: Results/BaitInteractomes/figures/SuppFig_wt1_query.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

import fig7_wt1 as f7  # noqa: E402

B = _HPA_ROOT
IN, FIG = f7.IN, f7.FIG
WQ = f"{IN}/wt1_query"
WP = f"{B}/Results/WT1Proximity"
INK, INK2, MUTED, DARK, ORANGE, GREY = f7.INK, f7.INK2, f7.GREY_D, f7.DARK, "#D55E00", f7.GREY
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")          # converted to letters by retrofit_letters
# highlighted neighbourhoods as in Fig. 7 (enriched for WT1 partners), {name: (label, colour)}
NB = {n: (n, c) for n, c in f7.nb_colours(pd.read_csv(f"{WQ}/neighbourhood_enrichment.tsv", sep="\t")).items()}


def style(ax, grid="y"):
    f7.nm.clean(ax)
SL = {**f7.SL, "ER membrane (cytosolic face, channel baits)": "ER membrane (cyt. face)",
      "Cytosol (signalling, actin)": "Cytosol (signalling)", "Centrosome / cilium / cytoskeleton": "Centrosome / cilium",
      "Cytosolic ribosome / mRNA turnover": "Ribosome / mRNA turnover",
      "Plasma membrane / Golgi / endolysosome": "PM / Golgi / endolysosome",
      "Plasma membrane / Rho GTPases": "PM / Rho GTPases", "Mito. matrix / mitoribosome": "Mito. matrix",
      "Stress granule / P-body": "Stress granule",
      "Nucleoplasm / chromatin modifiers": "Chromatin modifiers"}
COND = [("Mock_Ind", "mock", GREY), ("NegKTSwt_Ind", "WT1", DARK)]


def status(name):
    line = open(f"{WP}/ProxLabToolkit/partial_mnar/{name}/STATUS").readline()
    lfc, p = re.search(r"WT1 max_logFC ([\d.]+), adjP ([\d.e-]+)", line).groups()
    ndep = int(re.search(r"(\d+) DEPs", line).group(1))
    return float(lfc), float(p), ndep


def main():
    nm.rc()
    w = pd.read_csv(f"{WQ}/wt1_comparison.tsv", sep="\t")
    nodes = pd.read_csv(f"{WQ}/network_nodes.tsv", sep="\t")
    enr = pd.read_csv(f"{WQ}/neighbourhood_enrichment.tsv", sep="\t")
    near = pd.read_csv(f"{WQ}/nearest_baits.tsv", sep="\t")
    corr = pd.read_csv(f"{WQ}/component_match_corr.tsv", sep="\t", index_col=0)
    match = pd.read_csv(f"{WQ}/component_match.tsv", sep="\t")
    agree = pd.read_csv(f"{WQ}/assignment_agreement.tsv", sep="\t")
    hb = pd.read_csv(f"{WQ}/heldout_bait_weights.tsv", sep="\t", index_col=0)
    wc = pd.read_csv(f"{WQ}/wt1_component_weights.tsv", sep="\t", index_col=0).iloc[:, 0]
    cp = pd.read_csv(f"{WP}/PreProcessed/combined_protein.csv", low_memory=False)
    wt1_lfc, wt1_p, _ = status("NegKTSwt_vs_Mock")

    fig = plt.figure(figsize=(7.2, 9.0))
    gs = fig.add_gridspec(3, 1, hspace=0.42, left=0.08, right=0.93, top=0.97, bottom=0.03,
                          height_ratios=[1, 1, 1.05])
    r1 = gs[0].subgridspec(1, 3, wspace=0.45, width_ratios=[1.25, 0.8, 0.95])
    r2 = gs[1].subgridspec(1, 2, wspace=0.45, width_ratios=[1.0, 1.2])

    # a volcano
    ax = fig.add_subplot(r1[0])
    y = -np.log10(w.FinaladjP_FisherCorrected.clip(1e-12))
    hc = w.prey.isin(nodes.prey)
    ax.scatter(w.max_logFC[~w.called], y[~w.called], s=2, color="#e4e2dc", lw=0, rasterized=True)
    ax.scatter(w.max_logFC[w.called & ~hc], y[w.called & ~hc], s=3, color=nm.NAVY[1], lw=0, rasterized=True,
               label=f"called ({int(w.called.sum())})")
    ax.scatter(w.max_logFC[hc], y[hc], s=6, color=DARK, lw=0, label=f"high confidence ({int(hc.sum())}; Fig. 6f)")
    ax.scatter(wt1_lfc, -np.log10(wt1_p), s=30, color=ORANGE, edgecolor=INK, lw=0.5, zorder=5)
    ax.annotate("WT1", (wt1_lfc, -np.log10(wt1_p)), (-6, 5), textcoords="offset points", ha="right", fontsize=5,
                color=INK, fontweight="bold")
    # partners called for <= 5 other atlas baits: labels in a column to the right with leader lines (no overlap)
    spec = nodes[nodes.n_other_baits <= 5].copy()
    spec["yy"] = -np.log10(spec.FinaladjP_FisherCorrected.clip(lower=1e-12))
    spec = spec.sort_values("yy", ascending=False)
    ylab = np.linspace(3.2, 3.2 - 0.22 * (len(spec) - 1), len(spec))
    for r, yl in zip(spec.itertuples(), ylab):
        ax.annotate(r.prey, (r.max_logFC, r.yy), (11.2, yl), textcoords="data", fontsize=5.0, color=INK,
                    va="center", ha="left",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.35, shrinkA=1, shrinkB=1.5, relpos=(0, 0.5)))
    ax.text(11.2, 3.2 + 0.2, "≤ 5 other baits", fontsize=4.6, color=MUTED, va="bottom", ha="left")
    ax.set_xlim(right=16.0)
    ax.axhline(-np.log10(0.05), color=MUTED, lw=0.5, ls="--")
    ax.axvline(0.25, color=MUTED, lw=0.5, ls="--")
    ax.set_xlabel("log2 fold change, WT1 vs mock", fontsize=5.3, color=INK2)
    ax.set_ylabel("−log10 adjusted P", fontsize=5.3, color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="upper left", markerscale=1.5, handletextpad=0.2)
    ax.set_title("a  WT1 vs mock", **TL)
    style(ax, "both")

    # b1 WT1 intensity
    ax = fig.add_subplot(r1[1])
    row = cp[cp.Gene.astype(str) == "WT1"].iloc[0]
    vals = []
    for k, (c, lab, col) in enumerate(COND):
        cols = [x for x in cp.columns if re.match(rf"{c}_\d+ MaxLFQ Intensity$", x)]
        v = np.log2(row[cols].astype(float).replace(0, np.nan))
        vals.append(pd.DataFrame(dict(condition=lab, sample=[x.split(" ")[0] for x in cols], log2_maxlfq=v.values)))
        det = v.dropna()
        ax.scatter(np.full(len(det), k) + np.linspace(-0.12, 0.12, len(det)), det, s=14, color=col, edgecolor=INK,
                   lw=0.3, zorder=3)
        ax.text(k, ax.get_ylim()[0] if False else 0, "", fontsize=1)
        nnd = len(v) - len(det)
        if nnd:
            ax.scatter(np.full(nnd, k) + np.linspace(-0.12, 0.12, nnd), np.full(nnd, 21.0), s=14, facecolor="white",
                       edgecolor=MUTED, lw=0.7, zorder=3)
            ax.text(k, 21.9, "not detected", ha="center", fontsize=5.0, color=MUTED)
    vals = pd.concat(vals)
    ax.set_xticks(range(len(COND)))
    ax.set_xticklabels([l for _, l, _ in COND], fontsize=5.2)
    ax.set_ylabel("WT1 log2 MaxLFQ intensity", fontsize=5.3, color=INK2)
    ax.text(0.03, 0.97, (f"log2 FC {wt1_lfc:.1f}" if os.environ.get("NMSTYLE") else f"WT1 vs mock: log2 FC {wt1_lfc:.1f}\n(ProxLabToolkit)"), transform=ax.transAxes, va="top",
            fontsize=5.0, color=INK2)
    ax.set_xlim(-0.6, len(COND) - 0.4)
    ax.set_ylim(20, 35)
    ax.set_title("b  WT1 expression", **TL)
    style(ax)

    # b2 sample correlation
    ax = fig.add_subplot(r1[2])
    samples = [f"{c}_{i}" for c, _, _ in COND for i in (1, 2, 3)]
    X = np.log2(cp[[f"{s} MaxLFQ Intensity" for s in samples]].astype(float).replace(0, np.nan)).dropna()
    C = np.corrcoef(X.values.T)
    im = ax.imshow(C, cmap="Blues", vmin=np.floor(C.min() * 20) / 20, vmax=1)
    ax.set_xticks(range(len(samples)))
    ax.set_yticks(range(len(samples)))
    short = [s.replace("NegKTSwt_Ind_", "WT1 ").replace("Mock_Ind_", "mock ") for s in samples]
    ax.set_xticklabels(short, fontsize=5.0, rotation=90)
    ax.set_yticklabels(short, fontsize=5.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cb.ax.tick_params(labelsize=5.0)
    cb.set_label("Pearson r", fontsize=5.0)
    ax.set_title(f"   Sample correlation ({len(X):,} proteins)", loc="left", fontsize=6, color=INK, fontweight="bold")
    for sp in ax.spines.values():
        sp.set_visible(False)

    # c component matching
    ax = fig.add_subplot(r2[0])
    order_h = [f"H{h}" for h in match.sort_values("published").heldout]
    M = corr.loc[order_h].values
    ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(M.shape[1]))
    ax.set_yticks(range(M.shape[0]))
    ax.set_xticklabels(range(1, M.shape[1] + 1), fontsize=3.9)
    ax.set_yticklabels(range(1, M.shape[0] + 1), fontsize=3.9)
    ax.set_xlabel("Published component", fontsize=5.1, color=INK2)
    ax.set_ylabel("Held-out component (matched order)", fontsize=5.1, color=INK2)
    same = (agree.heldout == agree.published).mean()
    ax.text(0.0, -0.15, f"mean r = {match.r.mean():.2f}" if os.environ.get("NMSTYLE") else
            f"matched r: mean {match.r.mean():.2f}, min {match.r.min():.2f}\n"
            f"same component for {same:.0%} of {len(agree):,} proteins", transform=ax.transAxes, va="top",
            fontsize=5.0, color=INK2)
    ax.set_title("c  Held-out vs\n    published map", **TL)

    # (former d, all neighbourhoods: now main Fig. 6d)

    # e two similarity measures
    ax = fig.add_subplot(r2[1])
    hbn = hb.div(np.linalg.norm(hb.values, axis=1), axis=0)
    wv = wc.reindex(hb.columns).values
    cos = pd.Series(hbn.values @ (wv / np.linalg.norm(wv)), index=hb.index, name="cosine")
    d = near.set_index("bait").join(cos, how="inner").drop(index=["PAX3-FOXO1"], errors="ignore")  # fusion bait excluded
    tf = d.function_class.fillna("").str.contains("Transcription")
    ax.scatter(d.overlap[~tf], d.cosine[~tf], s=4, color=GREY, lw=0, alpha=0.7, label="other baits")
    ax.scatter(d.overlap[tf], d.cosine[tf], s=6, color=DARK, lw=0, label="transcription regulators")
    lab = {"SOX10", "SOX7", "FOXG1", "SMG7"}
    for b_ in lab:
        if b_ in d.index:
            ax.annotate(b_, (d.loc[b_, "overlap"], d.loc[b_, "cosine"]), (3, 2), textcoords="offset points",
                        fontsize=5.0, color=INK)
    rho = d[["overlap", "cosine"]].corr(method="spearman").iloc[0, 1]
    ax.set_xlabel("Partner overlap with WT1 (Fig. 6e)", fontsize=5.1, color=INK2)
    ax.set_ylabel("Neighbourhood-weight similarity\n(cosine, held-out map)", fontsize=5.1, color=INK2)
    ax.text(0.02, 0.97, (f"ρ = {rho:.2f}" if os.environ.get("NMSTYLE") else f"Spearman ρ = {rho:.2f}\n{len(d)} baits"), transform=ax.transAxes, va="top", fontsize=5.0,
            color=INK2)
    ax.legend(fontsize=5.0, frameon=False, loc="lower right", markerscale=1.5)
    ax.set_title("d  Nearest baits: two measures", **TL)
    style(ax, "both")

    # f partner table
    ax = fig.add_subplot(gs[2])
    ax.axis("off")
    t = nodes.sort_values(["n_other_baits", "max_logFC"], ascending=[True, False]).reset_index(drop=True)
    nper = int(np.ceil(len(t) / 3))
    hdr = ["Protein", "log2FC", "Baits", "Neighbourhood"]
    xo = [0.0, 0.07, 0.115, 0.152]
    for blk in range(3):
        x0 = blk * 0.34
        sub = t.iloc[blk * nper:(blk + 1) * nper]
        for xi, h in zip(xo, hdr):
            ax.text(x0 + xi, 1.0, h, fontsize=5.0, fontweight="bold", color=INK, va="top", transform=ax.transAxes)
        for i, r in enumerate(sub.itertuples()):
            yy = 0.955 - i * (0.93 / nper)
            if i % 2 == 0:
                ax.add_patch(plt.Rectangle((x0 - 0.004, yy - 0.024), 0.33, 0.047, transform=ax.transAxes,
                                           color="#f6f5f1", lw=0, zorder=0))
            col = NB.get(r.neighbourhood, (None, nm.GREY))[1]
            bold = "bold" if r.n_other_baits <= 5 else "normal"
            ax.text(x0, yy, r.prey, fontsize=5.0, color=INK, fontweight=bold, va="center", transform=ax.transAxes)
            ax.text(x0 + 0.07, yy, f"{r.max_logFC:.1f}", fontsize=5.0, color=INK2, va="center",
                    transform=ax.transAxes)
            ax.text(x0 + 0.115, yy, f"{r.n_other_baits}", fontsize=5.0, color=INK2, va="center",
                    transform=ax.transAxes)
            ax.scatter(x0 + 0.155, yy, s=8, color=col, transform=ax.transAxes, clip_on=False)
            ax.text(x0 + 0.163, yy, SL.get(r.neighbourhood, r.neighbourhood), fontsize=5.0, color=INK2,
                    va="center", transform=ax.transAxes)
    ax.set_title(f"e  The {len(t)} high-confidence WT1 partners (Baits: other atlas baits binding the protein; "
                 "bold, ≤ 5)", **TL)

    panels = nm.retrofit_letters(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_wt1_query.{ext}", dpi=300)
    nm.save_panels(fig, panels, f"{FIG}/SuppFig_wt1_query_panels", "wt1_query_")
    with pd.ExcelWriter(f"{FIG}/SuppFig_wt1_query_source_data.xlsx") as xw:
        w.to_excel(xw, sheet_name="a_wt1_vs_mock", index=False)
        vals.to_excel(xw, sheet_name="b_wt1_intensity", index=False)
        pd.DataFrame(C, index=samples, columns=samples).to_excel(xw, sheet_name="b_sample_correlation")
        corr.to_excel(xw, sheet_name="c_component_corr")
        match.to_excel(xw, sheet_name="c_component_match", index=False)
        enr.to_excel(xw, sheet_name="neighbourhood_enrichment", index=False)
        d.reset_index().to_excel(xw, sheet_name="d_bait_similarity", index=False)
        t.to_excel(xw, sheet_name="e_partners", index=False)
    print("written SuppFig_wt1_query", dict(rho=round(rho, 2), same=round(same, 3)))


if __name__ == "__main__":
    main()
