#!/usr/bin/env python
"""WT1: sensitivity to the weakest held-out component and what the atlas adds to the follow-up shortlist.

 a  weakest matched component (published 'Proteasome / cytosol' vs held-out component): match r, best alternative r,
    bait-resampling recovery; WT1 neighbourhood enrichment (Fig. 6b) with the component kept vs masked
 b  nearest reference baits by neighbourhood-weight cosine (Supplementary Fig. 11d), ranks with the component kept vs
    masked (top 10)
 c  rank change from WT1 enrichment (log2 fold change) to WT1 enrichment + atlas context, for the union of both top 20s
 d  atlas-assisted top 20 with the baseline ranks, the masked rank and the high-confidence rank

Input: Results/BaitInteractomes/integrated/wt1_query/ranking/ (wt1_atlas_ranking.py)
Output: Results/BaitInteractomes/figures/SuppFig_wt1_ranking.{pdf,png} + _source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util as _ilu

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

_spec = _ilu.spec_from_file_location("nm_style", _CODE + "/figures/nm_style.py")
nm = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(nm)

B = _HPA_ROOT
R = f"{B}/Results/BaitInteractomes/integrated/wt1_query/ranking"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED = nm.INK, nm.INK2, nm.GREY_D
NAVY, GREY, LIGHT = nm.NAVY[3], "#9a9a9a", "#d9d9d9"
BLUE = "#0072B2"
SHORT = {"Membrane-associated, low specificity (channel baits)": "Membrane-assoc., low specificity",
         "Mito. outer membrane": "Mito. outer memb.", "Mito. inner membrane / IMS": "Mito. inner memb.", "Chromatin / transcriptional co-regulators":
         "Chromatin / transcr. co-regulators", "Nucleoplasm / proteasome (TF baits)": "Nucleoplasm (TF baits)"}
LABEL = ["EEA1", "BCL9L", "LDB1", "MAMLD1", "HIVEP2", "TEAD1", "PRR12", "PYGO2", "JUNB", "MAGI1"]


def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.5, length=2, width=0.5)


def main():
    nm.rc()
    pairs = pd.read_csv(f"{R}/P1_matched_pairs.tsv", sep="\t")
    enr = pd.read_csv(f"{R}/P2_enrichment_full_vs_masked.tsv", sep="\t")
    cb = pd.read_csv(f"{R}/P2_bait_cosine_full_vs_masked.tsv", sep="\t", index_col=0)
    cb = cb.drop(index=["PAX3-FOXO1"], errors="ignore")             # fusion bait excluded (2026-12-14); re-rank
    cb["rank_full"], cb["rank_masked"] = cb.cosine_full.rank(ascending=False), cb.cosine_masked.rank(ascending=False)
    full = pd.read_csv(f"{R}/P3_ranking_all_calls.tsv", sep="\t", index_col=0)
    stats = pd.read_csv(f"{R}/P3_shortlist_changes.tsv", sep="\t")
    weak = pairs.iloc[0]

    fig = plt.figure(figsize=(180 * nm.MM, 175 * nm.MM))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.9, 1.25], left=0.2, right=0.985, top=0.93, bottom=0.04, hspace=0.32)
    top = gs[0].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.55)
    bot = gs[1].subgridspec(1, 2, width_ratios=[0.62, 1.6], wspace=0.06)

    # a  enrichment kept vs masked
    ax = fig.add_subplot(top[0])
    e = enr.sort_values("fold_full", ascending=True).reset_index(drop=True)
    y = np.arange(len(e))
    for i, r in e.iterrows():
        if pd.notna(r.fold_masked):
            ax.plot([r.fold_full, r.fold_masked], [i, i], color=LIGHT, lw=1.2, zorder=1)
    sig = e.FDR_full < 0.05
    ax.scatter(e.fold_full, y, s=12, facecolor=np.where(sig, NAVY, "white"), edgecolor=NAVY, lw=0.7, zorder=3,
               label="component kept")
    ax.scatter(e.fold_masked, y, s=12, marker="D", facecolor=np.where(e.FDR_masked < 0.05, BLUE, "white"),
               edgecolor=BLUE, lw=0.7, zorder=3, label="masked")
    ax.axvline(1, color=MUTED, lw=0.5, ls=(0, (2, 2)))
    ax.set_yticks(y)
    lab = [SHORT.get(n, n) for n in e.neighbourhood]
    ax.set_yticklabels(lab, fontsize=5.2)
    for t, n in zip(ax.get_yticklabels(), e.neighbourhood):
        if n == weak.published_name:
            t.set_color("#D55E00")
    ax.set_xlabel("WT1 enrichment (fold over tested proteins)", fontsize=6)
    ax.legend(fontsize=5, frameon=False, loc="lower right", handletextpad=0.2, title="filled, FDR < 0.05",
              title_fontsize=4.8)
    style(ax)
    n_mask = int(enr.loc[enr.neighbourhood == weak.published_name, "called_full"].iloc[0])
    ax.set_title(f"Masked: '{weak.published_name}' (held-out H{int(weak.heldout_id)}; matched r = {weak.r:.2f}; "
                 f"best alternative r = {weak.published_best_heldout_r:.2f};\nrecovered in "
                 f"{weak.resampling_recovery_rate:.0%} of bait-resampled full-map refits; {n_mask} of 340 WT1 calls)",
                 fontsize=5.3, color=INK2, loc="left", pad=4)
    nm.letter(fig, ax, "a", dx=-0.17)

    # b  cosine nearest baits kept vs masked
    ax = fig.add_subplot(top[1])
    t10 = cb.sort_values("rank_full").head(10)
    yy = np.arange(len(t10))[::-1]
    ax.scatter(t10.rank_full, yy, s=12, color=NAVY, zorder=3, label="kept")
    ax.scatter(t10.rank_masked, yy, s=12, marker="D", facecolor="white", edgecolor=BLUE, lw=0.8, zorder=4, label="masked")
    ax.set_yticks(yy)
    ax.set_yticklabels(t10.index, fontsize=5.3)
    ax.set_xlabel(f"Rank among {len(cb)} reference baits\n(neighbourhood-weight cosine)", fontsize=6)
    ax.set_xlim(0, max(12, t10.rank_masked.max() + 1))
    rho = cb[["rank_full", "rank_masked"]].corr(method="spearman").iloc[0, 1]
    ax.text(0.98, 0.97, f"Spearman ρ, all baits = {rho:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=5, color=INK2)
    ax.legend(fontsize=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, borderaxespad=0.2)
    same10 = (cb.sort_values("rank_full").index[:10] == cb.sort_values("rank_masked").index[:10]).all()
    ax.text(0.98, 0.9, "top 10 identical" if same10 else "top 10 differ", transform=ax.transAxes, ha="right", va="top", fontsize=5, color=INK2)
    style(ax)
    nm.letter(fig, ax, "b", dx=-0.1)

    # c  slope plot A -> C
    ax = fig.add_subplot(bot[0])
    m = full[full.atlas_mappable]
    sel = m[(m.rank_A <= 20) | (m.rank_C <= 20)]
    labs_r, labs_l = [], []
    for g, r in sel.iterrows():
        prom = r.rank_C <= 20 and r.rank_A > 20
        dem = r.rank_A <= 20 and r.rank_C > 20
        col = BLUE if prom else ("#D55E00" if dem else GREY)
        lw = 1.0 if (prom or dem) else 0.6
        ax.plot([0, 1], [r.rank_A, r.rank_C], color=col, lw=lw, alpha=0.9)
        ax.scatter([0, 1], [r.rank_A, r.rank_C], s=4, color=col, zorder=3)
        if g in LABEL:
            labs_r.append((r.rank_C, g, col))
            labs_l.append((r.rank_A, g, col))
    ax.set_yscale("log")
    ax.invert_yaxis()

    def place(labs, x, ha):
        labs = sorted(labs)
        pos, last = [], None
        for v, g, col in labs:
            lv = np.log10(v)
            if last is not None and lv - last < 0.085:
                lv = last + 0.085
            pos.append((10 ** lv, v, g, col))
            last = lv
        for yl, v, g, col in pos:
            ax.text(x, yl, g, fontsize=5, va="center", ha=ha, color=col)
            ax.plot([x - 0.035 if ha == "left" else x + 0.035, x - 0.005 if ha == "left" else x + 0.005], [v, yl],
                    color=col, lw=0.3)
    place(labs_r, 1.06, "left")
    place(labs_l, -0.06, "right")
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100, 200])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100", "200"])
    ax.minorticks_off()
    ax.axhline(20.5, color=MUTED, lw=0.5, ls=(0, (2, 2)))
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["WT1\nenrichment", "WT1 enrichment\n+ atlas"], fontsize=5.5)
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylabel(f"Rank among {len(m)} atlas-mappable WT1 calls", fontsize=6)
    s0 = stats[stats.analysis == "primary"].iloc[0]
    ax.set_title(f"{int(s0.C_not_in_A)} of the top 20 enter from outside\nthe enrichment top 20", fontsize=5.5,
                 color=INK2, pad=3)
    style(ax)
    nm.letter(fig, ax, "c", dx=-0.17)

    # d  table
    ax = fig.add_subplot(bot[1])
    ax.set_axis_off()
    tt = m.sort_values("rank_C").head(20)
    extra = m.loc[[g for g in ("EEA1", "BCL9L") if g in m.index]]
    tt = pd.concat([tt, extra])
    cols = [("Protein", 0.0), ("log2FC", 0.105), ("Other baits\ncalled / quant.", 0.185),
            ("Held-out neighbourhood", 0.315), ("Rank\nenrich.", 0.62), ("Rank\nrarity", 0.69), ("Rank\n+ atlas", 0.76),
            ("Masked", 0.84), ("High-\nconf.", 0.915)]
    y0, dy = 0.97, 0.039
    for h, x in cols:
        ax.text(x, y0, h, fontsize=5, fontweight="bold", color=INK, va="bottom", transform=ax.transAxes)
    ax.plot([0, 1], [y0 - 0.005] * 2, color=MUTED, lw=0.5, transform=ax.transAxes)
    for i, (g, r) in enumerate(tt.iterrows()):
        yy = y0 - 0.025 - i * dy - (0.015 if i >= 20 else 0)
        promoted = bool(r.promoted_vs_both)
        robust = promoted and bool(r.promotion_survives_mask) and bool(r.promotion_survives_HC)
        c = BLUE if promoted else INK2
        vals = [g + ("*" if robust else ""), f"{r.max_logFC:.1f}", f"{int(r.other_bait_calls)} / {int(r.other_bait_quantified)}"
                + (" †" if r.sparse_quantification else ""), SHORT.get(r.heldout_neighbourhood, r.heldout_neighbourhood),
                f"{int(r.rank_A)}", f"{int(r.rank_B)}", f"{int(r.rank_C)}", f"{int(r.rank_C_masked)}",
                f"{int(r.HC_rank_C)}" if pd.notna(r.HC_rank_C) else "–"]
        for (h, x), v in zip(cols, vals):
            ax.text(x, yy, v, fontsize=5, color=c, va="center", transform=ax.transAxes,
                    fontweight="bold" if (h == "Protein" and robust) else "normal")
    ax.plot([0, 1], [y0 - 0.025 - 19.5 * dy] * 2, color=MUTED, lw=0.5, transform=ax.transAxes)
    ax.text(0, y0 - 0.025 - 22.6 * dy, "Blue, enters the atlas-assisted top 20 from outside both baseline top 20s; "
            "*, also in the top 20 with the weak component masked and among high-confidence calls; "
            f"†, quantified for < 50 other bait genes. High-conf.: rank among the 60 high-confidence calls.",
            fontsize=4.8, color=INK2, transform=ax.transAxes, va="top", wrap=True)
    nm.letter(fig, ax, "d", dx=-0.01)

    out = f"{FIG}/SuppFig_wt1_ranking"
    # single-panel files (2026-12-10); axes in creation order a, b, c, d
    nm.save_panels(fig, dict(zip("abcd", fig.axes[:4])), out + "_panels", "wt1_ranking_")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)
    with pd.ExcelWriter(out + "_source_data.xlsx") as xw:
        pairs.to_excel(xw, sheet_name="a_matched_pairs", index=False)
        enr.to_excel(xw, sheet_name="a_enrichment_kept_masked", index=False)
        cb.to_excel(xw, sheet_name="b_bait_cosine")
        full.to_excel(xw, sheet_name="c_d_ranking_all_340")
        stats.to_excel(xw, sheet_name="shortlist_changes", index=False)
    print(out + ".pdf")


if __name__ == "__main__":
    main()
