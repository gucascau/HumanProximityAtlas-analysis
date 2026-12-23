#!/usr/bin/env python3
"""Compare labelling technologies for bait genes profiled with two of them (QC-passing comparisons).

Per gene x technology one representative comparison with >= 1 binding protein (bait in its own top 10, then most
binding proteins; else best bait rank). Binding protein = adj. P <= ADJ_P and logFC > LOGFC, bait excluded.
Per gene (technology A vs B):
  overlap      universe = proteins TESTED in both comparisons; Fisher exact test (one-sided, greater)
               of binding in A vs binding in B -> odds ratio, P; Jaccard
  logFC        Spearman correlation of max_logFC over proteins tested in both
  specific     binding in one technology and tested-but-not-binding in the other ("specific"), or
               not detected at all in the other ("not detected")
  composition  share of binding proteins per localization / function class, A vs B: chi-square per
               gene, and Fisher exact per class with BH correction across all genes x classes
Output: Results/BaitInteractomes/integrated/technology_comparison/
Usage: python3 compare_technologies.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2_contingency, fisher_exact, spearmanr  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/technology_comparison"
ADJ_P, LOGFC = 0.05, 0.25
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#d3d1c7"
INK, INK2 = "#2b2a27", "#52514e"


def representatives(summ):
    s = summ.assign(r=pd.to_numeric(summ.bait_rank, errors="coerce"))
    s["top10"] = s.r <= 10
    s = s.sort_values(["top10", "n_binding_proteins", "r"], ascending=[False, False, True])
    return s.drop_duplicates(["bait_gene", "technology"])


def calls(long, cid, bait):
    d = long[long.comparison_id == cid].set_index("prey")
    d = d[~d.index.isin(BACKGROUND | {bait})]
    bind = (d.FinaladjP_FisherCorrected <= ADJ_P) & (d.max_logFC > LOGFC) & (d.n_methods_hit >= MIN_METHODS)
    return d, set(d.index[bind])


def composition_tests(gene, ta, tb, a_set, b_set, cls, kind):
    ca = cls.reindex(sorted(a_set)).fillna("Other/unclassified").value_counts()
    cb = cls.reindex(sorted(b_set)).fillna("Other/unclassified").value_counts()
    tab = pd.concat([ca, cb], axis=1, keys=[ta, tb]).fillna(0).astype(int)
    # chi-square only on non-empty rows and columns (one enzyme can have no calls in a class set; 2026-12-23)
    t2 = tab.loc[tab.sum(axis=1) > 0, tab.sum(axis=0) > 0]
    chi_p = chi2_contingency(t2.values)[1] if t2.shape[0] > 1 and t2.shape[1] > 1 else np.nan
    rows = []
    for c in tab.index:
        x = [[tab.loc[c, ta], len(a_set) - tab.loc[c, ta]], [tab.loc[c, tb], len(b_set) - tab.loc[c, tb]]]
        orr, p = fisher_exact(x)
        rows.append(dict(bait_gene=gene, kind=kind, cls=c, tech_A=ta, tech_B=tb, n_A=tab.loc[c, ta],
                         frac_A=tab.loc[c, ta] / max(len(a_set), 1), n_B=tab.loc[c, tb],
                         frac_B=tab.loc[c, tb] / max(len(b_set), 1), odds_ratio_A_vs_B=orr, P=p))
    return chi_p, rows


def main():
    os.makedirs(OUT, exist_ok=True)
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    # only comparisons with at least one called protein besides the bait can represent an enzyme (2026-12-23: the
    # curated labels make two CTNNB1 TurboID comparisons of PXD067416, with no calls, the only TurboID ones)
    summ = summ[summ.n_binding_proteins > 0]
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    multi = summ.groupby("bait_gene").technology.nunique()
    genes = sorted(multi[multi >= 2].index)
    rep = representatives(summ[summ.bait_gene.isin(genes)])
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit", "Fused_Score"])
    long = long[long.comparison_id.isin(rep.comparison_id)]

    pair_rows, prot_rows, comp_rows, scat = [], [], [], {}
    for g in genes:
        r = rep[rep.bait_gene == g].sort_values("technology")
        (ia, ra), (ib, rb) = list(r.iterrows())[:2]
        ta, tb = ra.technology, rb.technology
        da, a_all = calls(long, ra.comparison_id, g)
        db, b_all = calls(long, rb.comparison_id, g)
        U = da.index.intersection(db.index)
        a, b = a_all & set(U), b_all & set(U)
        both = a & b
        tab = [[len(both), len(a - b)], [len(b - a), len(U) - len(a | b)]]
        orr, p_ov = fisher_exact(tab, alternative="greater")
        rho, p_rho = spearmanr(da.loc[U, "max_logFC"], db.loc[U, "max_logFC"])
        chi_loc, rl = composition_tests(g, ta, tb, a_all, b_all, ann.location_class, "localization")
        chi_fun, rf = composition_tests(g, ta, tb, a_all, b_all, ann.function_class, "function")
        comp_rows += rl + rf
        pair_rows.append(dict(
            bait_gene=g, tech_A=ta, PXD_A=ra.PXD_ID, comparison_A=ra.comparison, n_binding_A=len(a_all),
            tech_B=tb, PXD_B=rb.PXD_ID, comparison_B=rb.comparison, n_binding_B=len(b_all),
            same_study=ra.PXD_ID == rb.PXD_ID, tested_both=len(U), binding_A_in_universe=len(a),
            binding_B_in_universe=len(b), shared=len(both), A_specific=len(a - b), B_specific=len(b - a),
            A_not_detected_in_B=len(a_all - set(U)), B_not_detected_in_A=len(b_all - set(U)),
            jaccard=len(both) / max(len(a | b), 1), overlap_odds_ratio=orr, overlap_P=p_ov,
            logFC_spearman=rho, logFC_spearman_P=p_rho, localization_chi2_P=chi_loc, function_chi2_P=chi_fun))
        for p in sorted(a_all | b_all):
            st = ("both" if p in both else
                  f"{ta} only (tested in {tb})" if p in a - b else
                  f"{tb} only (tested in {ta})" if p in b - a else
                  f"{ta} only (not detected in {tb})" if p in a_all else f"{tb} only (not detected in {ta})")
            prot_rows.append(dict(bait_gene=g, binding_protein=p, status=st,
                                  logFC_A=da.max_logFC.get(p), adjP_A=da.FinaladjP_FisherCorrected.get(p),
                                  logFC_B=db.max_logFC.get(p), adjP_B=db.FinaladjP_FisherCorrected.get(p),
                                  tech_A=ta, tech_B=tb, location_class=ann.location_class.get(p),
                                  function_class=ann.function_class.get(p)))
        scat[g] = (ta, tb, ra.PXD_ID, rb.PXD_ID, da.loc[U, "max_logFC"], db.loc[U, "max_logFC"], U, a, b, rho, orr, p_ov)

    pairs = pd.DataFrame(pair_rows)
    for c in ("overlap_P", "logFC_spearman_P", "localization_chi2_P", "function_chi2_P"):
        pairs[c.replace("_P", "_BH")] = multipletests(pairs[c].fillna(1), method="fdr_bh")[1]
    pairs.to_csv(f"{OUT}/technology_pairs_summary.tsv", sep="\t", index=False)
    pd.DataFrame(prot_rows).to_csv(f"{OUT}/technology_binding_proteins.tsv", sep="\t", index=False)
    comp = pd.DataFrame(comp_rows)
    comp["BH"] = np.nan
    for k in ("localization", "function"):
        m = comp.kind == k
        comp.loc[m, "BH"] = multipletests(comp.loc[m, "P"], method="fdr_bh")[1]
    comp.to_csv(f"{OUT}/technology_composition_tests.tsv", sep="\t", index=False)
    rep.drop(columns=["r", "top10"]).to_csv(f"{OUT}/representative_comparisons.tsv", sep="\t", index=False)

    plot_scatter(scat)
    plot_composition(pairs, comp)

    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(pairs[["bait_gene", "tech_A", "PXD_A", "n_binding_A", "tech_B", "PXD_B", "n_binding_B", "tested_both",
                     "shared", "A_specific", "B_specific", "jaccard", "overlap_odds_ratio", "overlap_BH",
                     "logFC_spearman", "localization_chi2_BH"]].round(4).to_string(index=False))
        sig = comp[(comp.BH <= 0.05)].sort_values(["kind", "BH"])
        print(f"\nclasses differing between technologies (BH <= 0.05): {len(sig)}")
        print(sig[["bait_gene", "kind", "cls", "tech_A", "frac_A", "tech_B", "frac_B", "odds_ratio_A_vs_B", "BH"]]
              .round(4).to_string(index=False))


def style(ax):
    ax.grid(color="#e8e7e2", linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def plot_scatter(scat):
    n = len(scat)
    cols = 3
    fig, axes = plt.subplots(int(np.ceil(n / cols)), cols, figsize=(14, 4.3 * np.ceil(n / cols)))
    for ax, (g, (ta, tb, pa, pb, xa, xb, U, a, b, rho, orr, p)) in zip(axes.flat, scat.items()):
        st = pd.Series("neither", index=U)
        st[[u for u in U if u in a and u not in b]] = "A"
        st[[u for u in U if u in b and u not in a]] = "B"
        st[[u for u in U if u in a and u in b]] = "both"
        for k, c, lab, z in (("neither", OTHER, "not binding", 1), ("A", SLOTS[1], f"{ta} only", 2),
                             ("B", SLOTS[2], f"{tb} only", 2), ("both", SLOTS[0], "both", 3)):
            sel = st == k
            ax.scatter(xa[sel], xb[sel], s=9 if k == "neither" else 13, c=c, linewidths=0.3,
                       edgecolors="white", zorder=z, label=f"{lab} ({sel.sum()})")
        ax.axhline(LOGFC, color="#b4b2a9", lw=0.6, ls="--")
        ax.axvline(LOGFC, color="#b4b2a9", lw=0.6, ls="--")
        ax.set_xlabel(f"logFC, {ta} ({pa})", fontsize=8, color=INK2)
        ax.set_ylabel(f"logFC, {tb} ({pb})", fontsize=8, color=INK2)
        ax.set_title(f"{g}   rho = {rho:.2f}; overlap OR = {orr:.1f}, P = {p:.1g}", loc="left", fontsize=9, color=INK)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=6, frameon=False, loc="upper left")
        style(ax)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.suptitle("Same bait, two labelling technologies: logFC of proteins tested in both "
                 f"(binding = adj. P <= {ADJ_P} and logFC > {LOGFC}; dashed = logFC cutoff)",
                 x=0.01, ha="left", fontsize=12, color=INK)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/technology_logFC_scatter.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_composition(pairs, comp):
    loc = comp[comp.kind == "localization"]
    order = loc.groupby("cls").n_A.sum().add(loc.groupby("cls").n_B.sum()).sort_values(ascending=False)
    named = [c for c in order.index if c not in ("Other/unclassified", "Not in UniProt")][:len(SLOTS)]
    colour = {c: SLOTS[i] for i, c in enumerate(named)}
    fig, ax = plt.subplots(figsize=(12, 0.62 * 2 * len(pairs) + 1.5))
    y, ticks, labels = 0, [], []
    for r in pairs.itertuples():
        for tech, pxd, side in ((r.tech_A, r.PXD_A, "A"), (r.tech_B, r.PXD_B, "B")):
            sub = loc[loc.bait_gene == r.bait_gene].set_index("cls")
            frac = sub[f"frac_{side}"]
            left = 0
            for c in named + ["rest"]:
                v = frac.reindex(named).fillna(0)[c] if c != "rest" else 1 - frac.reindex(named).fillna(0).sum()
                if v <= 0:
                    continue
                ax.barh(y, v, left=left, height=0.8, color=colour.get(c, OTHER), edgecolor="white", linewidth=1)
                if c != "rest" and side == "B" and sub.loc[c, "BH"] <= 0.05:
                    ax.text(left + v / 2, y + 0.5, "*", ha="center", va="center", fontsize=11, color=INK)
                left += v
            ticks.append(y)
            labels.append(f"{r.bait_gene}  {tech} ({pxd}, n={r.n_binding_A if side == 'A' else r.n_binding_B})")
            y += 1
        y += 0.6
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=8, color=INK2)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("Share of binding proteins", color=INK2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colour[c]) for c in named] + \
              [plt.Rectangle((0, 0), 1, 1, color=OTHER)]
    ax.legend(handles, named + ["other / unclassified"], fontsize=7, frameon=False, loc="upper left",
              bbox_to_anchor=(1.0, 1.0), title="Binding-protein localization", title_fontsize=8)
    ax.set_title("Localization of binding proteins per technology (* = class share differs, Fisher BH <= 0.05)",
                 loc="left", fontsize=11, color=INK)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/technology_localization_composition.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
