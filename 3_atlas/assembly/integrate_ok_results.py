#!/usr/bin/env python3
"""Integrate the final ProxLabToolkit results of every QC-passing comparison (qc_flag == "ok" in
bait_index.tsv, see link_bait_results.py) into one folder, and draw a PCA of the baits on their
dual-branch Fused_Score.

Results/BaitInteractomes/integrated/
  comparisons.tsv            the comparisons used (comparison_id = <bait_gene>|<PXD>|<comparison>)
  long_results.tsv.gz        one row per comparison x prey: max_logFC, FinalP/FinaladjP_FisherCorrected
                             (the p-value the toolkit calls DEPs on), Fused_Score, count/intensity
                             posteriors, Evidence, n_methods_tested/hit, is_DEP, Confidence
  matrix_<stat>.tsv.gz       prey x comparison matrices for Fused_Score, max_logFC,
                             FinalP_FisherCorrected, FinaladjP_FisherCorrected (empty = not tested)
  gene_level/                same matrices with one representative comparison per bait gene
                             (among comparisons with the bait in its top 10, the one with most
                             binding proteins at adj. P <= 0.05 and logFC > 0.25; otherwise best
                             bait rank)
  pca/                       PCA of comparisons on Fused_Score. Main (pca_fused_score_top50.*): each
                             comparison keeps its TOP_K preys by Fused_Score (others 0), preys in the
                             top list of >= 3 comparisons, each profile scaled to unit L2 norm, then
                             centred - every comparison contributes the same number of hits, so PCs
                             reflect which preys, not how many. Supplementary (pca_fused_score_raw.*):
                             all preys tested in >= MIN_FRAC of comparisons, untested = 0, unscaled;
                             its PC1 mostly tracks the comparison's mean Fused_Score.
Usage: python3 integrate_ok_results.py [--rule partial_mnar]
  --rule partial_mnar: read every comparison's result files from the re-run with ProxLabToolkit's
  impute_rule = "partial_mnar" (Results/Rerun_partial_mnar/<same path>, see 1_reprocessing/rescoring/rerun_impute.R).
  Which comparisons are included (qc_flag in bait_index.tsv) does not change.
PXD058982 (re-deposit of PXD013527) is excluded at this step.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
BI = f"{B}/Results/BaitInteractomes"
OUT = f"{BI}/integrated"
DUPLICATE_DATASETS = ["PXD058982"]   # re-deposit of PXD013527
HCM = f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/baits-v1.txt"
MIN_FRAC = 0.05
TOP_K = 50
COLS = ["Gene", "max_logFC", "FinalP_FisherCorrected", "FinaladjP_FisherCorrected", "Fused_Score",
        "count_posterior", "intensity_posterior", "count_logFC", "Evidence", "n_methods_tested",
        "n_methods_hit"]
STATS = ["Fused_Score", "max_logFC", "FinalP_FisherCorrected", "FinaladjP_FisherCorrected"]
# categorical slots (dataviz reference palette, light mode), fixed order; grey = everything else
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#b4b2a9"


def load():
    idx = pd.read_csv(f"{BI}/bait_index.tsv", sep="\t")
    ok = idx[idx.qc_flag == "ok"].copy()
    # PXD058982 re-deposits the raw files of PXD013527 (same three PPP3CA comparisons): left out here, once, so
    # every downstream analysis sees the same comparisons and PPP3CA's representative is the PXD013527 copy
    ok = ok[~ok.dataset.str.startswith(tuple(DUPLICATE_DATASETS))]
    ok["comparison_id"] = ok.bait_gene + "|" + ok.dataset.str.split("_").str[0] + "|" + ok.comparison
    parts = []
    if "--rule" in sys.argv:
        rule = sys.argv[sys.argv.index("--rule") + 1]
        root = f"{B}/Results/"
        for c in ("fused_csv", "deps_csv"):
            ok[c] = ok[c].str.replace(root, f"{root}Rerun_{rule}/", n=1, regex=False)
        missing = [p for p in list(ok.fused_csv) + list(ok.deps_csv) if not os.path.exists(p)]
        if missing:
            sys.exit(f"{len(missing)} result files missing for rule {rule}, e.g. {missing[0]}")
        print(f"reading results of impute_rule = {rule}")
    for r in ok.itertuples():
        f = pd.read_csv(r.fused_csv, usecols=COLS)
        f = f[f.Gene.notna()].sort_values("Fused_Score", ascending=False).drop_duplicates("Gene")
        deps = pd.read_csv(r.deps_csv, usecols=["ID", "Confidence"]).drop_duplicates("ID")
        f = f.merge(deps.rename(columns={"ID": "Gene"}), on="Gene", how="left")
        f["is_DEP"] = f.Confidence.notna()
        f.insert(0, "comparison_id", r.comparison_id)
        f.insert(1, "bait_gene", r.bait_gene)
        parts.append(f)
    return ok, pd.concat(parts, ignore_index=True).rename(columns={"Gene": "prey"})


def write_matrices(long, ids, d):
    os.makedirs(d, exist_ok=True)
    for s in STATS:
        m = long[long.comparison_id.isin(ids)].pivot(index="prey", columns="comparison_id", values=s)
        m[list(ids)].to_csv(f"{d}/matrix_{s}.tsv.gz", sep="\t")


def pca(long, ok, top_k=None):
    if top_k:
        t = long.sort_values("Fused_Score", ascending=False).groupby("comparison_id").head(top_k)
        m = t.pivot(index="comparison_id", columns="prey", values="Fused_Score").fillna(0)
        m = m.loc[:, (m > 0).sum() >= 3]
        x = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    else:
        m = long.pivot(index="comparison_id", columns="prey", values="Fused_Score")
        m = m.loc[:, m.notna().mean() >= MIN_FRAC].fillna(0)
        x = m.values
    x = x - x.mean(axis=0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    k = 10
    scores = pd.DataFrame(u[:, :k] * s[:k], index=m.index, columns=[f"PC{i + 1}" for i in range(k)])
    load_ = pd.DataFrame(vt[:k].T, index=m.columns, columns=scores.columns)
    meta = ok.set_index("comparison_id")[["bait_gene", "collection", "dataset", "comparison",
                                          "proteins_tested", "n_DEP", "bait_rank"]]
    scores = meta.join(scores, how="right")
    hcm = pd.read_csv(HCM, sep="\t")[["symbol", "expected localization(s)"]].drop_duplicates("symbol")
    loc = dict(zip(hcm.symbol, hcm["expected localization(s)"].str.split(",").str[0].str.strip()))
    scores["HCM_localization"] = scores.bait_gene.map(loc)
    return scores, load_, var, m.shape


def panel(ax, sc, col, var, title, top=None):
    """Scatter PC1/PC2 coloured by `col`: the `top` most frequent levels get fixed slots, rest grey."""
    lv = sc[col].fillna("not in Human Cell Map" if col == "HCM_localization" else "NA")
    order = [v for v in lv.value_counts().index if v not in ("not in Human Cell Map", "NA")]
    keep = order[:top or len(SLOTS)]
    colour = {v: SLOTS[i] for i, v in enumerate(keep)}
    grey = ~lv.isin(keep)
    if grey.any():
        ax.scatter(sc.PC1[grey], sc.PC2[grey], s=14, c=OTHER, linewidths=0.4, edgecolors="white",
                   label=f"other / unannotated (n={grey.sum()})", zorder=1)
    for v in keep:
        sel = lv == v
        ax.scatter(sc.PC1[sel], sc.PC2[sel], s=18, c=colour[v], linewidths=0.4, edgecolors="white",
                   label=f"{v} (n={sel.sum()})", zorder=2)
    ax.set_xlabel(f"PC1 ({var[0] * 100:.1f}%)")
    ax.set_ylabel(f"PC2 ({var[1] * 100:.1f}%)")
    ax.set_title(title, loc="left", fontsize=11)
    ax.grid(color="#e8e7e2", linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))


def label_extremes(ax, sc, n=8):
    for pc in ("PC1", "PC2"):
        for i in list(sc[pc].nlargest(n // 2).index) + list(sc[pc].nsmallest(n // 2).index):
            ax.annotate(sc.loc[i, "bait_gene"], (sc.loc[i, "PC1"], sc.loc[i, "PC2"]), fontsize=6,
                        color="#52514e", xytext=(3, 2), textcoords="offset points")


def main():
    os.makedirs(f"{OUT}/pca", exist_ok=True)
    ok, long = load()
    ok.drop(columns=["link"], errors="ignore").to_csv(f"{OUT}/comparisons.tsv", sep="\t", index=False)
    long.to_csv(f"{OUT}/long_results.tsv.gz", sep="\t", index=False)
    write_matrices(long, list(ok.comparison_id), OUT)
    n_bind = long[(long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS) &
                  (long.prey != long.bait_gene)].groupby("comparison_id").size()
    r = pd.to_numeric(ok.bait_rank, errors="coerce")
    rep = ok.assign(r=r, top10=(r <= 10), n_binding=ok.comparison_id.map(n_bind).fillna(0).astype(int)) \
            .sort_values(["top10", "n_binding", "r"], ascending=[False, False, True]).drop_duplicates("bait_gene")
    write_matrices(long, list(rep.comparison_id), f"{OUT}/gene_level")
    rep.drop(columns=["link", "r", "top10"], errors="ignore").to_csv(f"{OUT}/gene_level/representative_comparisons.tsv",
                                                            sep="\t", index=False)

    for tag, top_k in ((f"top{TOP_K}", TOP_K), ("raw", None)):
        scores, load_, var, shape = pca(long, ok, top_k=top_k)
        scores.to_csv(f"{OUT}/pca/pca_scores_{tag}.tsv", sep="\t")
        load_.to_csv(f"{OUT}/pca/pca_loadings_{tag}.tsv", sep="\t")
        pd.DataFrame({"PC": [f"PC{i + 1}" for i in range(len(var))], "variance_explained": var}) \
          .head(20).to_csv(f"{OUT}/pca/pca_variance_{tag}.tsv", sep="\t", index=False)
        fig, axes = plt.subplots(1, 3, figsize=(19, 5.6))
        panel(axes[0], scores, "collection", var, "a  Collection")
        panel(axes[1], scores, "dataset", var, "b  Project (8 largest)")
        panel(axes[2], scores, "HCM_localization", var, "c  Bait localization (Human Cell Map)")
        label_extremes(axes[0], scores)
        how = f"top {TOP_K} preys per comparison, unit-length scaled" if top_k else "all preys, unscaled"
        fig.suptitle(f"PCA of {shape[0]} QC-passing bait comparisons ({scores.bait_gene.nunique()} bait genes) "
                     f"on dual-branch Fused_Score, {how}, {shape[1]} preys", x=0.01, ha="left", fontsize=12)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(f"{OUT}/pca/pca_fused_score_{tag}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)
        mean_fs = long.groupby("comparison_id").Fused_Score.mean().reindex(scores.index)
        print(f"[{tag}] PCA matrix {shape}; variance PC1-5: {np.round(var[:5] * 100, 1)}; "
              f"Spearman(PC1, mean Fused_Score) = {scores.PC1.corr(mean_fs, method='spearman'):.2f}")
        for pc in ("PC1", "PC2"):
            print(f"  {pc} top preys +:", ", ".join(load_[pc].nlargest(10).index),
                  "| -:", ", ".join(load_[pc].nsmallest(10).index))

    print(f"{len(ok)} comparisons, {ok.bait_gene.nunique()} bait genes, {long.prey.nunique()} preys, "
          f"{len(long)} comparison x prey rows")

if __name__ == "__main__":
    main()
