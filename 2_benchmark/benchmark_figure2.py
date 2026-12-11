#!/usr/bin/env python3
"""Figure 2: benchmark of ProxLabToolkit against SAINTexpress and the single statistical methods.

Methods (all on the same comparisons and samples):
  ProxLabToolkit consensus  FinalP_FisherCorrected / FinaladjP_FisherCorrected, max_logFC (the toolkit's call)
  ProxLabToolkit fused      Fused_Score (dual-branch count x intensity score; ranking only)
  Ablations                 Fisher combination without correlation correction (FinaladjP_Fisher); count branch only
                            (P_count, BH); single intensity methods Limma, ROTS, DEP, proDA, DEqMS, MSstats
  SAINTexpress (spc / int)  SaintScore (ranking), BFDR <= 0.05 (call); spectral counts or MaxLFQ intensity
  Perseus-style t-test      log2 MaxLFQ, down-shifted normal imputation, Student t-test, BH (run_perseus_benchmark.py)
  CompPASS (WD), HGScore    SMAD; project-level multi-bait scoring; call = top 5% of the comparison's preys
  SFINX                     sfinx (default); reported interactions = calls; score -log10 P (real comparisons only)
  MiST                      reimplemented, HIV-trained weights; call MiST >= 0.75
  CRAPome FC-A / FC-B       fold change vs mean / top-3 controls (+1 pseudocount); call FC >= 3
Call rule: adj. P <= 0.05 and logFC > 0.25 (P-based methods); SAINT BFDR <= 0.05.
Ranking score: -log10(P) for logFC > 0 (else 0); Fused_Score; SaintScore.
Bait itself and endogenously biotinylated carboxylases are excluded from every evaluation.
Panels
  a  Null calibration: control-vs-control comparisons (Results/Benchmark/null.tsv); every call is false.
     Calls per null comparison and % of null comparisons with >= 1 call.
  b  Localization: precision of calls = share of calls whose UniProt compartment overlaps the bait's
     (cytosol / RNA-granule class ignored; preys without annotation skipped), vs calls per comparison.
  c  Known physical interactions (non-PL: BioGRID non-PL, BioPlex, CORUM, HuRI, IntAct non-PL): precision of
     calls vs calls per comparison.
  d  Threshold-free accuracy: per-comparison ROC AUC for the localization and physical ground truths.
  e  Reproducibility: same bait gene in different projects; Jaccard index of the top-50 ranked preys.
Output: Results/Benchmark/benchmark_{calls,auc,null,reproducibility}.tsv, figures/fig2_benchmark.{pdf,png}
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import itertools
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
FIG = f"{B}/Results/BaitInteractomes/figures"
sys.path.insert(0, f"{_CODE}")
sys.path.insert(0, f"{_CODE}/3_atlas/network_comparison")
from proximity_map import coarse_set, load_annotations  # noqa: E402
from annotate_binding_proteins import load_references, support_columns, symbol_mapper  # noqa: E402

# multi-bait tools not run on the null splits (they need several baits per project)
NO_NULL = {"HGScore", "SFINX"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
ADJ, LFC, TOPN = 0.05, 0.25, 50
# ProxLabToolkit is scored with its own default call (as run_pl_dea()): adjusted P <= 0.05, logFC > 0.25, >= 3 tests;
# 'ProxLabToolkit (q 0.10)' = the documented sensitive setting (same score, adjusted P <= 0.10)
TK_ADJ, TK_ADJ_SENS, TK_MIN_METHODS = 0.05, 0.10, 3
TK_SENS = "ProxLabToolkit (q 0.10)"
BROAD = "Cytosol / RNA granules"
# method -> (P column, adj column or None (BH computed), logFC column)
PMETH = {"Limma": ("Limma_P.Value", "Limma_adj.P.Val", "Limma_logFC"),
         "ROTS": ("ROTS_P.Value", "ROTS_adj.pval", "ROTS_logFC"),
         "DEP": ("DEP_P.Value", "DEP_adj.P.Val", "DEP_logFC"),
         "proDA": ("proDA_P.Value", "proDA_adj.P.Val", "proDA_logFC"),
         "DEqMS": ("DEqMS_P.Value", "DEqMS_adj.P.Val", "DEqMS_logFC"),
         "MSstats": ("MSstats_P.Value", "MSstats_adj.P.Val", "MSstats_logFC"),
         "Count branch": ("P_count", None, "count_logFC"),
         "Fisher (uncorrected)": ("FinalP_Fisher", "FinaladjP_Fisher", "max_logFC"),
         "ProxLabToolkit": ("FinalP_FisherCorrected", "FinaladjP_FisherCorrected", "max_logFC")}
ORDER = ["ProxLabToolkit", "ProxLabToolkit (q 0.10)", "ProxLabToolkit fused", "Fisher (uncorrected)", "Count branch", "Limma", "ROTS", "DEP",
         "proDA", "DEqMS", "MSstats", "SAINTexpress-spc", "SAINTexpress-int", "Perseus t-test", "MiST", "CompPASS",
         "HGScore", "SFINX", "CRAPome FC-A", "CRAPome FC-B"]
COL = {"ProxLabToolkit": "#184f95", "ProxLabToolkit fused": "#2a78d6", "Fisher (uncorrected)": "#8fb3e3",
       "Count branch": "#8fb3e3", "SAINTexpress-spc": "#eb6834", "SAINTexpress-int": "#eb6834",
       "Perseus t-test": "#e34948", "MiST": "#1baf7a", "CompPASS": "#1baf7a", "HGScore": "#1baf7a",
       "SFINX": "#1baf7a", "CRAPome FC-A": "#6250d6", "CRAPome FC-B": "#6250d6"}
# colour = method family (<= 8 hues): toolkit blues; single-method ablations grey; SAINT orange/amber; t-test red;
# multi-bait AP-MS scores green; fold change purple
EXTERNAL = {"SAINTexpress-spc": "SAINT", "SAINTexpress-int": "SAINT_int", "Perseus t-test": "Perseus",
            "MiST": "MiST", "CompPASS": "CompPASS", "HGScore": "HGScore", "SFINX": "SFINX",
            "CRAPome FC-A": "CRAPome_FCA", "CRAPome FC-B": "CRAPome_FCB"}
SCORE_CALL = {"MiST": lambda s: s >= 0.75, "CRAPome FC-A": lambda s: s >= 3, "CRAPome FC-B": lambda s: s >= 3,
              "CompPASS": "top5", "HGScore": "top5", "SFINX": lambda s: s > 0}
GREY = "#b4b2a9"
MM = 1 / 25.4
INK, INK2, MUTED, GRIDC = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"


def safe(key):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", key)


# Which ProxLabToolkit run to evaluate: "partial_mnar" (default; current toolkit missing-value rule, re-run outputs
# under Results/Rerun_partial_mnar/, see rerun_impute.R) or "mixed" (original runs at the paths in the tables).
TOOLKIT_RULE = os.environ.get("PL_TOOLKIT_RULE", "partial_mnar")
# component scores of the toolkit: kept in every table, left out of the figure panels (not stand-alone methods;
# Fused_Score saturates near 1, so it cannot rank at a fixed false-call budget)
FIG_EXCLUDE = {"ProxLabToolkit fused", "Count branch"}


def load_toolkit(out_dir, name):
    if TOOLKIT_RULE != "mixed":
        root = _HPA_ROOT + "/Results/"
        out_dir = out_dir.replace(root, f"{root}Rerun_{TOOLKIT_RULE}/", 1)
    f = f"{out_dir}/{name}__FusedInteractomeScore.csv"
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f, low_memory=False)
    d = d.rename(columns={"Gene": "prey"}) if "Gene" in d else d.rename(columns={"ID": "prey"})
    return d


def load_external(kind, key):
    out = {}
    for meth, sub in EXTERNAL.items():
        f = f"{BM}/{sub}/{kind}/{safe(key)}.tsv"
        if os.path.exists(f):
            out[meth] = pd.read_csv(f, sep="\t")
    return out


def method_table(d, ext):
    """Prey x method: score (higher = stronger) and call, on the toolkit's tested proteins."""
    out = {}
    for m, (pc, ac, lc) in PMETH.items():
        if pc not in d or d[pc].isna().all():
            continue
        p = d[pc].astype(float)
        lf = d[lc].astype(float) if lc in d else pd.Series(np.nan, index=d.index)
        adj = d[ac].astype(float) if ac and ac in d else pd.Series(np.nan, index=d.index)
        if ac is None or adj.isna().all():
            ok = p.notna()
            adj = pd.Series(np.nan, index=d.index)
            adj[ok] = multipletests(p[ok], method="fdr_bh")[1]
        score = np.where(lf > 0, -np.log10(p.clip(1e-300)), 0.0)
        score = np.where(p.isna(), np.nan, score)
        call = (adj <= ADJ) & (lf > LFC)
        if m == "ProxLabToolkit":
            votes = d.n_methods_hit.astype(float) if "n_methods_hit" in d else pd.Series(np.inf, index=d.index)
            call = (adj <= TK_ADJ) & (lf > LFC) & (votes >= TK_MIN_METHODS)
            out[TK_SENS] = pd.DataFrame({"prey": d.prey, "score": score,
                                         "call": (adj <= TK_ADJ_SENS) & (lf > LFC) & (votes >= TK_MIN_METHODS)})
        out[m] = pd.DataFrame({"prey": d.prey, "score": score, "call": call})
    if "Fused_Score" in d:
        # Fused_Score is not directional (depleted proteins can score high), so like the P-based scores it ranks
        # only enriched proteins (max_logFC > 0; others 0)
        fz = d.Fused_Score.astype(float).where(d.max_logFC.astype(float) > 0, 0.0) if "max_logFC" in d \
            else d.Fused_Score.astype(float)
        out["ProxLabToolkit fused"] = pd.DataFrame({"prey": d.prey, "score": fz,
                                                    "call": out["ProxLabToolkit"]["call"].values
                                                    if "ProxLabToolkit" in out else False})
    for meth, e in ext.items():
        if meth.startswith("SAINT"):
            e = e.rename(columns={"PreyGene": "prey"}).drop_duplicates("prey").set_index("prey").reindex(d.prey)
            out[meth] = pd.DataFrame({"prey": d.prey, "score": e.SaintScore.fillna(0).values,
                                      "call": (e.BFDR <= ADJ).fillna(False).values})
        elif meth in SCORE_CALL:                          # (prey, score) tables
            e = e.drop_duplicates("prey").set_index("prey").reindex(d.prey)
            sc = e.score.astype(float).fillna(0).values
            rule = SCORE_CALL[meth]
            call = sc >= np.quantile(sc[sc > 0], 0.95) if rule == "top5" and (sc > 0).any() else \
                (np.zeros(len(sc), bool) if rule == "top5" else rule(sc))
            out[meth] = pd.DataFrame({"prey": d.prey, "score": sc, "call": call & (sc > 0)})
        else:                                             # Perseus
            e = e.drop_duplicates("prey").set_index("prey").reindex(d.prey)
            sc = np.where(e.logFC > 0, -np.log10(e.P.clip(1e-300)), 0.0)
            out[meth] = pd.DataFrame({"prey": d.prey, "score": np.nan_to_num(sc, nan=0.0),
                                      "call": ((e.adjP <= ADJ) & (e.logFC > LFC)).fillna(False).values})
    return out


def main():
    real = pd.read_csv(f"{BM}/real.tsv", sep="\t")
    null = pd.read_csv(f"{BM}/null.tsv", sep="\t")
    up, _, _ = load_annotations()
    sets = {g: coarse_set(t) - {BROAD} for g, t in up.cc_text.items()}
    m, ens = symbol_mapper()
    ref = load_references(m, ens)

    # ---- null calibration
    nrows = []
    for r in null.itertuples():
        d = load_toolkit(r.out_dir, r.name)
        s = load_external("null", f"{r.dataset}|{r.name}")
        if d is None:
            continue
        d = d[~d.prey.isin(BACKGROUND)]
        for meth, t in method_table(d, s).items():
            nrows.append(dict(null=r.name, method=meth, n_tested=len(t), n_calls=int(t.call.sum())))
    nul = pd.DataFrame(nrows)
    nul.to_csv(f"{BM}/benchmark_null.tsv", sep="\t", index=False)

    # ---- real comparisons
    crow, arow, tops = [], [], {}
    for k, r in enumerate(real.itertuples()):
        d = load_toolkit(r.out_dir, r.name)
        s = load_external("real", r.comparison_id)
        if d is None:
            continue
        d = d[(d.prey != r.bait_gene) & ~d.prey.isin(BACKGROUND)].reset_index(drop=True)
        bset = sets.get(r.bait_gene, set())
        loc = np.array([np.nan if not sets.get(p) or not bset else float(bool(sets[p] & bset)) for p in d.prey])
        pairs = pd.DataFrame({"bait_gene": r.bait_gene, "prey": d.prey,
                              "PXD": r.comparison_id.split("|")[1]})
        pairs["bait_hgnc"], pairs["prey_hgnc"] = pairs.bait_gene.map(m), pairs.prey.map(m)
        sup = support_columns(pairs, ref)
        phys = (sup.BioGRID_nonPL | sup.BioPlex_293T | sup.BioPlex_HCT116 | sup.CORUM | sup.HuRI
                | sup.IntAct_nonPL).astype(float).values
        for meth, t in method_table(d, s).items():
            c = t.call.values.astype(bool)
            sc = np.nan_to_num(t.score.values.astype(float), nan=0.0)
            row = dict(comparison_id=r.comparison_id, method=meth, n_tested=len(t), n_calls=int(c.sum()),
                       loc_annot_calls=int((~np.isnan(loc) & c).sum()), loc_true_calls=int(np.nansum(loc[c])),
                       phys_true_calls=int(phys[c].sum()))
            crow.append(row)
            a = {}
            ok = ~np.isnan(loc)
            if ok.sum() > 20 and 0 < loc[ok].sum() < ok.sum():
                a["auc_loc"] = roc_auc_score(loc[ok], sc[ok])
            if 0 < phys.sum() < len(phys):
                a["auc_phys"] = roc_auc_score(phys, sc)
            arow.append(dict(comparison_id=r.comparison_id, method=meth, **a))
            tops[(r.comparison_id, meth)] = set(t.prey.values[np.argsort(-sc)[:TOPN]])
        if k % 100 == 0:
            print(f"{k} comparisons", flush=True)
    calls = pd.DataFrame(crow)
    auc = pd.DataFrame(arow)
    calls.to_csv(f"{BM}/benchmark_calls.tsv", sep="\t", index=False)
    auc.to_csv(f"{BM}/benchmark_auc.tsv", sep="\t", index=False)

    # ---- reproducibility across projects
    real["PXD"] = real.comparison_id.str.split("|").str[1]
    rep = []
    for bait, g in real.groupby("bait_gene"):
        if g.PXD.nunique() < 2:
            continue
        for (i, a), (j, b) in itertools.combinations(g.iterrows(), 2):
            if a.PXD == b.PXD:
                continue
            for meth in ORDER:
                x, y = tops.get((a.comparison_id, meth)), tops.get((b.comparison_id, meth))
                if x and y:
                    rep.append(dict(bait_gene=bait, pair=f"{a.comparison_id} ~ {b.comparison_id}", method=meth,
                                    jaccard=len(x & y) / len(x | y)))
    rep = pd.DataFrame(rep)
    rep.to_csv(f"{BM}/benchmark_reproducibility.tsv", sep="\t", index=False)
    summarize_and_plot(nul, calls, auc, rep)


def summarize_and_plot(nul, calls, auc, rep):
    meths = [m for m in ORDER if m in set(calls.method)]
    s = calls.groupby("method").agg(comparisons=("n_calls", "size"), median_calls=("n_calls", "median"),
                                    loc_true=("loc_true_calls", "sum"), loc_annot=("loc_annot_calls", "sum"),
                                    phys_true=("phys_true_calls", "sum"), calls=("n_calls", "sum"))
    s["precision_loc"] = s.loc_true / s.loc_annot
    s["precision_phys"] = s.phys_true / s.calls
    s = s.join(auc.groupby("method")[["auc_loc", "auc_phys"]].median())
    if len(nul):
        s = s.join(nul.groupby("method").agg(null_mean_calls=("n_calls", "mean"),
                                             null_frac_any=("n_calls", lambda x: (x > 0).mean())))
        s.loc[s.index.isin(NO_NULL), ["null_mean_calls", "null_frac_any"]] = np.nan
    if len(rep):
        s = s.join(rep.groupby("method").jaccard.median().rename("median_jaccard_top50"))
    s = s.reindex(meths)
    s.to_csv(f"{BM}/benchmark_summary.tsv", sep="\t")
    print(s.round(3).to_string())

    meths = [m for m in meths if m not in FIG_EXCLUDE]   # figure only; benchmark_summary.tsv keeps all rows
    s = s.reindex(meths)
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(180 * MM, 125 * MM))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.55)
    col = [COL.get(mm, GREY) for mm in meths]

    def clean(ax):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(MUTED)
            ax.spines[sp].set_linewidth(0.5)
        ax.tick_params(colors=INK2, labelsize=5.6, length=2, width=0.5)

    ax = fig.add_subplot(gs[0, 0])
    if len(nul):
        notrun = [mm in NO_NULL for mm in meths]
        v = s.null_frac_any.where(~np.array(notrun)).fillna(0) * 100
        ax.barh(range(len(meths)), v.values, color=col, height=0.65)
        for i, (fa, mc, nr) in enumerate(zip(v.values, s.null_mean_calls.fillna(0).values, notrun)):
            ax.text(fa + 1, i, "not run" if nr else f"{mc:.1f}", va="center", fontsize=5.2,
                    color=MUTED if nr else INK2, style="italic" if nr else "normal")
        ax.set_xlabel("% of null comparisons with >= 1 call\n(label: mean false calls)", fontsize=5.8, color=INK2)
    ax.set_yticks(range(len(meths)))
    ax.set_yticklabels(meths, fontsize=5.6)
    ax.invert_yaxis()
    clean(ax)
    ax.set_title(f"a  Null control-vs-control ({nul.null.nunique() if len(nul) else 0})", loc="left", fontsize=7,
                 color=INK)

    for k, (col_p, lab, title) in enumerate((("precision_loc", "Calls in the bait's compartment (%)",
                                              "b  Localization"),
                                             ("precision_phys", "Calls with known physical interaction (%)",
                                              "c  Known interactions"))):
        ax = fig.add_subplot(gs[0, 1 + k])
        for mm, cc in zip(meths, col):
            ax.scatter(s.loc[mm, "median_calls"], s.loc[mm, col_p] * 100, s=22 if mm in COL else 12, color=cc,
                       zorder=3, edgecolor="white", lw=0.4)
            if mm in COL or mm in ("Limma", "MSstats", "DEqMS"):
                ax.annotate(mm.replace("ProxLabToolkit", "PLT").replace("SAINTexpress", "SAINT"), (s.loc[mm, "median_calls"], s.loc[mm, col_p] * 100),
                            xytext=(3, 2), textcoords="offset points", fontsize=5, color=INK2)
        ax.set_xscale("log")
        ax.set_xlabel("Median calls per comparison", fontsize=5.8, color=INK2)
        ax.set_ylabel(lab, fontsize=5.8, color=INK2)
        ax.grid(True, color=GRIDC, lw=0.5)
        ax.set_axisbelow(True)
        clean(ax)
        ax.set_title(title, loc="left", fontsize=7, color=INK)

    for k, (c, lab) in enumerate((("auc_loc", "ROC AUC, localization"), ("auc_phys", "ROC AUC, known interactions"))):
        ax = fig.add_subplot(gs[1, k])
        data = [auc.loc[(auc.method == mm), c].dropna().values for mm in meths]
        bp = ax.boxplot(data, vert=False, widths=0.6, showfliers=False, patch_artist=True,
                        medianprops=dict(color=INK, lw=0.8), whiskerprops=dict(color=MUTED, lw=0.5),
                        capprops=dict(color=MUTED, lw=0.5))
        for patch, cc in zip(bp["boxes"], col):
            patch.set_facecolor(cc)
            patch.set_edgecolor("white")
        ax.axvline(0.5, color=MUTED, lw=0.5, ls="--")
        ax.set_yticks(range(1, len(meths) + 1))
        ax.set_yticklabels(meths if k == 0 else [""] * len(meths), fontsize=5.6)
        ax.invert_yaxis()
        ax.set_xlabel(lab, fontsize=5.8, color=INK2)
        clean(ax)
        ax.set_title(("d  Threshold-free accuracy per comparison" if k == 0 else ""), loc="left", fontsize=7,
                     color=INK)

    ax = fig.add_subplot(gs[1, 2])
    if len(rep):
        data = [rep.loc[rep.method == mm, "jaccard"].values for mm in meths]
        bp = ax.boxplot(data, vert=False, widths=0.6, showfliers=False, patch_artist=True,
                        medianprops=dict(color=INK, lw=0.8), whiskerprops=dict(color=MUTED, lw=0.5),
                        capprops=dict(color=MUTED, lw=0.5))
        for patch, cc in zip(bp["boxes"], col):
            patch.set_facecolor(cc)
            patch.set_edgecolor("white")
    ax.set_yticks(range(1, len(meths) + 1))
    ax.set_yticklabels([""] * len(meths))
    ax.invert_yaxis()
    ax.set_xlabel(f"Jaccard of top-{TOPN} preys, same bait\nin different projects", fontsize=5.8, color=INK2)
    clean(ax)
    ax.set_title("e  Cross-study reproducibility", loc="left", fontsize=7, color=INK)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/fig2_benchmark.{ext}", dpi=400, bbox_inches="tight")


if __name__ == "__main__":
    main()
