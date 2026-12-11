#!/usr/bin/env python3
"""How does the atlas relate to STRING v12 (functional associations)?

Gene-level bait-protein pairs from the atlas (Results/BaitInteractomes/integrated; QC-passing comparisons, PXD058982,
the bait itself and background carboxylases excluded): a pair is "called" if any comparison of the bait calls the
protein (adj. P <= 0.05, log2FC > 0.25), "tested" if the protein was quantified in any comparison of the bait but
never called. Pair score = maximum Fused_Score over the bait's comparisons.
STRING v12 human detailed links (both directions; channel scores 0-1000); gene symbols mapped via preferred name,
then unambiguous HGNC symbol / previous symbol / alias / UniProt gene name.
Channels: experiments and databases import BioGRID / IntAct, which contain proximity-labelling studies, so they are
partly circular with the atlas. Co-expression and genomic context (neighbourhood, fusion, co-occurrence) contain no
proximity data; text mining is co-mention.
 1  Support by channel: % of called vs tested pairs with channel score >= 400 (STRING medium confidence), odds ratio.
 2  Co-expression by Fused_Score bin (independent support rising with confidence?).
 3  Novelty: called pairs by STRING combined score (none / < 400 / 400-699 / >= 700), all calls and calls with
    Fused_Score >= 0.95; and the share known only through experiments/databases.
 4  Neighbourhood agreement: among proteins on the proximity map, % of STRING links (combined >= 700, and
    co-expression >= 400) joining two proteins of the same neighbourhood, vs 200 permutations of the labels.
Output: Results/BaitInteractomes/integrated/string_comparison/{pairs_with_string.tsv.gz,summary.txt,*.tsv},
        Results/BaitInteractomes/figures/ED_string_comparison.{pdf,png}
Usage: python3 string_comparison.py   |   python3 string_comparison.py plot   (redraw figure from saved tables)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
ST = f"{B}/Datasets/PublishedNetwork/STRING_v12"
OUT = f"{IN}/string_comparison"
FIG = f"{B}/Results/BaitInteractomes/figures"
DROP = "PXD058982"
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
CH = ["coexpression", "genomic_context", "textmining", "experimental", "database", "combined_score"]
CH_LABEL = {"coexpression": "Co-expression", "genomic_context": "Genomic context", "textmining": "Text mining",
            "experimental": "Experiments*", "database": "Databases*", "combined_score": "Combined*"}
ALIAS_SRC = {"Ensembl_HGNC", "Ensembl_HGNC_prev_symbol", "Ensembl_HGNC_alias_symbol", "UniProt_GN_Name"}
MED, HIGH = 400, 700
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
DARK, MID, LIGHT, GREY = "#184f95", "#5b8fd0", "#b3cbea", "#b4b2a9"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")


def atlas_pairs():
    comp = pd.read_csv(f"{IN}/comparisons.tsv", sep="\t")
    keep = set(comp.comparison_id[comp.dataset != DROP])
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit", "Fused_Score"])
    long = long[long.comparison_id.isin(keep) & (long.prey != long.bait_gene) & ~long.prey.isin(BACKGROUND)
                & (long.bait_gene != "_markers")]
    long["called"] = (long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)
    g = long.groupby(["bait_gene", "prey"]).agg(called=("called", "max"), fused=("Fused_Score", "max")).reset_index()
    return g


def string_map(genes):
    info = pd.read_csv(f"{ST}/9606.protein.info.v12.0.txt.gz", sep="\t", usecols=[0, 1])
    info.columns = ["sid", "name"]
    m = dict(zip(info.name, info.sid))
    al = pd.read_csv(f"{ST}/9606.protein.aliases.v12.0.txt.gz", sep="\t", names=["sid", "alias", "source"], skiprows=1)
    al = al[al.source.isin(ALIAS_SRC) & al.alias.isin(genes)].drop_duplicates(["sid", "alias"])
    uniq = al.groupby("alias").sid.nunique()
    al = al[al.alias.isin(uniq.index[uniq == 1])]
    for a, s in zip(al.alias, al.sid):
        m.setdefault(a, s)
    g2s = {g: m[g] for g in genes if g in m}
    return g2s


def string_links(sids):
    cols = ["protein1", "protein2", "neighborhood", "fusion", "cooccurence", "coexpression", "experimental",
            "database", "textmining", "combined_score"]
    parts = []
    for ch in pd.read_csv(f"{ST}/9606.protein.links.detailed.v12.0.txt.gz", sep=" ", usecols=cols, chunksize=2_000_000):
        ch = ch[ch.protein1.isin(sids) & ch.protein2.isin(sids) & (ch.protein1 < ch.protein2)]
        parts.append(ch)
    s = pd.concat(parts, ignore_index=True)
    s["genomic_context"] = s[["neighborhood", "fusion", "cooccurence"]].max(axis=1)
    return s


def main():
    os.makedirs(OUT, exist_ok=True)
    pairs = atlas_pairs()
    genes = set(pairs.bait_gene) | set(pairs.prey)
    g2s = string_map(genes)
    pairs["s1"], pairs["s2"] = pairs.bait_gene.map(g2s), pairs.prey.map(g2s)
    mapped = pairs.s1.notna() & pairs.s2.notna()
    print(f"pairs {len(pairs):,} (called {pairs.called.sum():,}); genes mapped to STRING {len(g2s):,}/{len(genes):,}; "
          f"pairs with both mapped {mapped.mean():.1%}", flush=True)
    links = string_links(set(g2s.values()))
    links["a"] = links[["protein1", "protein2"]].min(axis=1)
    links["b"] = links[["protein1", "protein2"]].max(axis=1)
    p = pairs[mapped].copy()
    p["a"] = p[["s1", "s2"]].min(axis=1)
    p["b"] = p[["s1", "s2"]].max(axis=1)
    p = p.merge(links[["a", "b"] + CH], on=["a", "b"], how="left")
    p[CH] = p[CH].fillna(0).astype(int)
    p.drop(columns=["s1", "s2", "a", "b"]).to_csv(f"{OUT}/pairs_with_string.tsv.gz", sep="\t", index=False)
    called, tested = p[p.called], p[~p.called]
    lines = [f"gene-level pairs with both genes in STRING: {len(p):,} (called {len(called):,}, tested-not-called {len(tested):,})"]

    # 1 support by channel
    r1 = []
    for c in CH:
        a, b = (called[c] >= MED).sum(), (tested[c] >= MED).sum()
        o, pv = fisher_exact([[a, len(called) - a], [b, len(tested) - b]])
        r1.append(dict(channel=c, called_pct=100 * a / len(called), tested_pct=100 * b / len(tested), odds_ratio=o, P=pv))
    r1 = pd.DataFrame(r1)
    r1.to_csv(f"{OUT}/support_by_channel.tsv", sep="\t", index=False)
    lines.append("\n1. % of pairs with channel score >= 400 (called vs tested-not-called):\n" + r1.round(3).to_string(index=False))

    # 2 co-expression by fused score
    called = called.assign(fs=pd.cut(called.fused, [0, 0.5, 0.8, 0.95, 1.0001], right=False,
                                     labels=["<0.5", "0.5–0.8", "0.8–0.95", "≥0.95"]))
    r2 = called.groupby("fs", observed=True).agg(n=("prey", "size"), coexpr_pct=("coexpression", lambda x: 100 * (x >= MED).mean()),
                                                 combined_pct=("combined_score", lambda x: 100 * (x >= MED).mean()))
    r2.loc["tested, not called"] = [len(tested), 100 * (tested.coexpression >= MED).mean(), 100 * (tested.combined_score >= MED).mean()]
    r2.to_csv(f"{OUT}/support_by_fused_score.tsv", sep="\t")
    lines.append("\n2. support by Fused_Score bin:\n" + r2.round(2).to_string())

    # 3 novelty
    def nov(x):
        cs = x.combined_score
        return pd.Series({"none": (cs == 0).mean(), "low (<400)": ((cs > 0) & (cs < MED)).mean(),
                          "medium (400–699)": ((cs >= MED) & (cs < HIGH)).mean(), "high (≥700)": (cs >= HIGH).mean()}) * 100
    r3 = pd.DataFrame({"all calls": nov(called), "Fused_Score ≥ 0.95": nov(called[called.fused >= 0.95])}).T
    only_circ = ((called.experimental >= MED) | (called.database >= MED)) & (called.coexpression < MED) & \
                (called.genomic_context < MED) & (called.textmining < MED)
    r3.to_csv(f"{OUT}/novelty.tsv", sep="\t")
    lines.append("\n3. novelty of called pairs (% by STRING combined score):\n" + r3.round(1).to_string())
    lines.append(f"   called pairs with combined >= 400 supported only by experiments/databases: {100 * only_circ.mean():.1f}%; "
                 f"called pairs below STRING medium confidence (< 400): {100 * (called.combined_score < MED).mean():.1f}% "
                 f"({(called.combined_score < MED).sum():,} pairs)")

    # 4 neighbourhood agreement
    pred = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t")
    comp_of = {g2s[g]: c for g, c in zip(pred.protein, pred.component) if g in g2s}
    rng = np.random.default_rng(1)
    r4 = []
    for lbl, sel in [("STRING combined ≥ 700", links.combined_score >= HIGH), ("co-expression ≥ 400", links.coexpression >= MED)]:
        l = links[sel & links.a.isin(comp_of) & links.b.isin(comp_of)]
        ca, cb = l.a.map(comp_of).values, l.b.map(comp_of).values
        obs = (ca == cb).mean()
        keys = np.array(list(comp_of))
        vals = np.array([comp_of[k] for k in keys])
        perm = []
        for _ in range(200):
            sh = dict(zip(keys, rng.permutation(vals)))
            perm.append((l.a.map(sh).values == l.b.map(sh).values).mean())
        r4.append(dict(links=lbl, n_links=len(l), same_neighbourhood_pct=100 * obs, permuted_pct=100 * np.mean(perm),
                       fold=obs / np.mean(perm)))
    r4 = pd.DataFrame(r4)
    r4.to_csv(f"{OUT}/neighbourhood_agreement.tsv", sep="\t", index=False)
    lines.append("\n4. STRING links within the same proximity-map neighbourhood:\n" + r4.round(2).to_string(index=False))
    txt = "\n".join(lines)
    open(f"{OUT}/summary.txt", "w").write(txt + "\n")
    print(txt)
    plot(r1, r2, r3, r4, len(called))


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.6, length=2, width=0.5)
    ax.grid(axis=grid, color=GRID, linewidth=0.4)
    ax.set_axisbelow(True)


def plot(r1, r2, r3, r4, n_called):
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.0), gridspec_kw=dict(wspace=0.45, hspace=0.75))
    axs = axs.ravel()
    # a
    ax = axs[0]
    x = np.arange(len(r1))
    ax.bar(x - 0.2, r1.called_pct, 0.38, color=DARK, label="called")
    ax.bar(x + 0.2, r1.tested_pct, 0.38, color=GREY, label="tested, not called")
    for xi, o, v in zip(x, r1.odds_ratio, r1.called_pct):
        ax.text(xi - 0.2, v + r1.called_pct.max() * 0.03, f"×{o:.1f}", ha="center", fontsize=4.8, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([CH_LABEL[c] for c in r1.channel], rotation=40, ha="right", fontsize=5.2)
    ax.set_ylabel("Pairs with STRING score ≥ 400 (%)", fontsize=5.8, color=INK2)
    ax.set_ylim(0, r1.called_pct.max() * 1.18 + 1)
    ax.legend(fontsize=4.8, frameon=False, loc="upper left")
    ax.set_title("a  Support by channel", **TL)
    style(ax)
    # b
    ax = axs[1]
    lab = list(r2.index)
    ax.bar(range(len(lab)), r2.coexpr_pct, 0.62, color=[DARK] * (len(lab) - 1) + [GREY])
    for i, v in enumerate(r2.coexpr_pct):
        ax.text(i, v + r2.coexpr_pct.max() * 0.02, f"{v:.1f}", ha="center", fontsize=4.8, color=INK2)
    ax.set_ylim(0, r2.coexpr_pct.max() * 1.15)
    ax.set_xticks(range(len(lab)))
    ax.set_xticklabels([l.replace("tested, not called", "not\ncalled") for l in lab], fontsize=5, rotation=30, ha="right")
    ax.set_xlabel("Fused score", fontsize=5.8, color=INK2)
    ax.set_ylabel("Co-expression ≥ 400 (%)", fontsize=5.8, color=INK2)
    ax.set_title("b  Independent support", **TL)
    style(ax)
    # c
    ax = axs[2]
    cols = [LIGHT, "#d6d4cc", MID, DARK][::-1]
    order = ["high (≥700)", "medium (400–699)", "low (<400)", "none"]
    y = np.arange(len(r3))[::-1]
    left = np.zeros(len(r3))
    for c, colr in zip(order, [DARK, MID, "#d6d4cc", "#f1efe9"]):
        ax.barh(y, r3[c], 0.6, left=left, color=colr, edgecolor="white", lw=0.5, label=c)
        for yi, l0, v in zip(y, left, r3[c]):
            if v > 9:
                ax.text(l0 + v / 2, yi, f"{v:.0f}%", ha="center", va="center", fontsize=4.8,
                        color="white" if colr in (DARK, MID) else INK)
        left += r3[c].values
    ax.set_yticks(y)
    ax.set_yticklabels(["All calls", "Fused score\n≥ 0.95"], fontsize=5.4)
    ax.set_xlim(0, 100)
    ax.set_xlabel(f"Called pairs (%; n = {n_called:,})", fontsize=5.8, color=INK2)
    ax.legend(fontsize=4.8, frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), title="STRING combined score",
              title_fontsize=5, handlelength=1, columnspacing=0.8)
    ax.set_title("c  Novelty", **TL, pad=26)
    style(ax, "x")
    # d
    ax = axs[3]
    x = np.arange(len(r4))
    ax.bar(x - 0.19, r4.same_neighbourhood_pct, 0.36, color=DARK, label="observed")
    ax.bar(x + 0.19, r4.permuted_pct, 0.36, color=GREY, label="permuted")
    for xi, f in zip(x, r4.fold):
        ax.text(xi, r4.same_neighbourhood_pct.max() * 1.05, f"×{f:.1f}", ha="center", fontsize=5.4, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(["STRING combined\n≥ 700", "Co-expression\n≥ 400"], fontsize=5.4)
    ax.set_ylabel("Links within one neighbourhood (%)", fontsize=5.8, color=INK2)
    ax.set_ylim(0, r4.same_neighbourhood_pct.max() * 1.3)
    ax.legend(fontsize=4.8, frameon=False, loc="upper left", ncol=2)
    ax.set_title("d  Map agrees", **TL)
    style(ax)
    fig.text(0.01, 0.0, "* experiments and databases import BioGRID / IntAct, which include proximity-labelling studies "
             "(partly circular); co-expression and genomic context contain no proximity data.", fontsize=4.8, color=MUTED)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/ED_string_comparison.{ext}", dpi=300, bbox_inches="tight")
    print(f"{FIG}/ED_string_comparison.pdf/.png")


def replot():
    r = lambda f, **k: pd.read_csv(f"{OUT}/{f}", sep="\t", **k)
    n = int(r("support_by_fused_score.tsv", index_col=0).drop("tested, not called").n.sum())
    plot(r("support_by_channel.tsv"), r("support_by_fused_score.tsv", index_col=0), r("novelty.tsv", index_col=0),
         r("neighbourhood_agreement.tsv"), n)


if __name__ == "__main__":
    import sys
    replot() if sys.argv[1:] == ["plot"] else main()
