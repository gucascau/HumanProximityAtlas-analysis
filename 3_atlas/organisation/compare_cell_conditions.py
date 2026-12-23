#!/usr/bin/env python3
"""Same bait gene in different cell lines or conditions: how similar are its binding proteins?

1. Context of every QC-passing comparison (tables/bait_binding_summary.tsv):
   cell_line  from (priority) the SDRF 'characteristics[cell line / cell type]' of the bait runs,
              cell-line names in the bait run names, or the project title/description/protocol
              (Datasets/Annotations/project_text, only when exactly one human cell line is named);
              cell_line_source records which. cell_line_group merges close derivatives (HEK293 /
              HEK293T / Flp-In T-REx 293 -> HEK293).
   condition  bait-condition label minus bait gene, enzyme/tag words and replicate markers.
2. Every pair of QC-passing comparisons of the same bait gene, classified as
   same study (different condition) | different study, same cell line | different study, different
   cell line | different study, cell line unknown. Per pair (as compare_technologies.py): overlap of
   binding proteins among proteins tested in both (Fisher odds ratio, P), Jaccard, Spearman rho of
   logFC, localization chi-square. Categories compared with Kruskal-Wallis and pairwise Mann-Whitney
   (pairs share comparisons, so P values are descriptive).
Output: Results/BaitInteractomes/integrated/cell_condition_comparison/
Usage: python3 compare_cell_conditions.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import glob
import itertools
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import fisher_exact, kruskal, mannwhitneyu, spearmanr  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metadata_curation  # noqa: E402  (3_atlas/assembly)
from compare_technologies import (ADJ_P, BACKGROUND, LOGFC, OTHER, SLOTS, calls,  # noqa: E402
                                  composition_tests, style)

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/cell_condition_comparison"
TEXT = f"{B}/Datasets/Annotations/project_text"
INK, INK2 = "#2b2a27", "#52514e"

# human cell lines: (regex, name, group)
CELL_LINES = [
    (r"flp[- ]?in[- ]?t[- ]?rex[- ]?293|t[- ]?rex[- ]?293", "Flp-In T-REx 293", "HEK293"),
    (r"hek[- ]?293[- ]?t|(?<![a-z0-9])293[- ]?t(?![a-z0-9])", "HEK293T", "HEK293"),
    (r"hek[- ]?293|(?<![a-z0-9])293(?![0-9])", "HEK293", "HEK293"),
    (r"hela", "HeLa", "HeLa"), (r"u[- ]?2[- ]?os", "U2OS", "U2OS"), (r"hct[- ]?116", "HCT116", "HCT116"),
    (r"mcf[- ]?10a", "MCF10A", "MCF10A"), (r"mcf[- ]?7", "MCF7", "MCF7"), (r"a549", "A549", "A549"),
    (r"sh[- ]?sy5y", "SH-SY5Y", "SH-SY5Y"), (r"jurkat", "Jurkat", "Jurkat"), (r"k[- ]?562", "K562", "K562"),
    (r"rpe[- ]?1|hTERT[- ]?RPE", "RPE1", "RPE1"), (r"hacat", "HaCaT", "HaCaT"), (r"scc[- ]?13", "SCC13", "SCC13"),
    (r"islk", "iSLK", "iSLK"), (r"hepg2", "HepG2", "HepG2"), (r"huh[- ]?7", "Huh7", "Huh7"),
    (r"caco[- ]?2", "Caco-2", "Caco-2"), (r"mda[- ]?mb[- ]?231", "MDA-MB-231", "MDA-MB-231"),
    (r"hap[- ]?1(?![0-9])", "HAP1", "HAP1"), (r"u[- ]?87", "U87", "U87"), (r"h1299", "H1299", "H1299"),
    (r"ht[- ]?1080", "HT1080", "HT1080"), (r"thp[- ]?1", "THP-1", "THP-1"), (r"ipsc|induced pluripotent", "iPSC-derived", "iPSC-derived"),
    (r"(?<![a-z])bj(?![a-z0-9])|imr[- ]?90", "fibroblast (BJ/IMR90)", "fibroblast"), (r"huvec", "HUVEC", "HUVEC"),
    (r"lncap", "LNCaP", "LNCaP"), (r"(?<![a-z])pc[- ]?3(?![0-9])", "PC3", "PC3"), (r"a375", "A375", "A375"),
    (r"sk[- ]?n[- ]?sh", "SK-N-SH", "SK-N-SH"), (r"calu[- ]?3", "Calu-3", "Calu-3"), (r"ishikawa", "Ishikawa", "Ishikawa"),
    (r"dld[- ]?1", "DLD-1", "DLD-1"), (r"ht[- ]?29", "HT-29", "HT-29"), (r"sw[- ]?480", "SW480", "SW480"),
    (r"rd(?![a-z0-9])|rh30|rh4(?![0-9])", "rhabdomyosarcoma (RD/RH30/RH4)", "rhabdomyosarcoma"),
]
GROUP = {name: grp for _, name, grp in CELL_LINES}
ENZ_WORDS = re.compile(r"(?i)^(bioid2?|bira\*?|birfl|birafl|flagbira|bira_?flag|flag|ha|myc|v5|gfp|egfp|turbo(id)?|"
                       r"miniturbo|mt|tid|mtf|fmt|apex2?|airid|ultraid|microid|biotin|bio|nt|ct|n|c|rep\d*|br\d*|r\d|"
                       r"p\d{3}|\d+|s\d+|group|sample|dda|6600b?|tof\d*|ip)$")


def find_lines(text):
    t = text.lower()
    hits = []
    for rx, name, _ in CELL_LINES:
        if re.search(rx, t, re.I):
            if name == "HEK293" and any(h in ("HEK293T", "Flp-In T-REx 293") for h in hits):
                continue
            hits.append(name)
    return hits


def norm(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).lower()).strip("_")


def sdrf_lines(pxd):
    """run (normalised file stem) -> cell line from the project's SDRF files."""
    out = {}
    for f in glob.glob(f"{B}/Results/PLStream/{pxd}/metadata/*sdrf*.tsv"):
        try:
            d = pd.read_csv(f, sep="\t", dtype=str)
        except Exception:
            continue
        fc = [c for c in d.columns if "data file" in c.lower()]
        cc = [c for c in d.columns if re.search(r"cell line|cell type", c, re.I)]
        if not fc or not cc:
            continue
        for _, r in d.iterrows():
            v = " ".join(str(r[c]) for c in cc if str(r[c]).lower() not in ("nan", "not available", "not applicable"))
            if v.strip():
                out[norm(os.path.splitext(os.path.basename(str(r[fc[0]])))[0])] = v
    return out


def project_text(pxd):
    f = f"{TEXT}/{pxd}.json"
    if not os.path.exists(f):
        return ""
    d = json.load(open(f))
    return " ".join(str(d.get(k, "")) for k in ("title", "description", "protocol"))


def condition(label, gene):
    toks = [t for t in re.split(r"[_\W]+", label) if t]
    keep = [t for t in toks if t.upper() != gene.upper() and not ENZ_WORDS.match(t)]
    return "_".join(keep) or "baseline"


def contexts(summ):
    rows, sdrf_cache = [], {}
    for r in summ.itertuples():
        runs = r.bait_samples.split(",")
        line, src = "", ""
        if r.PXD_ID not in sdrf_cache:
            sdrf_cache[r.PXD_ID] = sdrf_lines(r.PXD_ID)
        vals = {sdrf_cache[r.PXD_ID].get(norm(x)) for x in runs} - {None}
        hits = sorted({h for v in vals for h in find_lines(v)})
        if len(hits) == 1:
            line, src = hits[0], "SDRF"
        if not line:
            hits = sorted({h for x in runs for h in find_lines(x)})
            if len(hits) == 1:
                line, src = hits[0], "run name"
        if not line:
            hits = find_lines(project_text(r.PXD_ID))
            if len(set(GROUP[h] for h in hits)) == 1:
                line, src = hits[0], "project text"
            elif hits:
                src = "project text: several (" + ", ".join(hits[:4]) + ")"
        # 2026-12-23: the authors' curated project cell lines (metadata_curation.py) take precedence. One curated
        # line -> every comparison of the project; several -> keep the inferred line if it is one of them, else unknown.
        cur = metadata_curation.cell_lines(r.PXD_ID)
        grp = GROUP.get(line, "unknown")
        if len(cur) == 1:
            line, src, grp = cur[0], metadata_curation.SOURCE, metadata_curation.cell_group(cur[0])
        elif cur:
            cg = {metadata_curation.cell_group(c) for c in cur}
            if line and GROUP.get(line) in cg:
                src = f"{src}; consistent with curated ({';'.join(cur)})"
            else:
                line, src, grp = "", f"curated: several ({';'.join(cur)}), comparison not resolved", "unknown"
        rows.append(dict(comparison_id=r.comparison_id, bait_gene=r.bait_gene, PXD_ID=r.PXD_ID,
                         technology=r.technology, bait_condition=r.bait_condition,
                         condition=condition(r.bait_condition, r.bait_gene), cell_line=line or "unknown",
                         cell_line_group=grp if line else "unknown", cell_line_source=src or "none"))
    return pd.DataFrame(rows)


def pair_category(a, b):
    if a.PXD_ID == b.PXD_ID:
        return "same study,\ndifferent condition"
    if "unknown" in (a.cell_line_group, b.cell_line_group):
        return "different study,\ncell line unknown"
    return "different study,\nsame cell line" if a.cell_line_group == b.cell_line_group else "different study,\ndifferent cell line"


def main():
    os.makedirs(OUT, exist_ok=True)
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    ctx = contexts(summ)
    ctx.to_csv(f"{OUT}/comparison_context.tsv", sep="\t", index=False)

    multi = ctx.groupby("bait_gene").comparison_id.nunique()
    genes = multi[multi >= 2].index
    sub = ctx[ctx.bait_gene.isin(genes)].set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit", "Fused_Score"])
    long = long[long.comparison_id.isin(sub.index)]
    cache = {cid: calls(long, cid, sub.loc[cid, "bait_gene"]) for cid in sub.index}

    rows = []
    for g in genes:
        ids = sorted(sub.index[sub.bait_gene == g])
        for ia, ib in itertools.combinations(ids, 2):
            a, b = sub.loc[ia], sub.loc[ib]
            (da, a_all), (db, b_all) = cache[ia], cache[ib]
            U = da.index.intersection(db.index)
            x, y = a_all & set(U), b_all & set(U)
            orr, p = fisher_exact([[len(x & y), len(x - y)], [len(y - x), len(U) - len(x | y)]], alternative="greater")
            rho = spearmanr(da.loc[U, "max_logFC"], db.loc[U, "max_logFC"])[0] if len(U) > 10 else np.nan
            chi, _ = composition_tests(g, "A", "B", a_all, b_all, ann.location_class, "localization") \
                if a_all and b_all else (np.nan, None)
            rows.append(dict(bait_gene=g, category=pair_category(a, b).replace("\n", " "),
                             comparison_A=ia, PXD_A=a.PXD_ID, cell_line_A=a.cell_line, condition_A=a.condition,
                             technology_A=a.technology, n_binding_A=len(a_all),
                             comparison_B=ib, PXD_B=b.PXD_ID, cell_line_B=b.cell_line, condition_B=b.condition,
                             technology_B=b.technology, n_binding_B=len(b_all),
                             same_technology=a.technology == b.technology, tested_both=len(U),
                             shared=len(x & y), jaccard=len(x & y) / max(len(x | y), 1), overlap_odds_ratio=orr,
                             overlap_P=p, logFC_spearman=rho, localization_chi2_P=chi))
    pairs = pd.DataFrame(rows)
    pairs.to_csv(f"{OUT}/same_bait_pairs.tsv", sep="\t", index=False)

    cats = ["same study, different condition", "different study, same cell line",
            "different study, different cell line", "different study, cell line unknown"]
    stats = []
    for m in ("jaccard", "logFC_spearman"):
        groups = [pairs.loc[pairs.category == c, m].dropna() for c in cats]
        kw = kruskal(*[x for x in groups if len(x) > 1]).pvalue
        for c, x in zip(cats, groups):
            stats.append(dict(metric=m, category=c, n_pairs=len(x), n_genes=pairs.loc[pairs.category == c, "bait_gene"].nunique(),
                              median=x.median(), kruskal_P_all=kw))
        for c1, c2 in itertools.combinations(cats[:3], 2):
            x1, x2 = pairs.loc[pairs.category == c1, m].dropna(), pairs.loc[pairs.category == c2, m].dropna()
            if len(x1) > 1 and len(x2) > 1:
                stats.append(dict(metric=m, category=f"{c1}  vs  {c2}", n_pairs=f"{len(x1)} vs {len(x2)}",
                                  mannwhitney_P=mannwhitneyu(x1, x2).pvalue))
    st = pd.DataFrame(stats)
    st.to_csv(f"{OUT}/category_tests.tsv", sep="\t", index=False)
    plot(pairs, cats)

    print("cell_line_source:", ctx.cell_line_source.str.split(":").str[0].value_counts().to_dict())
    print("cell_line_group (comparisons):", ctx.cell_line_group.value_counts().head(15).to_dict())
    print(f"genes with >= 2 comparisons: {len(genes)}; pairs: {len(pairs)}")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(st.round(4).to_string(index=False))


def plot(pairs, cats):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.2))
    rng = np.random.default_rng(1)
    for ax, (m, lab) in zip(axes, (("jaccard", "Jaccard overlap of binding proteins"),
                                   ("logFC_spearman", "Spearman rho of logFC (proteins tested in both)"))):
        for i, c in enumerate(cats):
            x = pairs.loc[pairs.category == c, m].dropna()
            same_t = pairs.loc[x.index, "same_technology"]
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(x)), x, s=12, c=np.where(same_t, SLOTS[0], SLOTS[1]),
                       linewidths=0.3, edgecolors="white", zorder=2)
            if len(x):
                ax.hlines(x.median(), i - 0.3, i + 0.3, color=INK, lw=2, zorder=3)
                ax.text(i, ax.get_ylim()[1] if False else x.max(), f"  n={len(x)}\n  {pairs.loc[x.index, 'bait_gene'].nunique()} genes",
                        fontsize=7, color=INK2, va="bottom", ha="center")
        ax.set_xticks(range(len(cats)))
        ax.set_xticklabels([c.replace(", ", ",\n") for c in cats], fontsize=8, color=INK2)
        ax.set_ylabel(lab, color=INK2)
        style(ax)
    handles = [plt.Line2D([], [], marker="o", ls="", color=SLOTS[0], label="same technology"),
               plt.Line2D([], [], marker="o", ls="", color=SLOTS[1], label="different technology"),
               plt.Line2D([], [], color=INK, lw=2, label="median")]
    axes[1].legend(handles=handles, fontsize=7, frameon=False, loc="upper right")
    fig.suptitle("Same bait gene, different comparisons: agreement of binding proteins by context "
                 f"(binding = adj. P <= {ADJ_P}, logFC > {LOGFC})", x=0.01, ha="left", fontsize=12, color=INK)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/same_bait_agreement_by_context.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
