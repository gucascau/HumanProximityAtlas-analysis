#!/usr/bin/env python3
"""Project a new proximity-labelling experiment into the Human Proximity Atlas.

Accepts ANY results table: ProxLabToolkit output is read with no options; SAINTexpress, limma, MSstats and other tables
are recognised by their column names, or columns are given explicitly. Input tiers:
  genes only (a called list)          -> placement, neighbourhood enrichment (atlas background, warned), nearest baits
  + a score column (logFC, SAINT ...) -> + candidate ranking with atlas context
  + all tested proteins (+ adj. P)    -> + enrichment against the experiment's own background, own call threshold

Outputs (one folder):
  qc.tsv                       input and mapping counts, background used, warnings
  input_standardised.tsv       the table as read: gene, score, adjP, called, mapped, neighbourhood
  neighbourhood_enrichment.tsv calls vs background by atlas neighbourhood (Fisher's exact test, BH)
  bait_placement.tsv           NNLS of the call profile on the atlas protein weights -> neighbourhood shares
  nearest_baits.tsv            atlas baits by partner overlap (Otsuka-Ochiai) and by neighbourhood-weight cosine
  candidate_ranking.tsv        calls ranked by score (A), rarity in the atlas (B), score + atlas context (C)
  network_edges.tsv            atlas co-binding (cosine of binding profiles) between top calls
Methods are those of wt1_query.py / wt1_atlas_ranking.py (Fig. 6), generalised.

The atlas map is a bundle folder (AtlasMap.save / AtlasMap.load); build_map() refits it, optionally without some
projects (hold-out benchmark), with components matched to the published neighbourhoods.

Usage:
  python3 atlas_query.py RESULTS.tsv --out DIR [--map MAPDIR] [--bait GENE] [--gene COL --score COL --p COL
         --called COL --score-kind logfc|other --fdr 0.05 --min-score 0.25 --comparison ID]
  python3 atlas_query.py --build-map MAPDIR [--drop PXD,...]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
DEFAULT_MAP = f"{IN}/atlas_query/map_full"
NO_PRED = "No prediction (low specificity)"
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}   # endogenously biotinylated carboxylases
EPS = 0.01          # pseudocount, neighbourhood ratio of the atlas score
MIN_MAPPED = 20     # warn below this many mapped calls (hold-out benchmark: placement 74% at 20 calls, 70% at 10)
EDGE = 0.5          # co-binding cosine for network edges
NET_TOP = 60        # network on the top calls by score

# ------------------------------------------------------------------------------------------------ reading any table
# (format, gene columns, score column, score kind, p column, default call rule)
FORMATS = [
    ("ProxLabToolkit", ["prey", "Protein", "Gene"], "max_logFC", "logfc", "FinaladjP_FisherCorrected", "toolkit"),
    ("SAINTexpress", ["PreyGene", "Prey"], "AvgP", "other", "BFDR", "p"),
    ("limma", ["gene", "Gene", "genes", "ID", "Protein"], "logFC", "logfc", "adj.P.Val", "p_lfc"),
    ("MSstats", ["Protein", "gene"], "log2FC", "logfc", "adj.pvalue", "p_lfc"),
    ("proDA", ["name", "gene", "Protein"], "diff", "logfc", "adj_pval", "p_lfc"),
]
GENE_FALLBACK = ["gene", "Gene", "gene_symbol", "Gene names", "Gene.names", "GeneName", "symbol", "Symbol", "prey",
                 "Prey", "PreyGene", "protein", "Protein", "Protein IDs", "Majority protein IDs", "Accession", "uniprot"]
ACC_RX = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")


def _first_id(x):
    """'sp|P12345|GENE_HUMAN;Q...' / 'A;B' / 'P12345-2' -> first identifier."""
    if not isinstance(x, str):
        return None
    x = re.split(r"[;,\s]", x.strip())[0]
    if "|" in x:
        parts = x.split("|")
        x = parts[1] if len(parts) > 1 else parts[0]
    return x or None


def accession_map():
    f = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t", dtype=str, usecols=["gene", "uniprot"])
    f = f.dropna()
    f["acc"] = f.uniprot.str.split(r"[;, ]")
    f = f.explode("acc")
    f = f[f.acc.str.len() > 0]
    return dict(zip(f.acc, f.gene))


def read_table(path_or_df, gene=None, score=None, p=None, called=None, score_kind=None, fdr=0.05, min_score=None,
               comparison=None, bait=None, min_methods=3):
    """Read any results table -> (standardised DataFrame [gene, score, adjP, called], info dict)."""
    d = path_or_df if isinstance(path_or_df, pd.DataFrame) else pd.read_csv(
        path_or_df, sep=None, engine="python")
    info = dict(format="custom")
    if comparison is not None:
        col = next(c for c in ("comparison_id", "comparison", "Bait", "contrast", "Label") if c in d.columns)
        d = d[d[col] == comparison]
    rule = None
    if not any([gene, score, p, called]):
        for name, gcols, sc, kind, pc, r in FORMATS:
            if sc in d.columns and pc in d.columns:
                info["format"], score, score_kind, p, rule = name, sc, kind, pc, r
                gene = next((g for g in gcols if g in d.columns), None)
                break
        if info["format"] == "SAINTexpress" and "Bait" in d.columns and d.Bait.nunique() > 1:
            raise SystemExit(f"SAINTexpress table holds {d.Bait.nunique()} baits; pick one with --comparison")
    gene = gene or next((g for g in GENE_FALLBACK if g in d.columns), d.columns[0])
    if score_kind is None:
        score_kind = "logfc" if score and re.search(r"(?i)log|fc|diff", score) else "other"
    out = pd.DataFrame({"input_id": d[gene].astype(str).values})
    out["score"] = pd.to_numeric(d[score], errors="coerce").values if score else np.nan
    out["adjP"] = pd.to_numeric(d[p], errors="coerce").values if p else np.nan
    if called:
        out["called"] = d[called].astype(str).str.lower().isin(["true", "1", "yes", "y", "+"]).values
        info["call_rule"] = f"column {called}"
    elif rule == "toolkit":
        nm = d["n_methods_hit"].values if "n_methods_hit" in d.columns else np.full(len(d), min_methods)
        out["called"] = (out.adjP <= fdr) & (out.score > (0.25 if min_score is None else min_score)) & (nm >= min_methods)
        info["call_rule"] = f"adj. P <= {fdr}, log2FC > {0.25 if min_score is None else min_score}, >= {min_methods} tests"
    elif p:
        ms = (0.25 if score_kind == "logfc" else None) if min_score is None else min_score
        out["called"] = (out.adjP <= fdr) & ((out.score > ms) if (score and ms is not None) else True)
        info["call_rule"] = f"{p} <= {fdr}" + (f", {score} > {ms}" if score and ms is not None else "")
    elif score and min_score is not None:
        out["called"] = out.score > min_score
        info["call_rule"] = f"{score} > {min_score}"
    else:
        out["called"] = True                       # a list of called genes
        info["call_rule"] = "all rows are calls"
    # identifiers -> gene symbols
    ids = out.input_id.map(_first_id)
    amap = accession_map()
    # the column is read as UniProt accessions only if most identifiers look like one (some symbols do, e.g. H2BC13)
    is_acc = ids.fillna("").map(lambda x: bool(ACC_RX.match(x)))
    info["identifiers"] = "UniProt accession" if is_acc.mean() > 0.5 else "gene symbol"
    if is_acc.mean() > 0.5:
        acc = ids.str.replace(r"-\d+$", "", regex=True)
        g = acc.map(amap)
        info["accessions_unmapped"] = int((g.isna() & acc.notna()).sum())
        out["gene"] = g.fillna(acc)            # accessions the atlas does not know: kept, not on the map
    else:
        out["gene"] = ids
    out = out.dropna(subset=["gene"])
    out = out[~out.gene.isin(BACKGROUND | ({bait} if bait else set()))]
    # one row per gene: keep the best (called first, then highest score)
    out = out.sort_values(["called", "score"], ascending=[False, False]).drop_duplicates("gene")
    info.update(gene_col=gene, score_col=score, score_kind=score_kind, p_col=p)
    info["has_background"] = bool((~out.called).any())
    return out.reset_index(drop=True), info


# ------------------------------------------------------------------------------------------------ the atlas map
class AtlasMap:
    """W: protein x K weights; H: K x bait weights; comps: component table (neighbourhood, compartment);
    binding: protein x bait profile matrix used for the map; partners: bait -> set of called proteins;
    proteins: per-protein n_bait_calls, n_bait_quantified."""

    def __init__(self, W, H, comps, binding, partners, proteins):
        self.W, self.H, self.comps, self.binding, self.partners, self.proteins = W, H, comps, binding, partners, proteins
        share = W.div(W.sum(axis=1).replace(0, 1), axis=0)
        self.share = share
        self.assign = share.values.argmax(axis=1)
        self.nb = pd.Series(comps.neighbourhood.values[self.assign], index=W.index)
        self.comp_of = pd.Series(comps.compartment.values[self.assign], index=W.index)

    def save(self, d):
        os.makedirs(d, exist_ok=True)
        self.W.to_csv(f"{d}/protein_weights.tsv.gz", sep="\t")
        self.H.to_csv(f"{d}/bait_weights.tsv", sep="\t")
        self.comps.to_csv(f"{d}/components.tsv", sep="\t")
        self.binding.to_csv(f"{d}/binding_matrix.tsv.gz", sep="\t")
        pd.DataFrame([(b, p) for b, s in self.partners.items() for p in sorted(s)], columns=["bait_gene", "protein"]
                     ).to_csv(f"{d}/bait_partners.tsv.gz", sep="\t", index=False)
        self.proteins.to_csv(f"{d}/protein_counts.tsv.gz", sep="\t")

    @classmethod
    def load(cls, d):
        W = pd.read_csv(f"{d}/protein_weights.tsv.gz", sep="\t", index_col=0)
        H = pd.read_csv(f"{d}/bait_weights.tsv", sep="\t", index_col=0)
        comps = pd.read_csv(f"{d}/components.tsv", sep="\t", index_col=0)
        binding = pd.read_csv(f"{d}/binding_matrix.tsv.gz", sep="\t", index_col=0)
        bp = pd.read_csv(f"{d}/bait_partners.tsv.gz", sep="\t")
        partners = bp.groupby("bait_gene").protein.apply(set).to_dict()
        proteins = pd.read_csv(f"{d}/protein_counts.tsv.gz", sep="\t", index_col=0)
        return cls(W, H, comps, binding, partners, proteins)


def load_inputs():
    """Atlas comparisons (QC set, PXD058982 dropped) and their results, loaded once; pass to build_map(inputs=...)."""
    sys.path.insert(0, HERE)
    import proximity_map as pm
    summ = pd.read_csv(f"{pm.IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(pm.DROP)]
    L = pd.read_csv(f"{pm.IN}/long_results.tsv.gz", sep="\t",
                    usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    L = L[L.comparison_id.isin(summ.comparison_id) & (L.prey != L.bait_gene) & ~L.prey.isin(pm.BACKGROUND)]
    L = L.merge(summ[["comparison_id", "PXD_ID"]], on="comparison_id")
    L["hit"] = (L.FinaladjP_FisherCorrected <= 0.05) & (L.max_logFC > 0.25) & (L.n_methods_hit >= pm.MIN_METHODS)
    return L


def build_map(drop=(), drop_comparisons=(), seed=None, match_published=True, inputs=None):
    """Refit the proximity map exactly as proximity_map.py (binding = toolkit call, log2FC / comparison 95th
    percentile clipped to 1, max per bait gene, proteins bound by >= 2 bait genes, rows scaled to max 1, NMF k = 20),
    without projects in `drop` / comparisons in `drop_comparisons`; components matched one-to-one (Hungarian on the
    correlation of protein weights) to the published map, whose names they take. With nothing dropped this
    reproduces the published map exactly."""
    sys.path.insert(0, HERE)
    import proximity_map as pm
    L = load_inputs() if inputs is None else inputs
    L = L[~L.PXD_ID.isin(set(drop)) & ~L.comparison_id.isin(set(drop_comparisons))]
    b = L[L.hit].copy()
    q95 = b.groupby("comparison_id").max_logFC.quantile(0.95)
    b["s"] = (b.max_logFC / b.comparison_id.map(q95)).clip(0, 1)
    m = b.groupby(["prey", "bait_gene"]).s.max().unstack(fill_value=0.0)
    m = m[(m > 0).sum(axis=1) >= pm.MIN_BAITS]
    m = m.loc[:, m.sum() > 0]
    m = m.div(m.max(axis=1), axis=0)
    K = pm.K_DEFAULT
    W, H, share, assign, score = pm.fit(m, K, **({} if seed is None else dict(seed=seed)))
    pub_c = pd.read_csv(f"{pm.OUT}/nmf_components.tsv", sep="\t").set_index("component")
    order = list(range(K))
    match_r = [np.nan] * K
    if match_published:
        pub_w = pd.read_csv(f"{pm.OUT}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
        common = [i for i, p in enumerate(m.index) if p in pub_w.index]
        corr = np.corrcoef(W[common].T, pub_w.loc[m.index[common]].values.T)[:K, K:]
        r, c = linear_sum_assignment(-corr)
        order = [int(c[list(r).index(k)]) for k in range(K)]           # refit component k -> published index
        match_r = [corr[k, order[k]] for k in range(K)]
    comps = pd.DataFrame(dict(published_component=[o + 1 for o in order],
                              neighbourhood=[pub_c.loc[o + 1, "neighbourhood"] for o in order],
                              compartment=[pub_c.loc[o + 1, "compartment"] for o in order], match_r=match_r),
                         index=pd.Index([f"H{k + 1}" for k in range(K)], name="component"))
    hit = L[L.hit]
    partners = hit.groupby("bait_gene").prey.apply(set).to_dict()
    proteins = pd.DataFrame(dict(n_bait_calls=hit.groupby("prey").bait_gene.nunique(),
                                 n_bait_quantified=L.groupby("prey").bait_gene.nunique())).fillna(0).astype(int)
    proteins.index.name = "protein"
    return AtlasMap(pd.DataFrame(W, index=m.index, columns=comps.index),
                    pd.DataFrame(H, index=comps.index, columns=m.columns), comps, m, partners, proteins)


# ------------------------------------------------------------------------------------------------ the query
def _pct(x):
    """percentile rank in (0, 1]; 1 = best (highest)"""
    r = pd.Series(np.asarray(x, float)).rank(ascending=False, method="average")
    return ((len(r) - r + 1) / len(r)).values


def _atlas_scores(S, is_call):
    """Leave-one-out neighbourhood profile of the calls and atlas score of every protein (rows of S sum to one)."""
    c = is_call.astype(float)[:, None]
    sc, nc = (S * c).sum(axis=0), c.sum()
    st, nt = S.sum(axis=0), len(S)
    mc = (sc - S * c) / np.maximum(1, nc - c)
    mt = (st - S) / (nt - 1)
    out = (np.maximum(np.log2((mc + EPS) / (mt + EPS)), 0) * S).sum(axis=1)
    full = np.maximum(np.log2((sc / nc + EPS) / (st / nt + EPS)), 0)
    return out, full


def query(t, amap, info=None, exclude_baits=(), network=True):
    """t: standardised table from read_table. Returns dict of DataFrames."""
    info = dict(info or {})
    res = {}
    t = t.copy()
    t["mapped"] = t.gene.isin(amap.W.index)
    t["neighbourhood"] = t.gene.map(amap.nb)
    t["compartment"] = t.gene.map(amap.comp_of)
    calls = t[t.called]
    warn = []

    # background: the experiment's tested proteins if given, else every protein on the map
    if info.get("has_background", (~t.called).any()):
        bg = t[t.mapped].copy()
        bg_mode = "tested proteins in the experiment"
    else:
        bg = pd.DataFrame(dict(gene=amap.W.index, called=amap.W.index.isin(calls.gene)))
        bg["score"] = bg.gene.map(calls.set_index("gene").score)
        bg["neighbourhood"], bg["compartment"] = bg.gene.map(amap.nb), bg.gene.map(amap.comp_of)
        bg_mode = "all atlas map proteins (no tested background given)"
        warn.append("no non-called rows: enrichment uses the atlas map as background (biased towards abundant, "
                    "commonly detected proteins); supply all tested proteins for a proper background")
    bge = bg[bg.compartment.notna() & ~bg.compartment.fillna("").str.startswith("No prediction")]
    n_map = int(calls.mapped.sum())
    if n_map < MIN_MAPPED:
        warn.append(f"only {n_map} calls are on the atlas map (< {MIN_MAPPED}); placement and nearest baits unreliable")

    # 1 neighbourhood enrichment
    rows = []
    nc, nn = int(bge.called.sum()), int((~bge.called).sum())
    for nbh, g in bge.groupby("neighbourhood"):
        a11, a12 = int(g.called.sum()), int((~g.called).sum())
        orr, p = fisher_exact([[a11, a12], [nc - a11, nn - a12]])
        rows.append(dict(neighbourhood=nbh, compartment=g.compartment.iloc[0], called=a11, tested=a11 + a12,
                         frac_called=a11 / max(1, nc), frac_tested=(a11 + a12) / len(bge), odds_ratio=orr, P=p))
    enr = pd.DataFrame(rows)
    if len(enr):
        enr["FDR"] = multipletests(enr.P, method="fdr_bh")[1]
        enr["fold"] = enr.frac_called / enr.frac_tested
        enr = enr.sort_values("fold", ascending=False)
    res["neighbourhood_enrichment"] = enr

    # 2 placement: NNLS of the call profile on the protein weights
    cm = calls[calls.mapped].set_index("gene")
    if info.get("score_kind") == "logfc" and cm.score.notna().all() and len(cm):
        s = (cm.score / cm.score.quantile(0.95)).clip(0, 1)            # as in the map (log2FC / 95th percentile)
    elif cm.score.notna().all() and len(cm):
        s = pd.Series(_pct(cm.score.values), index=cm.index)           # any other score: percentile rank
    else:
        s = pd.Series(1.0, index=cm.index)                             # list of calls
    prof = pd.Series(0.0, index=amap.W.index)
    prof[s.index] = s.values
    coef, _ = nnls(amap.W.values, prof.values)
    pl = pd.DataFrame(dict(component=amap.comps.index, neighbourhood=amap.comps.neighbourhood.values,
                           compartment=amap.comps.compartment.values, weight=coef))
    pl["share"] = pl.weight / pl.weight.sum() if pl.weight.sum() > 0 else 0.0
    pl = pl.sort_values("share", ascending=False)
    res["bait_placement"] = pl
    top = pl[~pl.compartment.str.startswith("No prediction")]
    info["placement_top_neighbourhood"] = top.neighbourhood.iloc[0] if len(top) else None
    info["placement_top_compartment"] = top.compartment.iloc[0] if len(top) else None

    # 3 nearest baits: partner overlap and neighbourhood-weight cosine
    Q = set(calls.gene)
    baits = [b for b in amap.H.columns if b not in set(exclude_baits)]
    near = pd.DataFrame(dict(bait=baits))
    near["n_partners"] = [len(amap.partners.get(b, ())) for b in baits]
    near["shared"] = [len(amap.partners.get(b, set()) & Q) for b in baits]
    near["overlap"] = near.shared / np.sqrt(near.n_partners.clip(lower=1) * max(1, len(Q)))
    Hb = amap.H[baits].values
    cos = (coef @ Hb) / (np.linalg.norm(coef) * np.linalg.norm(Hb, axis=0) + 1e-12)
    near["profile_cosine"] = cos
    near["rank_overlap"] = near.overlap.rank(ascending=False, method="min").astype(int)
    near["rank_cosine"] = near.profile_cosine.rank(ascending=False, method="min").astype(int)
    res["nearest_baits"] = near.sort_values("overlap", ascending=False)

    # 4 candidate ranking (needs a score)
    if calls.score.notna().any():
        S = amap.share.reindex(bg.gene).values
        ok = ~np.isnan(S).any(axis=1)
        Sb, cb = S[ok], bg.called.values[ok]
        sc_all, prof_full = _atlas_scores(Sb, cb)
        atlas = pd.Series(sc_all, index=bg.gene.values[ok])
        r = calls[["gene", "score", "adjP", "mapped", "neighbourhood", "compartment"]].copy().set_index("gene")
        r = r.join(amap.proteins, how="left").fillna({"n_bait_calls": 0, "n_bait_quantified": 0})
        r["frac_other_baits"] = r.n_bait_calls / r.n_bait_quantified.replace(0, np.nan)
        r["atlas_score"] = atlas.reindex(r.index)
        r["rank_A_score"] = r.score.rank(ascending=False, method="first").astype(int)
        r["rank_B_rarity"] = r.sort_values(["frac_other_baits", "score"], ascending=[True, False]).assign(
            k=np.arange(1, len(r) + 1)).k.reindex(r.index)
        mp = r[r.atlas_score.notna()].copy()
        mp["combined"] = (_pct(mp.score.values) + _pct(mp.atlas_score.values)) / 2
        r["combined"] = mp.combined
        r["rank_C_atlas"] = r.combined.rank(ascending=False, method="first")
        r["unmapped"] = r.atlas_score.isna()
        res["candidate_ranking"] = r.sort_values(["unmapped", "rank_C_atlas", "rank_A_score"])
        res["atlas_profile"] = pd.DataFrame(dict(component=amap.comps.index, neighbourhood=amap.comps.neighbourhood.values,
                                                 log2_enrichment=prof_full)).sort_values("log2_enrichment", ascending=False)

    # 5 co-binding network among top calls
    if network and len(cm) > 1:
        g = list(cm.sort_values("score", ascending=False).index[:NET_TOP]) if cm.score.notna().all() else list(cm.index[:NET_TOP])
        g = [x for x in g if x in amap.binding.index]
        X = amap.binding.loc[g].values
        X = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)
        Sm = X @ X.T
        res["network_edges"] = pd.DataFrame([(g[i], g[j], Sm[i, j]) for i in range(len(g)) for j in range(i + 1, len(g))
                                             if Sm[i, j] >= EDGE], columns=["a", "b", "cobinding"])

    res["input_standardised"] = t
    info.update(rows=len(t), called=int(t.called.sum()), mapped_calls=n_map,
                mapped_calls_with_prediction=int(bge.called.sum()), background=bg_mode,
                background_size=len(bge), warnings=" | ".join(warn))
    res["qc"] = pd.DataFrame(list(info.items()), columns=["item", "value"])
    return res


def write(res, out):
    os.makedirs(out, exist_ok=True)
    for k, v in res.items():
        v.to_csv(f"{out}/{k}.tsv", sep="\t", index=k in ("candidate_ranking",))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--map", default=DEFAULT_MAP)
    ap.add_argument("--build-map")
    ap.add_argument("--drop", default="", help="projects to leave out when building a map (comma-separated)")
    ap.add_argument("--gene"); ap.add_argument("--score"); ap.add_argument("--p"); ap.add_argument("--called")
    ap.add_argument("--score-kind", choices=["logfc", "other"])
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--min-score", type=float)
    ap.add_argument("--comparison")
    ap.add_argument("--bait")
    a = ap.parse_args()
    if a.build_map:
        build_map(drop=[x for x in a.drop.split(",") if x]).save(a.build_map)
        print(f"map saved to {a.build_map}")
        return
    if not (a.table and a.out):
        ap.error("give a results table and --out")
    t, info = read_table(a.table, a.gene, a.score, a.p, a.called, a.score_kind, a.fdr, a.min_score, a.comparison, a.bait)
    amap = AtlasMap.load(a.map)
    res = query(t, amap, info)
    res["nearest_baits"]["is_query_bait"] = res["nearest_baits"].bait.eq(a.bait or "")   # kept: a self-check
    write(res, a.out)
    print(res["qc"].to_string(index=False))
    if len(res["neighbourhood_enrichment"]):
        print(res["neighbourhood_enrichment"].head(6)[["neighbourhood", "called", "tested", "fold", "FDR"]].round(3).to_string(index=False))
    print(res["bait_placement"].head(5)[["neighbourhood", "share"]].round(3).to_string(index=False))
    print(res["nearest_baits"].head(10)[["bait", "shared", "overlap", "rank_cosine"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
