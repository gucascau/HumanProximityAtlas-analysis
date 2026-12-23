#!/usr/bin/env python3
"""Proximity map: assign a subcellular neighbourhood to every binding protein (Human Cell Map-style NMF).

Input matrix (prey x bait gene): QC-passing comparisons (PXD058982 left out); in each comparison a binding prey
(adj. P <= 0.05, logFC > 0.25) scores logFC / that comparison's 95th-percentile binding logFC, capped at 1 (puts
studies with different logFC scales on one scale); non-binding = 0. Per bait gene: max over its comparisons.
Bait itself and background carboxylases excluded. Preys bound by >= MIN_BAITS baits; each prey row scaled to max 1.
NMF (k components) on prey x bait. Each prey -> component with the largest share of its NMF weights
(score = share). Confidence: High = score >= 0.5, >= 3 baits from >= 2 projects, compartment reproduced in >= 80%
of bootstrap refits (80% of baits, N_BOOT x); Medium = score >= 0.3, >= 2 projects, >= 60%; else Low. Components
whose median reproducibility < MIN_REPRO (abundant / broadly bound proteins) get no prediction.
Component names: GO cellular component term most enriched among the component's preys (UniProt GO CC); component
compartment: coarse class most enriched (observed / expected) among preys with UniProt localization.
Validation: predicted coarse compartment vs (1) UniProt subcellular location (5-fold cross-fitted: component
compartment learned without the evaluated preys), (2) Human Protein Atlas imaging (independent), (3) Human Cell Map
v1 NMF localization; baseline = permuted predictions.
Localization gap: no UniProt subcellular-location annotation (no_UniProt_location). Poorly characterised: UniProt
annotation score <= 3 or an uncharacterised-type name (CXorfY, FAMx, KIAAx, TMEMx, CCDCx, ..., 'Uncharacterized').
Neighbours: 10 nearest preys by cosine similarity of bait profiles; function suggested from neighbours' classes.
Usage: python3 proximity_map.py sweep   (choose k)   |   python3 proximity_map.py [K]   (full run, default K)
       python3 proximity_map.py noHCM   (sensitivity run without the Human Cell Map projects PXD015530/31)
Output: Results/BaitInteractomes/integrated/proximity_map/
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from sklearn.decomposition import NMF
from sklearn.metrics import adjusted_rand_score

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
OUT = f"{IN}/proximity_map"
ANN = f"{B}/Datasets/Annotations"
DROP = {"PXD058982"}
BACKGROUND = {"PC", "PCCA", "PCCB", "MCCC1", "MCCC2", "ACACA", "ACACB"}
MIN_BAITS, K_DEFAULT, SEED, N_BOOT, MIN_REPRO = 2, 20, 1, 20, 0.25
NO_PRED = "No prediction (low specificity)"
# readable neighbourhood names for the K_DEFAULT solution (checked against top GO CC terms, preys and baits).
# Re-curated 2026-11-13 for the atlas rebuilt from the robust toolkit results with the >= 3-method vote (696
# comparisons); components matched to the 2026-11-08 map (partial_mnar, archived in archive/2026-11-13_integrated_pre_robust/) by cosine
# of prey weights. Changes: the old "DNA damage / repair chromatin" component is gone; the old plasma membrane / Golgi /
# endolysosome component split into 5 (cell junctions) and 11 (endolysosome / Golgi); 10 is a low-specificity
# membrane-associated component (channel and trafficking baits). Re-check these names whenever the input atlas changes.
# 2026-12-22 rebuild without the 5 non-PL comparisons: v1 17 'Cytosol, broadly bound (ribosomal)' (top baits GSK3A,
# TBC1D22B = removed AP-MS) is gone; v1 20 'Mito. membranes' split into 17 inner membrane / IMS and 20 outer membrane;
# 19 (v1 'Proteasome / cytosol', cosine 0.23) is now nucleolar/chromatin preys led by PARP1/4/9 baits; 7 gained the
# v1-19 proteasome preys (top GO CC proteasome). Names for 7, 17, 19, 20 re-curated from top preys,
# baits and GO CC (provisional, for the author to confirm).
CURATED = {1: "Mito. matrix / mitoribosome", 2: "ER membrane / nuclear envelope", 3: "Stress granule / P-body",
           4: "Chromatin / transcriptional co-regulators", 5: "Plasma membrane / cell junctions",
           6: "Abundant cytosolic", 7: "Nucleoplasm / proteasome (TF baits)", 8: "Nucleolus / ribosome biogenesis",
           9: "Cytosolic ribosome / mRNA turnover", 10: "Membrane-associated, low specificity (channel baits)",
           11: "Endolysosome / Golgi / vesicles", 12: "Centrosome / cilium / cytoskeleton",
           13: "Plasma membrane / Rho GTPases", 14: "Cytosol (signalling, actin)", 15: "hnRNP / mRNA processing",
           16: "Nucleoplasm / chromatin modifiers", 17: "Mito. inner membrane / IMS", 18: "ER lumen",
           19: "Nucleoplasm / DNA damage (PARP baits)", 20: "Mito. outer membrane"}

# coarse compartments, matched (case-insensitive regex) on UniProt CC / HPA / HCM text; order = priority
COARSE = [
    ("Mitochondrion", r"mitochondri"),
    ("Peroxisome", r"peroxisom"),
    ("Lipid droplet", r"lipid droplet"),
    ("ER / nuclear envelope", r"endoplasmic|\ber\b|sarcoplasmic|nuclear (envelope|membrane|outer|inner|pore)|"
                              r"microsom"),
    ("Golgi", r"golgi"),
    ("Endosome / lysosome / vesicle", r"endosom|lysosom|vesicle|vacuol|autophag|clathrin|secretory|phagosom|"
                                      r"melanosom|synaptic vesicle"),
    ("Plasma membrane / junction", r"plasma membrane|cell membrane|cell junction|adherens|tight junction|"
                                   r"desmosom|focal adhesion|cell projection|lamellipod|filopod|apical|basolateral|"
                                   r"microvill|cell cortex|postsynaptic|synapse|gap junction"),
    ("Cytoskeleton / centrosome", r"cytoskelet|centrosom|centriol|cili|microtubul|actin|spindle|midbody|"
                                  r"intermediate filament|kinetochore|basal body|stress fiber"),
    ("Nucleolus", r"nucleol"),
    ("Nucleus", r"nucle(us|oplasm|ar speckle|ar body|ar bodies)|chromatin|chromosom|kinetochore|pml|cajal|"
                r"spliceosom|paraspeckle"),
    ("Cytosol / RNA granules", r"cytosol|cytoplasm|stress granule|p-?body|p body|ribonucleoprotein granule|"
                               r"ribosom"),
]
COARSE_NAMES = [c for c, _ in COARSE]
UNCHAR = re.compile(r"^(C\d+orf\d+|CXorf\d+|FAM\d+|KIAA\d+|TMEM\d+|CCDC\d+|LRRC\d+|ZNF\d+|PRR\d+|ANKRD\d+)")


def coarse_set(text):
    if not isinstance(text, str) or not text.strip():
        return set()
    t = text.lower()
    return {c for c, rx in COARSE if re.search(rx, t)}


def load_matrix():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[~summ.PXD_ID.isin(DROP)]
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.comparison_id) & (long.prey != long.bait_gene)
                & ~long.prey.isin(BACKGROUND)]
    b = long[(long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)].copy()
    q95 = b.groupby("comparison_id").max_logFC.quantile(0.95)
    b["s"] = (b.max_logFC / b.comparison_id.map(q95)).clip(0, 1)
    m = b.groupby(["prey", "bait_gene"]).s.max().unstack(fill_value=0.0)
    nb = (m > 0).sum(axis=1)
    m = m[nb >= MIN_BAITS]
    m = m.loc[:, m.sum() > 0]
    quant = long.groupby("prey").bait_gene.nunique()
    nproj = b.assign(PXD=b.comparison_id.str.split("|").str[1]).groupby("prey").PXD.nunique()
    return m.div(m.max(axis=1), axis=0), nb, quant, nproj


def load_annotations():
    up = pd.read_csv(f"{ANN}/uniprot_human_swissprot_annotations.tsv.gz", sep="\t", dtype=str).set_index("Entry")
    sc = pd.read_csv(f"{ANN}/uniprot_human_annotation_score.tsv.gz", sep="\t", dtype=str).set_index("Entry")
    up["annotation_score"] = pd.to_numeric(sc.Annotation.reindex(up.index), errors="coerce")
    # gene symbol -> accession from our HGNC-based annotation (UniProt primary names can be non-standard,
    # e.g. NCL is listed as 'NUCLEOLIN'); fall back to the UniProt primary name
    acc = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t", dtype=str).set_index("gene").uniprot
    acc = acc.dropna().str.split(r"[;, ]").str[0]
    prim = up["Gene Names (primary)"].dropna().str.split(";").str[0].str.strip()
    g2a = pd.Series(prim.index, index=prim.values)
    g2a = g2a[~g2a.index.duplicated()]
    g2a = pd.concat([acc[acc.isin(up.index)], g2a[~g2a.index.isin(acc.index)]])
    up = up.reindex(g2a.values).set_axis(g2a.index)
    up = up[~up.index.duplicated()]
    up["cc_text"] = up["Subcellular location [CC]"].fillna("").str.replace(r"\{[^}]*\}", "", regex=True)
    up["cc_text"] = up.cc_text.str.replace(r"Note=.*", "", regex=True)
    hpa = pd.read_csv(f"{ANN}/HPA/subcellular_location.tsv", sep="\t", dtype=str)
    hpa = hpa[hpa.Reliability.isin(["Enhanced", "Supported", "Approved"])].drop_duplicates("Gene name")
    hpa["text"] = hpa[["Main location", "Additional location"]].fillna("").agg(";".join, axis=1)
    hpa = hpa.set_index("Gene name")
    hcm = pd.read_csv(f"{B}/Datasets/PublishedNetwork/HumanCellMap_v1/preys-v1.txt", sep="\t", dtype=str)
    hcm = hcm.drop_duplicates("symbol").set_index("symbol")
    return up, hpa, hcm


def go_terms(up):
    t = up["Gene Ontology (cellular component)"].fillna("")
    return {g: set(re.findall(r"([^;\[]+?) \[GO:\d+\]", s)) for g, s in t.items()}


# 2026-12-22 rebuild (5 non-proximity-labelling comparisons removed): NMF component numbers are arbitrary, so every
# K_DEFAULT fit is permuted to best match the published v1 map (Hungarian assignment on the cosine of prey weights over
# shared preys), keeping CURATED and every per-component choice downstream attached to the same content. Match quality is
# written by proximity_map.py main to component_matching.tsv.
REF_W = f"{_HPA_ROOT}/reference_v1_published/nmf_prey_weights.tsv.gz"
_REF = {}


def _ref_weights():
    if "W" not in _REF:
        _REF["W"] = pd.read_csv(REF_W, sep="\t", index_col=0) if os.path.exists(REF_W) else None
    return _REF["W"]


def match_to_reference(W, preys):
    """Permutation perm (new component j -> position perm[j]) and per-component cosine to the matched reference."""
    from scipy.optimize import linear_sum_assignment
    ref = _ref_weights()
    k = W.shape[1]
    if ref is None or ref.shape[1] != k:
        return np.arange(k), np.full(k, np.nan)
    shared = [i for i, p in enumerate(preys) if p in ref.index]
    a = W[shared]
    b = ref.loc[[preys[i] for i in shared]].values
    a = a / np.maximum(np.linalg.norm(a, axis=0, keepdims=True), 1e-12)
    b = b / np.maximum(np.linalg.norm(b, axis=0, keepdims=True), 1e-12)
    cos = a.T @ b                                   # new x reference
    r, c = linear_sum_assignment(-cos)
    perm = np.empty(k, dtype=int)
    perm[r] = c
    return perm, cos[r, c][np.argsort(c)]


def fit(m, k, seed=SEED):
    model = NMF(n_components=k, init="nndsvda", random_state=seed, max_iter=800, tol=1e-4, beta_loss="frobenius")
    W = model.fit_transform(m.values)
    H = model.components_
    if k == K_DEFAULT:
        perm, _ = match_to_reference(W, list(m.index))
        inv = np.argsort(perm)                      # reference position q holds new component inv[q]
        W, H = W[:, inv], H[inv]
    share = W / np.where(W.sum(axis=1, keepdims=True) > 0, W.sum(axis=1, keepdims=True), 1)
    return W, H, share, share.argmax(axis=1), share.max(axis=1)


def component_compartment(assign, sets, preys, train_mask=None):
    """Coarse class most enriched (obs/exp) among each component's annotated preys."""
    idx = [i for i, p in enumerate(preys) if sets.get(p) and (train_mask is None or train_mask[i])]
    bg = {c: np.mean([c in sets[preys[i]] for i in idx]) for c in COARSE_NAMES}
    out = {}
    for comp in np.unique(assign):
        ii = [i for i in idx if assign[i] == comp]
        if len(ii) < 5:
            out[comp] = None
            continue
        fr = {c: np.mean([c in sets[preys[i]] for i in ii]) for c in COARSE_NAMES}
        # enrichment, requiring the class in >= 25 % of the component's annotated preys
        cand = {c: fr[c] / bg[c] for c in COARSE_NAMES if bg[c] > 0 and fr[c] >= 0.25}
        out[comp] = max(cand, key=cand.get) if cand else max(fr, key=fr.get)
    return out


def agreement(pred, sets, preys, rng=None, n_perm=200):
    ok = [(pred[i], sets[p]) for i, p in enumerate(preys) if sets.get(p) and pred[i]]
    obs = np.mean([a in s for a, s in ok]) if ok else np.nan
    if rng is None:
        return obs, len(ok), np.nan
    labs = np.array([a for a, _ in ok], dtype=object)
    perm = [np.mean([a in s for a, (_, s) in zip(rng.permutation(labs), ok)]) for _ in range(n_perm)]
    return obs, len(ok), float(np.mean(perm))


def cross_fitted_uniprot(assign, up_sets, preys, folds=5, seed=0):
    rng = np.random.default_rng(seed)
    fold = rng.integers(0, folds, len(preys))
    pred = np.array([None] * len(preys), dtype=object)
    for f in range(folds):
        names = component_compartment(assign, up_sets, preys, train_mask=fold != f)
        for i in np.where(fold == f)[0]:
            pred[i] = names.get(assign[i])
    return pred


def sweep():
    m, nb, _, _ = load_matrix()
    up, hpa, hcm = load_annotations()
    preys = list(m.index)
    up_sets = {p: coarse_set(up.cc_text.get(p)) for p in preys}
    hpa_sets = {p: coarse_set(hpa.text.get(p)) for p in preys}
    print(f"matrix: {m.shape[0]} preys (bound by >= {MIN_BAITS} baits) x {m.shape[1]} baits")
    rows = []
    for k in [10, 15, 20, 25, 30, 35, 40]:
        W, H, share, assign, score = fit(m, k)
        ari = np.mean([adjusted_rand_score(assign, fit(m, k, seed=s)[3]) for s in (11, 21, 31)])
        names = component_compartment(assign, up_sets, preys)
        pred = np.array([names.get(a) for a in assign], dtype=object)
        cf = cross_fitted_uniprot(assign, up_sets, preys)
        rows.append(dict(k=k, uniprot_crossfit=agreement(cf, up_sets, preys)[0],
                         hpa=agreement(pred, hpa_sets, preys)[0], stability_ARI=ari,
                         median_share=float(np.median(score)), n_compartments=len(set(names.values()) - {None})))
        print(rows[-1], flush=True)
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/k_sweep.tsv", sep="\t", index=False)


def go_enrichment(assign, go, preys):
    universe = [p for p in preys if go.get(p)]
    N = len(universe)
    counts = {}
    for p in universe:
        for t in go[p]:
            counts[t] = counts.get(t, 0) + 1
    res = {}
    for comp in np.unique(assign):
        mem = [p for p, a in zip(preys, assign) if a == comp and go.get(p)]
        n = len(mem)
        c = {}
        for p in mem:
            for t in go[p]:
                c[t] = c.get(t, 0) + 1
        best = []
        for t, x in c.items():
            K = counts[t]
            if K < 10 or K > 0.4 * N or x < 3:
                continue
            best.append((hypergeom.sf(x - 1, N, K, n), t, x, K))
        best.sort()
        res[comp] = best[:3]
    return res


def main(k):
    from sklearn.manifold import TSNE
    os.makedirs(OUT, exist_ok=True)
    m, nb, quant, nproj = load_matrix()
    up, hpa, hcm = load_annotations()
    fun = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    preys = list(m.index)
    up_sets = {p: coarse_set(up.cc_text.get(p)) for p in preys}
    hpa_sets = {p: coarse_set(hpa.text.get(p)) for p in preys}
    hcm_sets = {p: coarse_set(hcm["MMF localization"].get(p)) for p in preys}
    go = go_terms(up)
    W, H, share, assign, score = fit(m, k)
    if k == K_DEFAULT and "sensitivity" not in OUT:
        _, cosm = match_to_reference(W, preys)      # W already permuted: identity match, cosine per component
        pd.DataFrame({"component": np.arange(1, k + 1), "neighbourhood": [CURATED[c] for c in range(1, k + 1)],
                      "cosine_to_v1_component": np.round(cosm, 3)}).to_csv(f"{OUT}/component_matching.tsv",
                                                                           sep="\t", index=False)
        print("component match to v1 map (cosine):", np.round(cosm, 2))
    names = component_compartment(assign, up_sets, preys)
    enr = go_enrichment(assign, go, preys)

    # components
    comp_rows = []
    for c in range(k):
        mem = np.where(assign == c)[0]
        top_p = [preys[i] for i in mem[np.argsort(-W[mem, c])][:10]]
        top_b = list(m.columns[np.argsort(-H[c])][:8])
        e = enr.get(c, [])
        comp_rows.append(dict(component=c + 1, compartment=names.get(c) or "Unassigned", n_preys=len(mem),
                              top_GO_CC=e[0][1] if e else "", GO_P=e[0][0] if e else np.nan,
                              GO_CC_2=e[1][1] if len(e) > 1 else "", GO_CC_3=e[2][1] if len(e) > 2 else "",
                              top_preys=", ".join(top_p), top_baits=", ".join(top_b)))
    comps = pd.DataFrame(comp_rows)
    label = {r.component - 1: f"{r.top_GO_CC or r.compartment}" for r in comps.itertuples()}

    # bootstrap over baits: per-prey reproducibility of the predicted compartment
    pred_full = np.array([names.get(a) for a in assign], dtype=object)
    rng = np.random.default_rng(7)
    same = np.zeros(len(preys))
    aris = []
    for bi in range(N_BOOT):
        cols = rng.choice(m.shape[1], int(0.8 * m.shape[1]), replace=False)
        mb = m.iloc[:, cols]
        keep = (mb.values > 0).sum(axis=1) > 0
        mb = mb[keep]
        mb = mb.div(mb.max(axis=1), axis=0)
        _, _, _, ab, _ = fit(mb, k, seed=100 + bi)
        nb_names = component_compartment(ab, up_sets, list(mb.index))
        pb = np.array([None] * len(preys), dtype=object)
        pb[np.where(keep)[0]] = [nb_names.get(a) for a in ab]
        same += (pb == pred_full)
        aris.append(adjusted_rand_score(assign[keep], ab))
    reproducibility = same / N_BOOT
    print(f"bootstrap (80% baits, {N_BOOT}x): component ARI median {np.median(aris):.2f}; "
          f"median per-prey compartment reproducibility {np.median(reproducibility):.2f}")
    comp_repro = pd.Series(reproducibility).groupby(assign).median()
    lowspec = set(comp_repro.index[comp_repro < MIN_REPRO])
    for c in lowspec:
        names[c] = None
    comps["median_reproducibility"] = comps.component.map(lambda c: comp_repro.get(c - 1))
    comps["compartment"] = [NO_PRED if c - 1 in lowspec else x for c, x in zip(comps.component, comps.compartment)]
    if k == K_DEFAULT and "sensitivity" not in OUT:
        comps.insert(1, "neighbourhood", comps.component.map(CURATED))
        label = {c - 1: CURATED[c] for c in comps.component}
    pred_full = np.array([names.get(a) for a in assign], dtype=object)
    print("low-specificity components:", sorted(c + 1 for c in lowspec))

    # neighbours (cosine of bait profiles)
    X = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    S = X @ X.T
    np.fill_diagonal(S, -1)
    nn = np.argsort(-S, axis=1)[:, :10]
    fc = fun.function_class.reindex(preys).fillna("Other/unclassified").values

    srt = np.sort(share, axis=1)
    second = np.argsort(-share, axis=1)[:, 1]
    df = pd.DataFrame(dict(protein=preys, component=assign + 1, component_label=[label[a] for a in assign],
                           predicted_compartment=[names.get(a) or (NO_PRED if a in lowspec else "Unassigned") for a in assign],
                           score=score.round(3), second_component=second + 1,
                           second_component_label=[label[a] for a in second],
                           second_score=srt[:, -2].round(3), reproducibility=reproducibility.round(2),
                           n_baits_binding=nb.reindex(preys).values,
                           n_baits_quantified=quant.reindex(preys).values,
                           n_projects_binding=nproj.reindex(preys).values))
    df["confidence"] = np.select([df.predicted_compartment.eq(NO_PRED),
                                  (df.score >= 0.5) & (df.n_baits_binding >= 3) & (df.n_projects_binding >= 2) & (df.reproducibility >= 0.8),
                                  (df.score >= 0.3) & (df.n_projects_binding >= 2) & (df.reproducibility >= 0.6)], ["Not assigned", "High", "Medium"], "Low")
    df["uniprot_location"] = [up.cc_text.get(p, "") for p in preys]
    df["uniprot_coarse"] = [";".join(sorted(up_sets[p])) for p in preys]
    df["HPA_location"] = [hpa.text.get(p, "") for p in preys]
    df["HPA_reliability"] = [hpa.Reliability.get(p, "") for p in preys]
    df["HCM_localization"] = [hcm["MMF localization"].get(p, "") for p in preys]
    cf = cross_fitted_uniprot(assign, up_sets, preys)
    cf[np.isin(assign, list(lowspec))] = None
    df["agrees_uniprot"] = [(c in up_sets[p]) if up_sets[p] and c else np.nan for c, p in zip(cf, preys)]
    df["agrees_HPA"] = [(c in hpa_sets[p]) if hpa_sets[p] and c else np.nan for c, p in zip(pred_full, preys)]
    df["agrees_HCM"] = [(c in hcm_sets[p]) if hcm_sets[p] and c else np.nan for c, p in zip(pred_full, preys)]
    df["agrees_HPA_enhanced_supported"] = df.agrees_HPA.where(df.HPA_reliability.isin(["Enhanced", "Supported"]))
    df["uniprot_annotation_score"] = [up.annotation_score.get(p, np.nan) for p in preys]
    df["protein_name"] = [up["Protein names"].get(p, "") for p in preys]
    no_loc = [not up_sets[p] for p in preys]
    low = df.uniprot_annotation_score.fillna(0) <= 3
    name = [bool(UNCHAR.match(p)) or "ncharacterized" in str(n) for p, n in zip(preys, df.protein_name)]
    df["no_UniProt_location"] = no_loc
    df["poorly_characterised"] = low.values | np.array(name)
    df["why_poorly_characterised"] = [";".join(w for w, f in (("no UniProt location", a), ("annotation score <= 3", b),
                                                              ("uncharacterised name", c)) if f)
                                      for a, b, c in zip(no_loc, low.values, name)]
    df["in_HumanCellMap"] = [p in hcm.index for p in preys]
    df["neighbours"] = [", ".join(preys[j] for j in row) for row in nn]
    df["neighbour_cosine_median"] = np.median(np.take_along_axis(S, nn, axis=1), axis=1).round(3)
    sug = []
    for row in nn:
        v = pd.Series(fc[row])
        v = v[v != "Other/unclassified"].value_counts()
        sug.append(f"{v.index[0]} ({v.iloc[0]}/10)" if len(v) and v.iloc[0] >= 4 else "")
    df["neighbour_function_suggestion"] = sug
    df = df.sort_values(["predicted_compartment", "component", "score"], ascending=[True, True, False])
    df.to_csv(f"{OUT}/protein_localization_predictions.tsv", sep="\t", index=False)
    comps.to_csv(f"{OUT}/nmf_components.tsv", sep="\t", index=False)
    pd.DataFrame(W, index=preys, columns=[f"C{c + 1}" for c in range(k)]).to_csv(f"{OUT}/nmf_prey_weights.tsv.gz", sep="\t")
    pd.DataFrame(H.T, index=m.columns, columns=[f"C{c + 1}" for c in range(k)]).to_csv(f"{OUT}/nmf_bait_weights.tsv", sep="\t")

    # validation
    vrows = []
    vr = np.random.default_rng(3)
    for subset, mask in [("all", np.ones(len(df), bool)), ("High", df.confidence.eq("High").values),
                         ("Medium", df.confidence.eq("Medium").values), ("Low", df.confidence.eq("Low").values),
                         ("assigned (High+Medium+Low)", ~df.confidence.eq("Not assigned").values),
                         ("poorly characterised", df.poorly_characterised.values),
                         ("poorly characterised, High", (df.poorly_characterised & df.confidence.eq("High")).values),
                         ("poorly characterised, High+Medium",
                          (df.poorly_characterised & df.confidence.isin(["High", "Medium"])).values),
                         ("no UniProt location", df.no_UniProt_location.values),
                         ("no UniProt location, High", (df.no_UniProt_location & df.confidence.eq("High")).values),
                         ("no UniProt location, High+Medium",
                          (df.no_UniProt_location & df.confidence.isin(["High", "Medium"])).values)]:
        d = df[mask]
        for src, col in (("UniProt (cross-fitted)", "agrees_uniprot"), ("HPA imaging", "agrees_HPA"),
                         ("HPA imaging (Enhanced/Supported)", "agrees_HPA_enhanced_supported"),
                         ("Human Cell Map v1", "agrees_HCM")):
            x = d[col].dropna().astype(bool)
            pr = d.loc[x.index, "predicted_compartment"].values
            sets = {"agrees_uniprot": up_sets, "agrees_HPA": hpa_sets, "agrees_HPA_enhanced_supported": hpa_sets,
                    "agrees_HCM": hcm_sets}[col]
            truth = [sets[p] for p in d.loc[x.index, "protein"]]
            perm = [np.mean([a in s for a, s in zip(vr.permutation(pr), truth)]) for _ in range(200)] if len(x) else [np.nan]
            vrows.append(dict(subset=subset, source=src, n_proteins=len(x), agreement=x.mean() if len(x) else np.nan,
                              permuted_baseline=float(np.mean(perm)), n_subset=int(mask.sum())))
    val = pd.DataFrame(vrows)
    val.to_csv(f"{OUT}/validation.tsv", sep="\t", index=False)

    # t-SNE map on component shares
    emb = TSNE(n_components=2, perplexity=50, init="pca", random_state=0, metric="cosine").fit_transform(share)
    pd.DataFrame(emb, index=preys, columns=["tSNE1", "tSNE2"]).to_csv(f"{OUT}/tsne_coordinates.tsv", sep="\t")

    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(comps[["component", "compartment", "n_preys", "top_GO_CC", "top_preys"]].to_string(index=False))
        print(val.round(3).to_string(index=False))
    print(df.confidence.value_counts().to_dict(), "| poorly characterised:", int(df.poorly_characterised.sum()),
          "| no UniProt location:", int(df.no_UniProt_location.sum()),
          "| not in HCM:", int((~df.in_HumanCellMap).sum()))
    print(df.predicted_compartment.value_counts().to_string())


if __name__ == "__main__":
    if "noHCM" in sys.argv:          # sensitivity: leave out the Human Cell Map data (PXD015530/31) itself
        sys.argv.remove("noHCM")
        DROP |= {"PXD015530", "PXD015531"}
        OUT = f"{OUT}/sensitivity_without_HCM_projects"
    if sys.argv[1:] == ["sweep"]:
        sweep()
    else:
        main(int(sys.argv[1]) if sys.argv[1:] else K_DEFAULT)
