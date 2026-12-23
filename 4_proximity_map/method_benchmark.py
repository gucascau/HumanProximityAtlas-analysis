#!/usr/bin/env python3
"""Does integration help, and does NMF extract it better than simple methods on the same data?

Q1  Does combining projects add useful information?
    A  single project vs integrated: every project with >= MIN_PROJ_BAITS (2) bait genes is analysed on its own (same
       binding rule and scaling as proximity_map.py; every protein bound by >= 1 of its baits, which is generous to
       single projects) with every method (NMF / k-means k = min(20, max(2, baits // 3))). Each
       protein is given the prediction of its 'best' single project (the project in which the most baits bind it,
       chosen without looking at any reference), and compared with the integrated prediction of the same method on
       the same proteins.
    B  project subsampling: the map is rebuilt from random subsets of 5, 10, 20, 40 projects (REPS each); coverage of
       and accuracy on a fixed protein set, and accuracy on the covered proteins relative to the full map.
Q2  Does NMF extract that information better than simple pooling? Methods on the same protein x bait matrix:
       nmf       NMF k = 20, protein -> component with the largest share; component named by the most enriched UniProt
                 class among its proteins (proximity_map.component_compartment); confidence = share
       kmeans    k-means (k = 20) on L2-normalised bait profiles, named the same way; confidence = 1 - d1/d2
       knn       25 nearest proteins (cosine of bait profiles, self excluded), similarity-weighted vote of their UniProt
                 classes; confidence = winning share
       project_vote  project-balanced vote: within each project the binding baits vote for their UniProt classes
                 (score-weighted, normalised), then projects are averaged (each project counts once); confidence =
                 winning share. Primary simple comparator.
       bait_vote pooled vote of the UniProt classes of every bait binding the protein, weighted by binding score
                 (simple pooling); confidence = winning share
       top_bait  UniProt class of the strongest-binding annotated bait; confidence = gap to the second bait
    No method uses the evaluation references. Low-specificity NMF components are NOT removed here (no method gets a
    reject option); instead every method is also compared at matched coverage (its most confident 25 / 50 % of the
    same proteins). Agreement = predicted class in the reference's class set; baseline = the method's predictions
    permuted over the same proteins (corrects for predicting large classes); lift = agreement - baseline; paired
    bootstrap (proteins) CI for differences from NMF.
References: Human Cell Map v1 (only in the setting without the HCM projects PXD015530/31: 'noHCM'), HPA imaging
    (Enhanced/Supported/Approved; never used by any method), UniProt (cross-fitted for the clustering methods; kNN
    excludes the protein itself; secondary because methods use UniProt labels).
Independent evaluation in time: every method (and the best single project) trained on projects public before
    2023 only; tested on later comparisons as in temporal_holdout.py: test 1 Mantel-Haenszel OR of being bound when
    the predicted class matches the later bait's UniProt class (all predictions and each method's top 50 %), and test
    2 placement of baits never profiled before.
Output: Results/BaitInteractomes/integrated/method_benchmark/
Usage: python3 method_benchmark.py [quick]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys
import time

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import proximity_map as pm  # noqa: E402
import temporal_holdout as th  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

OUT = f"{pm.IN}/method_benchmark"
HCM_PROJ = {"PXD015530", "PXD015531"}
ALWAYS_DROP = {"PXD058982", "PXD036769"}
METHODS = ["nmf", "project_vote", "kmeans", "knn", "bait_vote", "top_bait"]
K, KNN, MIN_PROJ_BAITS, REPS, N_PERM, N_BOOT = 20, 25, 2, 5, 200, 500
SUBSETS = [5, 10, 20, 40]
QUICK = "quick" in sys.argv
if QUICK:
    REPS, N_PERM, N_BOOT, SUBSETS = 1, 50, 100, [10]
C = pm.COARSE_NAMES
CI = {c: i for i, c in enumerate(C)}
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


# ---------------------------------------------------------------- data
def load_binding():
    summ = pd.read_csv(f"{pm.IN}/tables/bait_binding_summary.tsv", sep="\t", usecols=["comparison_id", "PXD_ID"])
    summ = summ[~summ.PXD_ID.isin(ALWAYS_DROP)]
    long = pd.read_csv(f"{pm.IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit"])
    long = long[long.comparison_id.isin(summ.comparison_id) & (long.prey != long.bait_gene)
                & ~long.prey.isin(pm.BACKGROUND)]
    b = long[(long.FinaladjP_FisherCorrected <= 0.05) & (long.max_logFC > 0.25) & (long.n_methods_hit >= MIN_METHODS)].copy()
    q95 = b.groupby("comparison_id").max_logFC.quantile(0.95)
    b["s"] = (b.max_logFC / b.comparison_id.map(q95)).clip(0, 1)
    b["PXD"] = b.comparison_id.str.split("|").str[1]
    return b[["comparison_id", "PXD", "bait_gene", "prey", "s"]], long


def matrix(b, projects, min_baits=2):
    d = b[b.PXD.isin(projects)]
    m = d.groupby(["prey", "bait_gene"]).s.max().unstack(fill_value=0.0)
    m = m[(m > 0).sum(axis=1) >= min_baits]
    m = m.loc[:, m.sum() > 0]
    return m.div(m.max(axis=1), axis=0)


def onehot(genes, sets):
    L = np.zeros((len(genes), len(C)))
    for i, g in enumerate(genes):
        s = sets.get(g) or set()
        for c in s:
            L[i, CI[c]] = 1 / len(s)
    return L


# ---------------------------------------------------------------- methods
def vote(S):
    tot = S.sum(axis=1)
    j = S.argmax(axis=1)
    pred = np.array([C[x] if t > 0 else None for x, t in zip(j, tot)], dtype=object)
    conf = np.where(tot > 0, S.max(axis=1) / np.where(tot > 0, tot, 1), 0)
    return pred, conf


def m_bait_vote(m, bait_sets, prey_sets):
    p, c = vote(m.values @ onehot(m.columns, bait_sets))
    return p, c, p


def m_top_bait(m, bait_sets, prey_sets):
    L = onehot(m.columns, bait_sets)
    lab = L.sum(axis=1) > 0
    V = np.where(lab[None, :], m.values, -1.0)
    o = np.argsort(-V, axis=1)
    top, sec = o[:, 0], o[:, 1]
    S = m.values @ L
    pred, conf = [], []
    for i in range(len(m)):
        if V[i, top[i]] <= 0:
            pred.append(None)
            conf.append(0.0)
            continue
        cand = np.where(L[top[i]] > 0)[0]
        pred.append(C[cand[np.argmax(S[i, cand])]])
        conf.append(V[i, top[i]] - max(V[i, sec[i]], 0))
    pred = np.array(pred, dtype=object)
    return pred, np.array(conf), pred


def m_knn(m, bait_sets, prey_sets):
    X = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    S = X @ X.T
    np.fill_diagonal(S, -np.inf)
    k = min(KNN, len(m) - 1)
    nn = np.argpartition(-S, k, axis=1)[:, :k]
    w = np.take_along_axis(S, nn, axis=1).clip(0)
    L = onehot(list(m.index), prey_sets)
    V = np.einsum("ij,ijc->ic", w, L[nn])
    p, c = vote(V)
    return p, c, p


def name_clusters(assign, prey_sets, preys):
    names = pm.component_compartment(assign, prey_sets, preys)
    pred = np.array([names.get(a) for a in assign], dtype=object)
    cf = pm.cross_fitted_uniprot(assign, prey_sets, preys)
    return pred, cf


def m_nmf(m, bait_sets, prey_sets, k=K):
    k = min(k, max(2, m.shape[1] // 3))
    _, _, _, assign, score = pm.fit(m, k)
    pred, cf = name_clusters(assign, prey_sets, list(m.index))
    return pred, score, cf


def m_kmeans(m, bait_sets, prey_sets, k=K):
    k = min(k, max(2, m.shape[1] // 3), len(m) - 1)
    X = m.values / np.linalg.norm(m.values, axis=1, keepdims=True)
    km = KMeans(n_clusters=k, n_init=10, random_state=1).fit(X)
    d = np.sort(km.transform(X), axis=1)
    conf = 1 - d[:, 0] / np.where(d[:, 1] > 0, d[:, 1], 1)
    pred, cf = name_clusters(km.labels_, prey_sets, list(m.index))
    return pred, conf, cf


FUN = {"nmf": m_nmf, "kmeans": m_kmeans, "knn": m_knn, "bait_vote": m_bait_vote, "top_bait": m_top_bait}


def project_vote(m, bset, bait_sets):
    """Project-balanced vote: within each project, the protein's binding baits vote for their UniProt classes
    (weighted by binding score, normalised to sum 1); the project distributions are then averaged, so every project
    that binds the protein counts once however many baits it profiled."""
    d = bset[bset.prey.isin(m.index) & bset.bait_gene.isin(m.columns)]
    d = d.groupby(["prey", "PXD", "bait_gene"]).s.max().reset_index()
    L = pd.DataFrame(onehot(list(d.bait_gene.unique()), bait_sets), index=d.bait_gene.unique(), columns=C)
    v = L.loc[d.bait_gene].values * d.s.values[:, None]
    v = pd.DataFrame(v, columns=C).assign(prey=d.prey.values, PXD=d.PXD.values).groupby(["prey", "PXD"]).sum()
    tot = v.sum(axis=1)
    v = v[tot > 0].div(tot[tot > 0], axis=0)
    V = v.groupby(level="prey").mean().reindex(m.index).fillna(0).values
    p, c = vote(V)
    return p, c, p


def run_methods(m, bait_sets, prey_sets, methods=METHODS, bset=None):
    out = []
    for meth in methods:
        if meth == "project_vote":
            if bset is None:
                continue
            p, c, cf = project_vote(m, bset, bait_sets)
        else:
            p, c, cf = FUN[meth](m, bait_sets, prey_sets)
        out.append(pd.DataFrame(dict(protein=m.index, method=meth, pred=p, conf=c, pred_cf=cf)))
    return pd.concat(out, ignore_index=True)


# ---------------------------------------------------------------- evaluation
def correct(pred, proteins, truth):
    return np.array([bool(p) and p in truth[g] for p, g in zip(pred, proteins)])


def permuted(pred, proteins, truth, rng, n=N_PERM):
    t = [truth[g] for g in proteins]
    return float(np.mean([np.mean([bool(p) and p in s for p, s in zip(rng.permutation(pred), t)])
                          for _ in range(n)]))


def evaluate(preds, truths, universe, rng, label, fracs=(1.0, 0.5, 0.25)):
    """preds: one method's rows; universe: proteins all methods are scored on."""
    rows = []
    for ref, truth in truths.items():
        col = "pred_cf" if ref == "UniProt" else "pred"
        d = preds[preds.protein.isin(universe) & preds.protein.map(lambda g: bool(truth.get(g)))]
        d = d.sort_values("conf", ascending=False, kind="stable")
        for f in fracs:
            q = d.iloc[: int(round(f * len(d)))]
            if not len(q):
                continue
            ok = correct(q[col].values, q.protein.values, truth)
            base = permuted(q[col].values, q.protein.values, truth, rng)
            rows.append(dict(**label, reference=ref, coverage=f, n=len(q), agreement=ok.mean(), baseline=base,
                             lift=ok.mean() - base))
    return rows


def paired_diff(preds, truths, universe, rng, label, fracs=(1.0, 0.5)):
    """Bootstrap CI (proteins) for agreement(method) - agreement(nmf), at matched coverage."""
    rows = []
    for ref, truth in truths.items():
        col = "pred_cf" if ref == "UniProt" else "pred"
        prots = np.array([g for g in universe if truth.get(g)])
        piv = {}
        for meth, d in preds.groupby("method"):
            d = d.set_index("protein").reindex(prots)
            piv[meth] = (correct(d[col].values, prots, truth), d.conf.fillna(-1).values)
        boots = rng.integers(0, len(prots), (N_BOOT, len(prots)))
        for f in fracs:
            def acc(ok, conf, idx):
                n = int(round(f * len(idx)))
                o = idx[np.argsort(-conf[idx], kind="stable")[:n]]
                return ok[o].mean()
            ref_ok, ref_conf = piv["nmf"]
            full_idx = np.arange(len(prots))
            for meth in piv:
                if meth == "nmf":
                    continue
                ok, conf = piv[meth]
                obs = acc(ok, conf, full_idx) - acc(ref_ok, ref_conf, full_idx)
                bs = [acc(ok, conf, ix) - acc(ref_ok, ref_conf, ix) for ix in boots]
                rows.append(dict(**label, reference=ref, coverage=f, method=meth, diff_vs_nmf=obs,
                                 lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), n=len(prots)))
    return rows


def analytic_baseline(pred, truthsets):
    """Expected agreement if predictions were permuted: sum_c P(pred = c) * P(c in truth)."""
    pred = np.asarray(pred, dtype=object)
    if not len(pred):
        return np.nan
    tot = 0.0
    for c in set(pred) - {None}:
        tot += np.mean(pred == c) * np.mean([c in t for t in truthsets])
    return tot


def curves(preds, truths, universe, label, grid=np.round(np.arange(0.05, 1.0001, 0.05), 2)):
    rows = []
    for ref, truth in truths.items():
        col = "pred_cf" if ref == "UniProt" else "pred"
        d = preds[preds.protein.isin(universe) & preds.protein.map(lambda g: bool(truth.get(g)))]
        d = d.sort_values("conf", ascending=False, kind="stable")
        ok = correct(d[col].values, d.protein.values, truth)
        ts = [truth[g] for g in d.protein]
        for f in grid:
            n = max(1, int(round(f * len(d))))
            base = analytic_baseline(d[col].values[:n], ts[:n])
            rows.append(dict(**label, reference=ref, coverage=f, n=n, agreement=ok[:n].mean(), baseline=base,
                             lift=ok[:n].mean() - base))
    return rows


def paired_lift(preds, truths, universe, rng, label, fracs=(1.0, 0.5, 0.25)):
    """Bootstrap CI (proteins) for lift(method) - lift(nmf), lift = agreement - analytic permuted baseline."""
    rows = []
    for ref, truth in truths.items():
        col = "pred_cf" if ref == "UniProt" else "pred"
        prots = np.array([g for g in universe if truth.get(g)])
        T = np.array([[c in truth[g] for c in C] for g in prots])          # protein x class truth matrix
        piv = {}
        for meth, d in preds.groupby("method"):
            d = d.set_index("protein").reindex(prots)
            pc = np.array([CI.get(x, -1) if isinstance(x, str) else -1 for x in d[col].values])
            piv[meth] = (pc, d.conf.fillna(-1).values)
        boots = [np.arange(len(prots))] + [rng.integers(0, len(prots), len(prots)) for _ in range(N_BOOT)]

        def lift(pc, conf, idx, f):
            o = idx[np.argsort(-conf[idx], kind="stable")[: int(round(f * len(idx)))]]
            p = pc[o]
            ok = np.where(p >= 0, T[o, np.clip(p, 0, None)], False)
            base = sum(np.mean(p == c) * T[o, c].mean() for c in range(len(C)))
            return ok.mean() - base
        for f in fracs:
            ref_l = [lift(*piv["nmf"], ix, f) for ix in boots]
            for meth in piv:
                if meth == "nmf":
                    continue
                dl = np.array([lift(*piv[meth], ix, f) for ix in boots]) - np.array(ref_l)
                rows.append(dict(**label, reference=ref, coverage=f, method=meth, lift_minus_nmf=dl[0],
                                 lo=np.percentile(dl[1:], 2.5), hi=np.percentile(dl[1:], 97.5),
                                 nmf_lift=ref_l[0], method_lift=ref_l[0] + dl[0], n=len(prots)))
    return rows


def nmf_tiers(path, truths, universe, preds_knn, setting):
    """Agreement of the published NMF map at its own confidence tiers, and of kNN at the same coverage."""
    d = pd.read_csv(path, sep="\t").set_index("protein")
    rows = []
    for ref, truth in truths.items():
        if ref == "UniProt":
            continue
        U = [g for g in universe if truth.get(g) and g in d.index]
        dd = d.loc[U]
        k = preds_knn.set_index("protein").reindex(U).sort_values("conf", ascending=False, kind="stable")
        for tier, mask in (("High", dd.confidence.eq("High")), ("High+Medium", dd.confidence.isin(["High", "Medium"])),
                           ("all assigned", ~dd.confidence.eq("Not assigned"))):
            q = dd[mask]
            pr = q.predicted_compartment.where(q.predicted_compartment.isin(C)).values
            ok = correct(pr, q.index, truth)
            n = len(q)
            kq = k.iloc[:n]
            okk = correct(kq.pred.values, kq.index, truth)
            rows.append(dict(setting=setting, reference=ref, tier=tier, coverage=n / len(U), n=n,
                             nmf_agreement=ok.mean(), nmf_baseline=analytic_baseline(pr, [truth[g] for g in q.index]),
                             knn_agreement=okk.mean(),
                             knn_baseline=analytic_baseline(kq.pred.values, [truth[g] for g in kq.index])))
    return rows


def integration_only(b, projects, integ, best, truths):
    """Proteins the integrated map places (>= 2 binding baits overall) that no single project binds with >= 2 baits:
    integrated prediction vs the best single project's prediction (one bait) on the same proteins."""
    d = b[b.PXD.isin(projects)]
    per = d.groupby(["prey", "PXD"]).bait_gene.nunique().groupby("prey").max()
    only = set(per.index[per < 2]) & set(integ.protein)
    rows = []
    for meth in METHODS:
        it = integ[(integ.method == meth) & integ.protein.isin(only)].set_index("protein")
        sb = best[(best.method == meth) & best.protein.isin(only)].set_index("protein")
        for ref, truth in truths.items():
            if ref == "UniProt":
                continue
            for src, q in (("integrated", it), ("best single project", sb)):
                q = q[[bool(truth.get(g)) for g in q.index]]
                pr = q.pred.values
                ok = correct(pr, q.index, truth)
                rows.append(dict(method=meth, source=src, reference=ref, n_integration_only=len(only),
                                 n_predicted=len(q), agreement=ok.mean() if len(q) else np.nan,
                                 baseline=analytic_baseline(pr, [truth[g] for g in q.index])))
    return rows, only


# ---------------------------------------------------------------- Q1A
def single_projects(b, projects, bait_sets, prey_sets):
    nb = b[b.PXD.isin(projects)].groupby("PXD").bait_gene.nunique()
    keep = sorted(nb.index[nb >= MIN_PROJ_BAITS])
    res = []
    for p in keep:
        m = matrix(b, [p], min_baits=1)
        if len(m) < 10 or m.shape[1] < MIN_PROJ_BAITS:
            continue
        r = run_methods(m, bait_sets, prey_sets, bset=b[b.PXD == p])
        r["project"] = p
        r["n_baits_binding"] = r.protein.map((m > 0).sum(axis=1))
        r["project_baits"] = m.shape[1]
        res.append(r)
    log(f"single projects: {len(res)} of {len(nb)} projects with >= {MIN_PROJ_BAITS} binding baits")
    return pd.concat(res, ignore_index=True)


def best_single(sp, projects):
    d = sp[sp.project.isin(projects)].sort_values(["n_baits_binding", "project_baits"], ascending=False)
    return d.drop_duplicates(["protein", "method"])


# ---------------------------------------------------------------- temporal
def temporal(b, long, up, hpa, sp):
    s = th.split()
    test = s[s.set == "test"]
    train_proj = set(s.loc[s.set == "train", "PXD_ID"])
    m = matrix(b, train_proj)
    bait_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in set(b.bait_gene)}
    prey_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in m.index}
    integ = run_methods(m, bait_sets, prey_sets, bset=b[b.PXD.isin(train_proj)]).assign(source="integrated")
    single = best_single(sp, train_proj).assign(source="best single project")
    log(f"temporal: training matrix {m.shape}; best-single predictions {single.protein.nunique()} proteins")
    t = long[long.comparison_id.isin(test.comparison_id)].copy()
    t["bound"] = (t.FinaladjP_FisherCorrected <= 0.05) & (t.max_logFC > 0.25) & (t.n_methods_hit >= MIN_METHODS)
    bset = {g: pm.coarse_set(up.cc_text.get(g)) for g in t.bait_gene.unique()}
    hset = {g: pm.coarse_set(hpa.text.get(g)) for g in t.bait_gene.unique()}
    t = t[t.bait_gene.map(lambda g: bool(bset[g]))]
    new_bait = set(test.bait_gene) - set(m.columns)
    rng = np.random.default_rng(5)
    rows, place = [], []
    for (src, meth), pr in pd.concat([integ, single]).groupby(["source", "method"]):
        pr = pr[pr.pred.notna()]
        for f in (1.0, 0.5):
            q = pr.sort_values("conf", ascending=False).iloc[: int(round(f * len(pr)))].set_index("protein")
            d = t.join(q[["pred"]], on="prey", how="inner")
            d["match"] = [p in bset[g] for p, g in zip(d.pred, d.bait_gene)]
            g = d.groupby("comparison_id")
            tab = pd.DataFrame({"a": (d.match & d.bound).groupby(d.comparison_id).sum(),
                                "b": (d.match & ~d.bound).groupby(d.comparison_id).sum(),
                                "c": (~d.match & d.bound).groupby(d.comparison_id).sum(),
                                "d": (~d.match & ~d.bound).groupby(d.comparison_id).sum()})
            tab = tab[(tab.a + tab.b > 0) & (tab.c + tab.d > 0) & (tab.a + tab.c > 0)].values
            orv = th.mh_or(tab)
            bs = [th.mh_or(tab[rng.integers(0, len(tab), len(tab))]) for _ in range(200)]
            rows.append(dict(source=src, method=meth, coverage=f, n_proteins=len(q), n_comparisons=len(tab),
                             MH_OR=orv, lo=np.nanpercentile(bs, 2.5), hi=np.nanpercentile(bs, 97.5)))
            del g
            if f == 0.5:   # test 2: place new baits from their bound, confidently predicted proteins
                dn = d[d.bound & d.bait_gene.isin(new_bait)]
                top = dn.groupby("comparison_id").pred.agg(lambda x: x.value_counts().index[0])
                bait = dn.groupby("comparison_id").bait_gene.first()
                for refname, sets in (("UniProt", bset), ("HPA imaging", hset)):
                    ok = [c for c in top.index if sets.get(bait[c])]
                    hit = np.array([top[c] in sets[bait[c]] for c in ok])
                    labs = top[ok].values
                    perm = np.mean([np.mean([lab in sets[bait[c]] for lab, c in zip(rng.permutation(labs), ok)])
                                    for _ in range(200)])
                    place.append(dict(source=src, method=meth, reference=refname, n_comparisons=len(ok),
                                      accuracy=hit.mean() if len(ok) else np.nan, permuted=perm))
    return pd.DataFrame(rows), pd.DataFrame(place)


# ---------------------------------------------------------------- main
def main():
    os.makedirs(OUT, exist_ok=True)
    b, long = load_binding()
    up, hpa, hcm = pm.load_annotations()
    genes = set(b.prey) | set(b.bait_gene)
    up_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in genes}
    truths_all = {"HPA imaging": {g: pm.coarse_set(hpa.text.get(g)) for g in genes}, "UniProt": up_sets}
    hcm_sets = {g: pm.coarse_set(hcm["MMF localization"].get(g)) for g in genes}
    all_proj = set(b.PXD)
    settings = {"noHCM": (all_proj - HCM_PROJ, {"Human Cell Map": hcm_sets, **truths_all}),
                "all": (all_proj, truths_all)}
    rng = np.random.default_rng(1)

    # Q2: methods on the integrated matrix
    ev, diffs, integ, lifts, curv, tiers = [], [], {}, [], [], []
    for st, (proj, truths) in settings.items():
        m = matrix(b, proj)
        log(f"{st}: matrix {m.shape[0]} proteins x {m.shape[1]} baits from {len(proj)} projects")
        r = run_methods(m, up_sets, up_sets, bset=b[b.PXD.isin(proj)])
        integ[st] = r
        r.assign(setting=st).to_csv(f"{OUT}/predictions_integrated_{st}.tsv.gz", sep="\t", index=False)
        for meth, d in r.groupby("method"):
            ev += evaluate(d, truths, set(m.index), rng, dict(setting=st, method=meth))
        diffs += paired_diff(r, truths, list(m.index), rng, dict(setting=st))
        lifts += paired_lift(r, truths, list(m.index), rng, dict(setting=st))
        for meth, d in r.groupby("method"):
            curv += curves(d, truths, set(m.index), dict(setting=st, method=meth))
        tpath = f"{pm.OUT}/protein_localization_predictions.tsv" if st == "all" else \
            f"{pm.OUT}/sensitivity_without_HCM_projects/protein_localization_predictions.tsv"
        tiers += nmf_tiers(tpath, truths, set(m.index), r[r.method == "knn"], st)
        log(f"{st}: methods evaluated")
    ev = pd.DataFrame(ev)
    ev.to_csv(f"{OUT}/q2_methods.tsv", sep="\t", index=False)
    pd.DataFrame(diffs).to_csv(f"{OUT}/q2_paired_differences.tsv", sep="\t", index=False)
    lifts = pd.DataFrame(lifts)
    lifts.to_csv(f"{OUT}/q2_paired_lift.tsv", sep="\t", index=False)
    pd.DataFrame(curv).to_csv(f"{OUT}/q2_curves.tsv", sep="\t", index=False)
    tiers = pd.DataFrame(tiers)
    tiers.to_csv(f"{OUT}/q2_nmf_tiers_vs_knn.tsv", sep="\t", index=False)

    # Q1A: single project vs integrated (noHCM setting; HCM projects analysed too for the temporal part)
    sp = single_projects(b, all_proj, up_sets, up_sets)
    sp.to_csv(f"{OUT}/predictions_single_projects.tsv.gz", sep="\t", index=False)
    proj, truths = settings["noHCM"]
    best = best_single(sp, proj)
    q1a = []
    full = integ["noHCM"]
    for meth in METHODS:
        bs_ = best[best.method == meth]
        it = full[(full.method == meth) & full.protein.isin(bs_.protein)]
        common = sorted(set(bs_.protein) & set(it.protein))   # proteins placed by both (paired); sorted so the seeded bootstrap does not depend on set order
        for src, d in (("best single project", bs_), ("integrated", it)):
            q1a += evaluate(d, truths, common, rng, dict(method=meth, source=src), fracs=(1.0, 0.5))
        # paired difference integrated - single on the same proteins
        for ref, truth in truths.items():
            col = "pred_cf" if ref == "UniProt" else "pred"
            prots = np.array([g for g in common if truth.get(g)])
            a = correct(bs_.set_index("protein").reindex(prots)[col].values, prots, truth).astype(float)
            z = correct(it.set_index("protein").reindex(prots)[col].values, prots, truth).astype(float)
            bt = rng.integers(0, len(prots), (N_BOOT, len(prots)))
            dd = (z[bt] - a[bt]).mean(axis=1)
            q1a.append(dict(method=meth, source="integrated - single (paired)", reference=ref, coverage=1.0,
                            n=len(prots), agreement=(z - a).mean(), baseline=np.nan,
                            lift=np.nan, lo=np.percentile(dd, 2.5), hi=np.percentile(dd, 97.5)))
    q1a = pd.DataFrame(q1a)
    q1a.to_csv(f"{OUT}/q1_single_vs_integrated.tsv", sep="\t", index=False)
    io, only = integration_only(b, proj, full, best, truths)
    io = pd.DataFrame(io)
    io.to_csv(f"{OUT}/q1_integration_only.tsv", sep="\t", index=False)
    cov = dict(integrated=int(full.protein.nunique()), any_single=int(best.protein.nunique()),
               integration_only=len(only))
    log(f"Q1A done; coverage {cov}")

    # Q1B: project subsampling (noHCM)
    proj_list = sorted(proj)
    U = set(full.protein)
    sub = []
    for n in SUBSETS + [len(proj_list)]:
        for rep in range(REPS if n < len(proj_list) else 1):
            pick = rng.choice(proj_list, n, replace=False) if n < len(proj_list) else proj_list
            m = matrix(b, pick)
            r = run_methods(m, up_sets, up_sets, methods=["nmf", "project_vote", "knn", "bait_vote"],
                            bset=b[b.PXD.isin(pick)])
            for meth, d in r.groupby("method"):
                fm = full[full.method == meth].set_index("protein")
                for ref, truth in truths.items():
                    if ref == "UniProt":
                        continue
                    col = "pred"
                    Ut = [g for g in U if truth.get(g)]
                    dc = d[d.protein.isin(Ut)]
                    ok = correct(dc[col].values, dc.protein.values, truth)
                    okf = correct(fm.loc[dc.protein, col].values, dc.protein.values, truth)
                    sub.append(dict(n_projects=n, rep=rep, method=meth, reference=ref, n_baits=m.shape[1],
                                    coverage=len(dc) / len(Ut), agreement_covered=ok.mean(),
                                    full_map_on_same=okf.mean(), correct_assignments=int(ok.sum())))
            log(f"Q1B n={n} rep={rep}: {m.shape}")
    pd.DataFrame(sub).to_csv(f"{OUT}/q1_subsampling.tsv", sep="\t", index=False)

    # independent evaluation in time
    tm, tp = temporal(b, long, up, hpa, sp)
    tm.to_csv(f"{OUT}/temporal_methods.tsv", sep="\t", index=False)
    tp.to_csv(f"{OUT}/temporal_bait_placement.tsv", sep="\t", index=False)

    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            pd.set_option("display.width", 250)
            print(f"coverage (noHCM): {cov}",
                  file=out)
            print("\nQ2 methods (agreement, permuted baseline, lift)", file=out)
            print(ev.round(3).to_string(index=False), file=out)
            print("\nQ2 paired differences vs NMF", file=out)
            print(pd.DataFrame(diffs).round(3).to_string(index=False), file=out)
            print("\nQ2 lift (agreement - permuted) differences vs NMF", file=out)
            print(lifts.round(3).to_string(index=False), file=out)
            print("\nQ2 published NMF map at its confidence tiers vs kNN at the same coverage", file=out)
            print(tiers.round(3).to_string(index=False), file=out)
            print("\nQ1 integration-only proteins", file=out)
            print(io.round(3).to_string(index=False), file=out)
            print("\nQ1A single project vs integrated (noHCM)", file=out)
            print(q1a.round(3).to_string(index=False), file=out)
            print("\nQ1B subsampling", file=out)
            print(pd.DataFrame(sub).groupby(["reference", "method", "n_projects"]).mean(numeric_only=True)
                  .round(3).to_string(), file=out)
            print("\nTemporal hold-out: test 1 MH OR", file=out)
            print(tm.round(3).to_string(index=False), file=out)
            print("\nTemporal hold-out: test 2 new-bait placement (top 50% predictions)", file=out)
            print(tp.round(3).to_string(index=False), file=out)
    log("done")


if __name__ == "__main__":
    main()
