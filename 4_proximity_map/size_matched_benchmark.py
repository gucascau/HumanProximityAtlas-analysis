#!/usr/bin/env python3
"""Size-matched comparisons (2026-12-07): does integrating studies help beyond having more data?

Same binding rule, matrix construction and methods as method_benchmark.py (ProxLabToolkit call with the >= 3-test vote;
max score per bait gene; proteins bound by >= 2 baits; rows scaled; NMF k = min(20, baits // 3) and kNN k = 25).
Unit of sampling = a (project, bait gene) pair; a draw never contains the same bait gene twice.

A  Human Cell Map (HCM) at equal size, same pipeline. The HCM projects (PXD015530/31) are rebuilt with our pipeline
   (N_HCM bait genes) and compared with maps built from N_HCM baits of the other 80 projects, drawn REPS_A times by
     random       baits drawn uniformly from all non-HCM (project, bait) pairs
     dispersed    round robin over the projects in random order (one bait per project per round: most projects)
     matched      dispersed, bait compartments (first UniProt coarse class) matched to the HCM baits
     concentrated whole projects among the large ones (>= LARGE_MIN baits), random order, last one truncated
   plus the full non-HCM map (all baits) and the published HCM v1 map. Reference: HPA imaging (used by none).
   Paired per draw on the proteins both maps place and HPA annotates; also each map's own proteins and matched
   coverage (each map's most confident 50 % of the common proteins).
B  Learning curves, where the baits come from. For N in NS, REPS_B draws: concentrated, dispersed, and dispersed with
   compartments matched to that rep's concentrated draw. The three maps of a rep are scored on the proteins all three
   place (paired). References HCM and HPA (no HCM data in any map).
C  Evidence-matched, per protein, in the full non-HCM integrated predictions (method_benchmark output): proteins
   bound by k baits all from one project vs from >= 2 projects; logistic regression
   correct ~ log2(binding baits) + multi-project + log2(comparisons testing the protein) + predicted class.
Agreement = predicted class in the reference set; baseline = analytic permutation baseline; lift = agreement - baseline.
Output: Results/BaitInteractomes/integrated/size_matched/
Usage: python3 size_matched_benchmark.py [quick] [--workers 8]
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import method_benchmark as mb  # noqa: E402
import proximity_map as pm  # noqa: E402

OUT = f"{pm.IN}/size_matched"
QUICK = "quick" in sys.argv
WORKERS = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 8
REPS_A, REPS_B, NS = (3, 2, [20, 138]) if QUICK else (50, 20, [10, 20, 40, 80, 138])
LARGE_MIN = 10
METHS = ["nmf", "knn"]
CLS = mb.C
T0 = time.time()
G = {}


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


# ------------------------------------------------------------------ data
def setup():
    b, long = mb.load_binding()
    b = b.copy()
    b["pair"] = b.PXD + "|" + b.bait_gene
    up, hpa, hcm = pm.load_annotations()
    genes = set(long.prey) | set(long.bait_gene)
    up_sets = {g: pm.coarse_set(up.cc_text.get(g)) for g in genes}
    truths = {"HPA imaging": {g: pm.coarse_set(hpa.text.get(g)) for g in genes},
              "Human Cell Map": {g: pm.coarse_set(hcm["MMF localization"].get(g)) for g in genes}}
    hcm_pub = {}
    for g, t in hcm["MMF localization"].items():
        s = pm.coarse_set(t)
        c = next((c for c in CLS if c in s), None)
        if c:
            hcm_pub[g] = c
    G.update(b=b, up=up_sets)
    return b, long, up_sets, truths, hcm_pub


def bait_class(g, up_sets):
    s = up_sets.get(g) or set()
    return next((c for c in CLS if c in s), "unannotated")


def run_map(pairs):
    b = G["b"]
    d = b[b.pair.isin(set(pairs))]
    m = d.groupby(["prey", "bait_gene"]).s.max().unstack(fill_value=0.0)
    m = m[(m > 0).sum(axis=1) >= 2]
    m = m.loc[:, m.sum() > 0]
    m = m.div(m.max(axis=1), axis=0)
    r = mb.run_methods(m, G["up"], G["up"], methods=METHS)
    return r[["protein", "method", "pred", "conf"]], m.shape[1], d.PXD.nunique()


# ------------------------------------------------------------------ sampling
class Sampler:
    def __init__(self, b, up_sets):
        p = b[~b.PXD.isin(mb.HCM_PROJ)][["PXD", "bait_gene"]].drop_duplicates()
        p["cls"] = p.bait_gene.map(lambda g: bait_class(g, up_sets))
        self.p = p.reset_index(drop=True)
        size = p.groupby("PXD").bait_gene.nunique()
        self.large = sorted(size.index[size >= LARGE_MIN])
        self.byproj = {k: list(v.bait_gene) for k, v in p.groupby("PXD")}

    @staticmethod
    def _pairs(sel):
        return [f"{x}|{g}" for x, g in sel]

    def random(self, n, rng):
        sel, seen = [], set()
        for i in rng.permutation(len(self.p)):
            x, g = self.p.PXD[i], self.p.bait_gene[i]
            if g not in seen:
                sel.append((x, g))
                seen.add(g)
            if len(sel) == n:
                break
        return self._pairs(sel)

    def dispersed(self, n, rng):
        q = {x: list(rng.permutation(self.byproj[x])) for x in rng.permutation(sorted(self.byproj))}
        sel, seen = [], set()
        while len(sel) < n and q:
            for x in list(q):
                while q[x] and q[x][-1] in seen:
                    q[x].pop()
                if not q[x]:
                    del q[x]
                    continue
                g = q[x].pop()
                sel.append((x, g))
                seen.add(g)
                if len(sel) == n:
                    break
        return self._pairs(sel)

    def concentrated(self, n, rng):
        sel, seen = [], set()
        for x in rng.permutation(self.large):
            for g in rng.permutation(self.byproj[x]):
                if g not in seen:
                    sel.append((x, g))
                    seen.add(g)
                if len(sel) == n:
                    return self._pairs(sel)
        return self._pairs(sel)

    def matched(self, target_genes, rng, up_sets):
        """Dispersed draw whose bait compartments match target_genes; returns pairs and the number not matched."""
        need = [bait_class(g, up_sets) for g in target_genes]
        need = [need[i] for i in rng.permutation(len(need))]
        use, seen, sel, miss = Counter(), set(), [], 0
        P = self.p
        for c in need:
            cand = P[(P.cls == c) & ~P.bait_gene.isin(seen)]
            if not len(cand):
                cand = P[~P.bait_gene.isin(seen)]
                miss += 1
            u = cand.PXD.map(lambda x: use[x]).values
            cand = cand[u == u.min()]
            r = cand.iloc[rng.integers(len(cand))]
            sel.append((r.PXD, r.bait_gene))
            seen.add(r.bait_gene)
            use[r.PXD] += 1
        return self._pairs(sel), miss


# ------------------------------------------------------------------ scoring
def score(pred, truth, proteins, frac=1.0):
    """pred: DataFrame(protein, pred, conf) of one method; proteins: evaluation set."""
    d = pred[pred.protein.isin(proteins) & pred.protein.map(lambda g: bool(truth.get(g)))]
    d = d.sort_values("conf", ascending=False, kind="stable").iloc[: int(round(frac * len(d)))]
    if not len(d):
        return dict(n=0, agreement=np.nan, baseline=np.nan, lift=np.nan, n_correct=0)
    ok = mb.correct(d.pred.values, d.protein.values, truth)
    base = mb.analytic_baseline(d.pred.values, [truth[g] for g in d.protein])
    return dict(n=len(d), agreement=ok.mean(), baseline=base, lift=ok.mean() - base, n_correct=int(ok.sum()))


def placed(df):
    return set(df.protein[df.pred.notna()])


# ------------------------------------------------------------------ A
def part_a(pool, smp, b, up_sets, truths, hcm_pub, rng):
    hpa = truths["HPA imaging"]
    hcm_pairs = sorted(set(b.pair[b.PXD.isin(mb.HCM_PROJ)]))
    # one pair per HCM bait gene (bait genes in both HCM projects collapse to one column anyway)
    hcm_map, n_hcm, _ = run_map(hcm_pairs)
    full_pairs = sorted(set(b.pair[~b.PXD.isin(mb.HCM_PROJ)]))
    full_map, n_full, n_full_proj = run_map(full_pairs)
    hcm_genes = sorted(set(b.bait_gene[b.PXD.isin(mb.HCM_PROJ)]))
    log(f"A: HCM rebuilt with {n_hcm} baits; full non-HCM {n_full} baits / {n_full_proj} projects")
    jobs, meta = [], []
    for rep in range(REPS_A):
        for scheme in ("random", "dispersed", "matched", "concentrated"):
            miss = 0
            if scheme == "matched":
                pr, miss = smp.matched(hcm_genes, rng, up_sets)
            else:
                pr = getattr(smp, scheme)(n_hcm, rng)
            jobs.append(pr)
            meta.append(dict(rep=rep, scheme=scheme, unmatched=miss))
    res = pool.map(run_map, jobs, chunksize=1)
    log(f"A: {len(res)} draws done")
    rows, draws = [], []
    pub = pd.DataFrame(dict(protein=list(hcm_pub), pred=list(hcm_pub.values()), conf=1.0))
    for mt, (r, nb, npj) in zip(meta, res):
        for meth in METHS:
            d = r[r.method == meth]
            h = hcm_map[hcm_map.method == meth]
            common = placed(d) & placed(h)
            row = dict(**mt, method=meth, n_baits=nb, n_projects=npj)
            for lab, prots, frac in (("own proteins", placed(d), 1.0), ("common", common, 1.0),
                                     ("common top 50%", common, 0.5)):
                sd = score(d, hpa, prots, frac)
                sh = score(h, hpa, prots, frac) if lab != "own proteins" else score(h, hpa, placed(h))
                draws.append(dict(**row, subset=lab, draw_agreement=sd["agreement"], draw_lift=sd["lift"],
                                  draw_n=sd["n"], draw_correct=sd["n_correct"], hcm_agreement=sh["agreement"],
                                  hcm_lift=sh["lift"], hcm_n=sh["n"], hcm_correct=sh["n_correct"],
                                  diff_agreement=sd["agreement"] - sh["agreement"], diff_lift=sd["lift"] - sh["lift"]))
    draws = pd.DataFrame(draws)
    # fixed set for the summary bar: proteins placed by HCM rebuild, full map and published HCM, annotated by HPA
    for meth in METHS:
        h, f = hcm_map[hcm_map.method == meth], full_map[full_map.method == meth]
        common = placed(h) & placed(f) & set(hcm_pub)
        for lab, d in (("HCM rebuilt (our pipeline)", h), ("full non-HCM map", f), ("published HCM v1", pub)):
            rows.append(dict(method=meth, predictor=lab, subset="HCM rebuilt & full & published", **score(d, hpa, common)))
            rows.append(dict(method=meth, predictor=lab, subset="own proteins", **score(d, hpa, placed(d))))
    fixed = pd.DataFrame(rows)
    hcm_map.assign(map="HCM_rebuilt").to_csv(f"{OUT}/A_predictions_HCM_rebuilt.tsv.gz", sep="\t", index=False)
    return draws, fixed, n_hcm


def summarise_draws(draws, keys):
    def agg(g):
        return pd.Series(dict(draws=len(g), n_baits=g.n_baits.mean(), n_projects=g.n_projects.mean(),
                              n=g.draw_n.mean(), draw_agreement=g.draw_agreement.mean(),
                              hcm_agreement=g.hcm_agreement.mean(), diff_agreement=g.diff_agreement.mean(),
                              diff_lo=g.diff_agreement.quantile(0.025), diff_hi=g.diff_agreement.quantile(0.975),
                              diff_lift=g.diff_lift.mean(), frac_draws_ge_hcm=(g.diff_agreement >= 0).mean(),
                              draw_correct=g.draw_correct.mean(), hcm_correct=g.hcm_correct.mean()))
    return draws.groupby(keys)[[c for c in draws.columns if c not in keys]].apply(agg).reset_index()


# ------------------------------------------------------------------ B
def part_b(pool, smp, up_sets, truths, rng):
    jobs, meta = [], []
    for n in NS:
        for rep in range(REPS_B):
            conc = smp.concentrated(n, rng)
            disp = smp.dispersed(n, rng)
            mat, miss = smp.matched([p.split("|")[1] for p in conc], rng, up_sets)
            for scheme, pr in (("concentrated", conc), ("dispersed", disp), ("matched", mat)):
                jobs.append(pr)
                meta.append(dict(N=n, rep=rep, scheme=scheme, unmatched=miss if scheme == "matched" else 0))
    res = pool.map(run_map, jobs, chunksize=1)
    log(f"B: {len(res)} maps done")
    out = {}
    for mt, r in zip(meta, res):
        out[(mt["N"], mt["rep"], mt["scheme"])] = (mt, r)
    rows = []
    for n in NS:
        for rep in range(REPS_B):
            trip = {s: out[(n, rep, s)] for s in ("concentrated", "dispersed", "matched")}
            for meth in METHS:
                ds = {s: v[1][0][v[1][0].method == meth] for s, v in trip.items()}
                common = set.intersection(*[placed(d) for d in ds.values()])
                for ref, truth in truths.items():
                    for s, (mt, (r, nb, npj)) in trip.items():
                        for lab, prots, frac in (("common", common, 1.0), ("common top 50%", common, 0.5),
                                                 ("own proteins", placed(ds[s]), 1.0)):
                            rows.append(dict(**mt, method=meth, reference=ref, subset=lab, n_baits=nb,
                                             n_projects=npj, n_placed=len(placed(ds[s])),
                                             **score(ds[s], truth, prots, frac)))
    return pd.DataFrame(rows)


def paired_b(bl):
    rows = []
    for (n, meth, ref, sub), g in bl[bl.subset != "own proteins"].groupby(["N", "method", "reference", "subset"]):
        w = g.pivot(index="rep", columns="scheme", values="agreement")
        for s in ("dispersed", "matched"):
            d = (w[s] - w["concentrated"]).dropna()
            rows.append(dict(N=n, method=meth, reference=ref, subset=sub, contrast=f"{s} - concentrated",
                             reps=len(d), mean_diff=d.mean(), lo=d.quantile(0.025), hi=d.quantile(0.975),
                             frac_positive=(d > 0).mean(), n_common=g.n.mean()))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ C
def part_c(b, long, truths):
    import statsmodels.formula.api as smf
    proj = set(b.PXD) - mb.HCM_PROJ
    bb = b[b.PXD.isin(proj)]
    m = mb.matrix(b, proj)
    nb = (m > 0).sum(axis=1)
    npj = bb[bb.prey.isin(m.index)].groupby("prey").PXD.nunique()
    lp = long[long.comparison_id.str.split("|").str[1].isin(proj)]
    ntest = lp.groupby("prey").comparison_id.nunique()
    pr = pd.read_csv(f"{mb.OUT}/predictions_integrated_noHCM.tsv.gz", sep="\t")
    pr = pr[pr.method.isin(METHS) & pr.pred.notna()]
    rows, fits = [], []
    for meth, d in pr.groupby("method"):
        d = d.assign(n_baits=d.protein.map(nb), n_projects=d.protein.map(npj), n_tested=d.protein.map(ntest))
        d = d.dropna(subset=["n_baits", "n_projects", "n_tested"])
        d["multi"] = (d.n_projects >= 2).astype(int)
        d["kbin"] = pd.cut(d.n_baits, [1, 2, 3, 4, 6, 10, 20, 1000], labels=["2", "3", "4", "5-6", "7-10", "11-20", ">20"])
        for ref, truth in truths.items():
            e = d[d.protein.map(lambda g: bool(truth.get(g)))].copy()
            e["correct"] = mb.correct(e.pred.values, e.protein.values, truth).astype(int)
            for (k, mu), g in e.groupby(["kbin", "multi"], observed=True):
                rows.append(dict(method=meth, reference=ref, binding_baits=k,
                                 evidence="≥2 projects" if mu else "1 project", n=len(g), agreement=g.correct.mean(),
                                 baseline=mb.analytic_baseline(g.pred.values, [truth[x] for x in g.protein])))
            e["lb"], e["lt"], e["lp"] = np.log2(e.n_baits), np.log2(e.n_tested), np.log2(e.n_projects)
            for form, term in (("correct ~ lb + multi + lt + C(pred)", "multi"),
                               ("correct ~ lb + lp + lt + C(pred)", "lp")):
                try:
                    f = smf.logit(form, data=e).fit(disp=0)
                    ci = f.conf_int().loc[term]
                    fits.append(dict(method=meth, reference=ref, model=form, term=term, n=len(e),
                                     OR=np.exp(f.params[term]), lo=np.exp(ci[0]), hi=np.exp(ci[1]),
                                     p=f.pvalues[term], OR_log2_baits=np.exp(f.params["lb"])))
                except Exception as ex:  # noqa: BLE001
                    log(f"C: logit failed {meth} {ref} {form}: {ex}")
    return pd.DataFrame(rows), pd.DataFrame(fits)


# ------------------------------------------------------------------ main
def main():
    os.makedirs(OUT, exist_ok=True)
    b, long, up_sets, truths, hcm_pub = setup()
    smp = Sampler(b, up_sets)
    log(f"non-HCM pairs {len(smp.p)}, projects {len(smp.byproj)}, large projects {len(smp.large)}")
    rng = np.random.default_rng(20261207)

    cs, fits = part_c(b, long, truths)
    cs.to_csv(f"{OUT}/C_evidence_strata.tsv", sep="\t", index=False)
    fits.to_csv(f"{OUT}/C_logit.tsv", sep="\t", index=False)
    log("C done")

    with Pool(WORKERS) as pool:
        draws, fixed, n_hcm = part_a(pool, smp, b, up_sets, truths, hcm_pub, rng)
        draws.to_csv(f"{OUT}/A_draws.tsv", sep="\t", index=False)
        fixed.to_csv(f"{OUT}/A_fixed.tsv", sep="\t", index=False)
        sa = summarise_draws(draws, ["scheme", "method", "subset"])
        sa.to_csv(f"{OUT}/A_summary.tsv", sep="\t", index=False)
        bl = part_b(pool, smp, up_sets, {k: truths[k] for k in ("Human Cell Map", "HPA imaging")}, rng)
    bl.to_csv(f"{OUT}/B_long.tsv", sep="\t", index=False)
    pb = paired_b(bl)
    pb.to_csv(f"{OUT}/B_paired.tsv", sep="\t", index=False)
    bm = bl.groupby(["N", "scheme", "method", "reference", "subset"]).agg(
        agreement=("agreement", "mean"), lift=("lift", "mean"), n=("n", "mean"), n_placed=("n_placed", "mean"),
        n_projects=("n_projects", "mean"), n_baits=("n_baits", "mean")).reset_index()
    bm.to_csv(f"{OUT}/B_summary.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    with open(f"{OUT}/summary.txt", "w") as f:
        for out in (sys.stdout, f):
            print(f"A  HCM rebuilt with our pipeline: {n_hcm} bait genes; draws of the same size from non-HCM projects "
                  f"({REPS_A} per scheme); reference HPA imaging", file=out)
            print(fixed.round(3).to_string(index=False), file=out)
            print("\nA  draws vs HCM rebuilt (diff = draw - HCM; 2.5-97.5 % over draws)", file=out)
            print(sa.round(3).to_string(index=False), file=out)
            print("\nB  learning curves (mean over reps)", file=out)
            print(bm[bm.subset == "common"].round(3).to_string(index=False), file=out)
            print("\nB  paired contrasts vs concentrated", file=out)
            print(pb.round(3).to_string(index=False), file=out)
            print("\nC  evidence strata (integrated non-HCM predictions)", file=out)
            print(cs.round(3).to_string(index=False), file=out)
            print("\nC  logistic regression", file=out)
            print(fits.round(4).to_string(index=False), file=out)
    log("done")


if __name__ == "__main__":
    main()
