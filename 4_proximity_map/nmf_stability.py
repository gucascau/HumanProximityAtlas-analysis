#!/usr/bin/env python3
"""Stability of the proximity map (NMF, proximity_map.py) - Extended Data panel.

The NMF start (nndsvda) is close to deterministic, so refits with a new seed on the same data are near-identical and
say little. Stability is therefore tested by perturbing the data: refits on a random 80 % of bait genes (as in
proximity_map.py's bootstrap), each with its own seed.
 a  Choice of k: for k = 10..40, N_BOOT_K bait-resampled refits -> prey x prey consensus matrix (fraction of refits
    in which two preys share a component, among refits containing both; Monti et al. 2003) -> cophenetic correlation
    of its average-linkage tree (Brunet et al. 2004; 1 = perfectly stable partition). Also the mean ARI of the refits
    to the full-data fit, and cross-fitted UniProt agreement of the full-data fit.
 b  Neighbourhood recovery at K_DEFAULT: N_BOOT refits; each refit's components are matched 1:1 to the full-data
    components (Hungarian, cosine of prey weights over the preys in both); a neighbourhood is recovered when its match
    has cosine >= COS_OK. Recovery rate and median cosine per neighbourhood.
 c  Protein-level stability: per prey, the fraction of refits in which it falls in the matched component (component
    stability) and in which its predicted coarse compartment is unchanged (compartment stability), by confidence tier.
 d  Robustness to the atlas rebuild: map from the previous atlas (partial_mnar results without the method vote,
    archived in archive/2026-11-13_integrated_pre_robust/) vs the current map - same predicted compartment for proteins in both, by tier; and the
    cosine of each old neighbourhood to its best 1:1 match in the new map.
 e  Consensus NMF: the K_DEFAULT consensus matrix from b cut into K_DEFAULT clusters (average linkage), compared with
    the single full-data fit (ARI; UniProt cross-fitted and HPA agreement of the predicted compartments).
Output: Results/BaitInteractomes/integrated/proximity_map/stability/*.tsv, summary.txt;
        Results/BaitInteractomes/figures/figED_nmf_stability.{pdf,png}
Usage: python3 nmf_stability.py   (full analysis)  |  python3 nmf_stability.py plot   (redraw figure only)
"""
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.cluster.hierarchy import cophenet, fcluster, linkage  # noqa: E402
from scipy.optimize import linear_sum_assignment  # noqa: E402
from scipy.spatial.distance import squareform  # noqa: E402
from sklearn.metrics import adjusted_rand_score  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pm", f"{HERE}/proximity_map.py")
pm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pm)
spec = importlib.util.spec_from_file_location("fig", f"{HERE}/../figures/panels/plot_fig_proximity_map.py")
fg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fg)

OUT = f"{pm.OUT}/stability"
FIG = f"{pm.B}/Results/BaitInteractomes/figures"
OLD = f"{pm.B}/Results/BaitInteractomes/archive/2026-11-13_integrated_pre_robust/proximity_map"   # previous atlas (2026-11-09, no vote)
KS = [10, 15, 20, 25, 30, 35, 40]
N_BOOT_K, N_BOOT, COS_OK, FRAC = 30, 100, 0.7, 0.8
K = pm.K_DEFAULT
INK, INK2, MUTED = fg.INK, fg.INK2, fg.MUTED
C1, C2, GREY = "#2a78d6", "#eb6834", "#b4b2a9"


def boot_fit(m, k, b, rng):
    cols = rng.choice(m.shape[1], int(FRAC * m.shape[1]), replace=False)
    mb = m.iloc[:, cols]
    keep = (mb.values > 0).sum(axis=1) > 0
    mb = mb[keep]
    mb = mb.div(mb.max(axis=1), axis=0)
    W, _, _, a, _ = pm.fit(mb, k, seed=1000 + b)
    return keep, a, W


def consensus(m, k, n_boot, seed, ref_assign=None, ref_W=None, sets=None):
    """Co-clustering consensus over bait-resampled refits (+ per-refit matching to the reference if given)."""
    n = m.shape[0]
    co = np.zeros((n, n), dtype=np.float32)
    tog = np.zeros((n, n), dtype=np.float32)
    rng = np.random.default_rng(seed)
    aris, cos_rec, same_comp, same_cmpt, present = [], [], np.zeros(n), np.zeros(n), np.zeros(n)
    preys = list(m.index)
    if ref_assign is not None:
        ref_names = pm.component_compartment(ref_assign, sets, preys)
        ref_cmpt = np.array([ref_names.get(a) for a in ref_assign], dtype=object)
    for b in range(n_boot):
        keep, a, W = boot_fit(m, k, b, rng)
        idx = np.where(keep)[0]
        A = np.zeros((len(idx), k), dtype=np.float32)
        A[np.arange(len(idx)), a] = 1
        co[np.ix_(idx, idx)] += A @ A.T
        tog[np.ix_(idx, idx)] += 1
        if ref_assign is not None:
            aris.append(adjusted_rand_score(ref_assign[idx], a))
            R = ref_W[idx] / np.maximum(np.linalg.norm(ref_W[idx], axis=0), 1e-12)
            Q = W / np.maximum(np.linalg.norm(W, axis=0), 1e-12)
            S = R.T @ Q
            r, c = linear_sum_assignment(-S)
            match = dict(zip(r, c))
            cos_rec.append([S[i, match[i]] for i in range(k)])
            same_comp[idx] += np.array([match[ref_assign[i]] == a[j] for j, i in enumerate(idx)])
            bnames = pm.component_compartment(a, sets, [preys[i] for i in idx])
            same_cmpt[idx] += np.array([bnames.get(a[j]) == ref_cmpt[i] for j, i in enumerate(idx)])
            present[idx] += 1
    C = np.divide(co, tog, out=np.zeros_like(co), where=tog > 0)
    np.fill_diagonal(C, 1)
    extra = dict(aris=np.array(aris), cos=np.array(cos_rec),
                 comp_stab=np.divide(same_comp, present, out=np.full(n, np.nan), where=present > 0),
                 cmpt_stab=np.divide(same_cmpt, present, out=np.full(n, np.nan), where=present > 0))
    return C, extra


def cophenetic(C):
    D = squareform(1 - C, checks=False).astype(np.float64)
    Z = linkage(D, method="average")
    return float(cophenet(Z, D)[0]), Z


def accuracy(assign, preys, up_sets, hpa_sets):
    names = pm.component_compartment(assign, up_sets, preys)
    pred = np.array([names.get(a) for a in assign], dtype=object)
    cf = pm.cross_fitted_uniprot(assign, up_sets, preys)
    return pm.agreement(cf, up_sets, preys)[0], pm.agreement(pred, hpa_sets, preys)[0]


def match_versions():
    old = pd.read_csv(f"{OLD}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    new = pd.read_csv(f"{pm.OUT}/nmf_prey_weights.tsv.gz", sep="\t", index_col=0)
    p = old.index.intersection(new.index)
    A = old.loc[p].values / np.linalg.norm(old.loc[p].values, axis=0)
    Bm = new.loc[p].values / np.linalg.norm(new.loc[p].values, axis=0)
    S = A.T @ Bm
    r, c = linear_sum_assignment(-S)
    on = pd.read_csv(f"{OLD}/nmf_components.tsv", sep="\t").set_index("component")
    nn = pd.read_csv(f"{pm.OUT}/nmf_components.tsv", sep="\t").set_index("component")
    rows = [dict(old_component=i + 1, old_neighbourhood=on.neighbourhood.get(i + 1, ""), new_component=j + 1,
                 new_neighbourhood=nn.neighbourhood.get(j + 1, ""), cosine=S[i, j]) for i, j in zip(r, c)]
    po = pd.read_csv(f"{OLD}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    pn = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    bad = {pm.NO_PRED, "Unassigned", "No prediction"}
    j = pn[["predicted_compartment", "confidence"]].join(po[["predicted_compartment"]], rsuffix="_old", how="inner")
    j = j[~j.predicted_compartment.isin(bad) & ~j.predicted_compartment_old.isin(bad)
          & j.predicted_compartment.notna() & j.predicted_compartment_old.notna()]
    j["same"] = j.predicted_compartment == j.predicted_compartment_old
    return pd.DataFrame(rows).sort_values("cosine", ascending=False), j


def main():
    os.makedirs(OUT, exist_ok=True)
    m, _, _, _ = pm.load_matrix()
    up, hpa, _ = pm.load_annotations()
    preys = list(m.index)
    up_sets = {p: pm.coarse_set(up.cc_text.get(p)) for p in preys}
    hpa_sets = {p: pm.coarse_set(hpa.text.get(p)) for p in preys}
    print(f"matrix {m.shape[0]} preys x {m.shape[1]} bait genes", flush=True)
    lines = [f"matrix: {m.shape[0]} preys x {m.shape[1]} bait genes; refits on {FRAC:.0%} of bait genes"]

    # a  k selection
    krows = []
    for k in KS:
        W, _, _, ref, _ = pm.fit(m, k)
        C, ex = consensus(m, k, N_BOOT_K, seed=k, ref_assign=ref, ref_W=W, sets=up_sets)
        coph, _ = cophenetic(C)
        upa, hpaa = accuracy(ref, preys, up_sets, hpa_sets)
        krows.append(dict(k=k, cophenetic=coph, ARI_to_full_mean=ex["aris"].mean(),
                          compartment_stability_median=np.nanmedian(ex["cmpt_stab"]),
                          uniprot_crossfit=upa, hpa=hpaa))
        print(krows[-1], flush=True)
    kt = pd.DataFrame(krows)
    kt.to_csv(f"{OUT}/k_consensus.tsv", sep="\t", index=False)
    lines.append("a. k selection (cophenetic correlation of the consensus matrix, ARI of refits to full fit, "
                 "UniProt agreement):\n" + kt.round(3).to_string(index=False))

    # b, c  K_DEFAULT
    W, _, _, ref, _ = pm.fit(m, K)
    C, ex = consensus(m, K, N_BOOT, seed=7, ref_assign=ref, ref_W=W, sets=up_sets)
    comps = pd.read_csv(f"{pm.OUT}/nmf_components.tsv", sep="\t")
    rec = comps[["component", "neighbourhood", "compartment", "n_preys"]].copy()
    rec["recovery_rate"] = (ex["cos"] >= COS_OK).mean(axis=0)
    rec["median_cosine"] = np.median(ex["cos"], axis=0)
    rec.to_csv(f"{OUT}/component_recovery.tsv", sep="\t", index=False)
    pred = pd.read_csv(f"{pm.OUT}/protein_localization_predictions.tsv", sep="\t").set_index("protein")
    ps = pd.DataFrame(dict(protein=preys, component=ref + 1, component_stability=ex["comp_stab"],
                           compartment_stability=ex["cmpt_stab"]))
    ps["confidence"] = ps.protein.map(pred.confidence)
    ps.to_csv(f"{OUT}/prey_stability.tsv", sep="\t", index=False)
    lines.append(f"\nb. K = {K}, {N_BOOT} refits: ARI to full fit median {np.median(ex['aris']):.2f}; neighbourhoods "
                 f"recovered (cosine >= {COS_OK}) in >= 90 % of refits: {(rec.recovery_rate >= 0.9).sum()}/{K}, "
                 f">= 50 %: {(rec.recovery_rate >= 0.5).sum()}/{K}")
    lines.append(rec.round(2).to_string(index=False))
    tier = ps.groupby("confidence")[["component_stability", "compartment_stability"]].median()
    lines.append("\nc. per-protein stability (median fraction of refits), by confidence:\n" + tier.round(2).to_string())
    lines.append(f"   all proteins: component {ps.component_stability.median():.2f}, "
                 f"compartment {ps.compartment_stability.median():.2f}")

    # d  old vs new atlas
    vm, vj = match_versions()
    vm.to_csv(f"{OUT}/version_component_match.tsv", sep="\t", index=False)
    vt = vj.groupby("confidence").same.agg(["mean", "size"])
    vj.to_csv(f"{OUT}/version_compartment_agreement.tsv", sep="\t")
    lines.append(f"\nd. earlier atlas vs current: neighbourhoods matched with cosine >= 0.8: {(vm.cosine >= 0.8).sum()}/20; "
                 f"same predicted compartment for {vj.same.mean():.1%} of {len(vj)} proteins in both maps\n"
                 + vt.round(3).to_string())

    # e  consensus partition
    _, Z = cophenetic(C)
    cons = fcluster(Z, t=K, criterion="maxclust") - 1
    up_s, hpa_s = accuracy(ref, preys, up_sets, hpa_sets)
    up_c, hpa_c = accuracy(cons, preys, up_sets, hpa_sets)
    et = pd.DataFrame([dict(partition="single NMF fit (map)", n_clusters=len(set(ref)), uniprot_crossfit=up_s, hpa=hpa_s),
                       dict(partition="consensus NMF", n_clusters=len(set(cons)), uniprot_crossfit=up_c, hpa=hpa_c)])
    et["ARI_to_map"] = [1.0, adjusted_rand_score(ref, cons)]
    et.to_csv(f"{OUT}/consensus_vs_single.tsv", sep="\t", index=False)
    pd.DataFrame(dict(protein=preys, map_component=ref + 1, consensus_cluster=cons + 1)).to_csv(
        f"{OUT}/consensus_partition.tsv", sep="\t", index=False)
    sizes = np.bincount(cons)
    lines.append(f"\ne. consensus NMF ({N_BOOT} refits, average linkage, {K} clusters; sizes {sorted(sizes)[::-1][:5]}..."
                 f"{sorted(sizes)[:3]}):\n" + et.round(3).to_string(index=False))
    txt = "\n".join(lines)
    open(f"{OUT}/summary.txt", "w").write(txt + "\n")
    print(txt)
    plot(kt, rec, ps, vm, vj, et)


def clean(ax):
    fg.clean(ax)
    ax.grid(axis="y", color="#e6e5e0", linewidth=0.4)
    ax.set_axisbelow(True)


def plot(kt, rec, ps, vm, vj, et):
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.2, 9.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1.7, 1], hspace=0.55, wspace=0.5)
    tl = dict(loc="left", fontsize=7, color=INK)

    # a  k selection: two single-axis panels (no dual axis)
    gsa = gs[0, 0:2].subgridspec(1, 2, wspace=0.35)
    for j, (col, lab, ttl) in enumerate([("cophenetic", "Cophenetic correlation", "a  Consensus stability vs k"),
                                         ("uniprot_crossfit", "Agreement with UniProt", "   Accuracy vs k")]):
        ax = fig.add_subplot(gsa[j])
        ax.plot(kt.k, kt[col], color=C1, lw=2, marker="o", ms=4, mec="white", mew=0.8)
        ax.axvline(K, color=MUTED, lw=0.6, ls="--")
        ax.set_xticks(KS)
        ax.set_xlabel("Number of neighbourhoods (k)", fontsize=6, color=INK2)
        ax.set_ylabel(lab, fontsize=6, color=INK2)
        ax.set_title(ttl, **tl)
        clean(ax)
        if j == 0:
            ax.text(K + 0.6, ax.get_ylim()[1], "k used", fontsize=5.3, color=INK2, va="top")

    # c  protein-level stability by tier
    ax = fig.add_subplot(gs[0, 2])
    tiers = ["High", "Medium", "Low"]
    t = ps.groupby("confidence")[["component_stability", "compartment_stability"]].median().reindex(tiers)
    x = np.arange(len(tiers))
    for off, col, c, lab in [(-0.19, "component_stability", GREY, "Same neighbourhood"),
                             (0.19, "compartment_stability", C1, "Same compartment")]:
        ax.bar(x + off, t[col] * 100, width=0.36, color=c, label=lab, edgecolor="white", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(tiers, fontsize=5.8)
    ax.set_ylim(0, 128)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Median % of refits", fontsize=6, color=INK2)
    ax.legend(fontsize=5.2, frameon=False, loc="upper center", ncol=2, handlelength=1.2, columnspacing=0.8)
    ax.set_title("c  Protein-level stability", **tl)
    clean(ax)

    # b  neighbourhood recovery (horizontal bars, names on the y axis)
    ax = fig.add_subplot(gs[1, :])
    r = rec.sort_values("recovery_rate", ascending=True).reset_index(drop=True)
    colors = [fg.COL.get(fg.DISPLAY.get(c, c), GREY) for c in r.compartment]
    y = np.arange(len(r))
    ax.barh(y, r.recovery_rate * 100, color=colors, height=0.7, edgecolor="white", linewidth=0.8)
    for i, v in enumerate(r.median_cosine):
        ax.text(r.recovery_rate[i] * 100 + 1, i, f"{v:.2f}", va="center", fontsize=4.8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{n}  ({c})" for c, n in zip(r.component, r.neighbourhood)], fontsize=5.4)
    ax.set_xlim(0, 108)
    ax.set_xlabel(f"% of refits in which the neighbourhood is recovered (cosine ≥ {COS_OK}); "
                  "number at bar end: median cosine to the map", fontsize=6, color=INK2)
    ax.set_title(f"b  Neighbourhood recovery in {N_BOOT} refits on {FRAC:.0%} of baits", **tl)
    seen = list(dict.fromkeys(fg.DISPLAY.get(c, c) for c in r.compartment))[::-1]
    ax.legend([Patch(color=fg.COL.get(s, GREY)) for s in seen], seen, fontsize=5, frameon=False, ncol=1,
              loc="lower right", title="Compartment", title_fontsize=5.4, handlelength=1.2)
    fg.clean(ax)
    ax.grid(axis="x", color="#e6e5e0", linewidth=0.4)
    ax.set_axisbelow(True)

    # d  earlier atlas vs current
    ax = fig.add_subplot(gs[2, 0])
    vt = vj.groupby("confidence").same.mean().reindex(tiers)
    ax.bar(np.arange(3), vt * 100, color=C1, width=0.6, edgecolor="white", linewidth=0.8)
    for i, v in enumerate(vt):
        ax.text(i, v * 100 + 2, f"{v:.0%}", ha="center", fontsize=5.3, color=INK2)
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(tiers, fontsize=5.8)
    ax.set_ylim(0, 110)
    ax.set_ylabel("Same compartment (% of proteins)", fontsize=6, color=INK2)
    ax.set_title("d  Earlier vs current atlas", **tl)
    clean(ax)
    ax = fig.add_subplot(gs[2, 1])
    v = vm.sort_values("cosine", ascending=False).reset_index(drop=True)
    ax.bar(np.arange(len(v)), v.cosine, color=[C1 if c >= 0.8 else GREY for c in v.cosine], width=0.72,
           edgecolor="white", linewidth=0.6)
    ax.axhline(0.8, color=MUTED, lw=0.6, ls="--")
    ax.set_xticks([])
    ax.set_xlabel("Earlier-atlas neighbourhoods (sorted)", fontsize=6, color=INK2)
    ax.set_ylabel("Cosine to best match", fontsize=6, color=INK2)
    ax.set_ylim(0, 1.05)
    ax.set_title(f"   {(v.cosine >= 0.8).sum()} of 20 matched (cosine ≥ 0.8)", **tl)
    clean(ax)

    # e  consensus vs single fit
    ax = fig.add_subplot(gs[2, 2])
    x = np.arange(2)
    for off, col, c, lab in [(-0.19, "uniprot_crossfit", C1, "UniProt"), (0.19, "hpa", C2, "HPA imaging")]:
        ax.bar(x + off, et[col] * 100, width=0.36, color=c, label=lab, edgecolor="white", linewidth=0.8)
        for i, val in enumerate(et[col]):
            ax.text(i + off, val * 100 + 1.5, f"{val:.0%}", ha="center", fontsize=4.8, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels(["Single fit\n(map)", f"Consensus\n(ARI {et.ARI_to_map[1]:.2f})"], fontsize=5.6)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Agreement (% of proteins)", fontsize=6, color=INK2)
    ax.legend(fontsize=5.2, frameon=False, loc="upper center", ncol=2, handlelength=1.2)
    ax.set_title("e  Consensus NMF", **tl)
    clean(ax)
    for f in ("pdf", "png"):
        fig.savefig(f"{FIG}/figED_nmf_stability.{f}", dpi=300, bbox_inches="tight")
    print(f"figure: {FIG}/figED_nmf_stability.pdf/.png")


def replot():
    """Redraw the figure from the saved tables (python3 nmf_stability.py plot)."""
    r = lambda f: pd.read_csv(f"{OUT}/{f}", sep="\t")
    vj = pd.read_csv(f"{OUT}/version_compartment_agreement.tsv", sep="\t")
    plot(r("k_consensus.tsv"), r("component_recovery.tsv"), r("prey_stability.tsv"),
         r("version_component_match.tsv"), vj, r("consensus_vs_single.tsv"))


if __name__ == "__main__":
    import sys
    replot() if sys.argv[1:] == ["plot"] else main()
