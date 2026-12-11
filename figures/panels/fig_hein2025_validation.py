#!/usr/bin/env python
"""Draft Extended Data figure: the proximity atlas against HEK293T organelle-IP proteomics and coronavirus-induced
relocalisation (Hein, Peng et al., Cell 2025). Nature Methods style; numbers and tests are in the legend.

 a  agreement with the organelle-IP compartment labels by atlas confidence; UniProt on the same proteins
 b  same-neighbourhood pairs have similar organelle-IP profiles: AUROC (CORUM complexes = positive control)
 c  proteins without a UniProt location: agreement with the organelle-IP label vs label-permutation chance
 d  proteins that relocate on OC43 infection (High/Medium atlas confidence): destination in the atlas top / top two /
    runner-up neighbourhood, and in the locations listed by UniProt, HPA and the Human Cell Map, vs expected
    (destinations permuted among movers with the same origin)
 e  destination in the atlas top two, by atlas confidence
Inputs: hein2025_validation.py outputs (A1, A2, A3 tables), atlas predictions, bioRxiv Supplementary Table 7
Output: Results/BaitInteractomes/figures/ED_hein2025_validation.{pdf,png} + _source_data.xlsx + _stats.tsv
Usage: python -I fig_hein2025_validation.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import importlib.util
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
B = _HPA_ROOT
sys.path.insert(0, HERE)
import hein2025_validation as hv  # noqa: E402
from proximity_map import coarse_set  # noqa: E402

spec = importlib.util.spec_from_file_location("ed", f"{_CODE}/figures/extended_data/ed1_ed2_collection_calibration.py")
ed = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ed)
NAVY, INK, INK2, MM, KEY = ed.NM_NAVY, ed.NM_INK, ed.NM_INK2, ed.MM, ed.KEY
GREY, GREY_D = "#bdbcb6", "#8a8983"
FIG = f"{B}/Results/BaitInteractomes/figures"
RNG = np.random.default_rng(7)
NPERM = 10000


def fold(c):
    return hv.ATLAS2LOWRES.get(c, hv.UP2COARSE.get(c, c))


def movers(atlas, inf, confidences, confirmed=True):
    """Infection hits that change coarse compartment. confirmed: keep only proteins whose pre-infection compartment
    agrees with the authors' independent baseline map (graph annotation), so that an unstable uninfected call is not
    counted as a relocation."""
    d = atlas.join(inf, how="inner")
    d = d[d.confidence.isin(confidences) & d.infection_hit.astype(bool)].copy()
    d["from"] = d.low_resolution_annotation_uninfected.map(hv.LOWRES2COARSE)
    d["to"] = d.low_resolution_annotation_infected.map(hv.LOWRES2COARSE)
    d = d[d["from"].notna() & d["to"].notna() & (d["from"] != d["to"])].copy()
    if confirmed:
        base = d.graph_localization_annotation.map(hv.HEIN2COARSE).map(lambda c: fold(c) if isinstance(c, str) else None)
        d = d[base == d["from"]].copy()
    d["top"] = d.predicted_compartment.map(fold)
    d["run"] = d.runner.map(lambda c: fold(c) if isinstance(c, str) else None)
    d["ref_UniProt"] = d.uniprot_coarse.map(lambda s: {fold(x) for x in hv.up_classes(s)})
    d["ref_HPA"] = d.HPA_location.map(lambda s: {fold(x) for x in coarse_set(s)})
    d["ref_HCM"] = d.HCM_localization.map(lambda s: {fold(x) for x in coarse_set(s)})
    return d[d.run.notna()]


def perm_test(d, hit):
    """observed and expected rate of hit(d, destinations); destinations shuffled within origin class."""
    obs = hit(d, d.to.values).mean()
    groups = [np.where(d["from"].values == f)[0] for f in d["from"].unique()]
    to = d.to.values.copy()
    null = np.empty(NPERM)
    for k in range(NPERM):
        sh = to.copy()
        for g in groups:
            sh[g] = to[RNG.permutation(g)]
        null[k] = hit(d, sh).mean()
    return obs, null.mean(), (1 + (null >= obs).sum()) / (NPERM + 1)


def in_ref(col):
    return lambda d, to: np.array([t in r for t, r in zip(to, d[col].values)])


TESTS = [("Atlas top", lambda d, to: to == d.top.values),
         ("Atlas top two", lambda d, to: (to == d.top.values) | (to == d.run.values)),
         ("Atlas runner-up", lambda d, to: to == d.run.values),
         ("UniProt locations", in_ref("ref_UniProt")),
         ("HPA locations", in_ref("ref_HPA")),
         ("Human Cell Map", in_ref("ref_HCM"))]


def main():
    atlas = pd.read_csv(hv.ATLAS, sep="\t").drop_duplicates("protein").set_index("protein")
    comp_of = dict(zip(atlas.component.astype(str), atlas.predicted_compartment))
    atlas["runner"] = atlas.second_component.map(lambda k: comp_of.get(str(int(k))) if pd.notna(k) else None)
    inf = pd.read_excel(f"{hv.SUPPL}/media-7.xlsx", sheet_name="infection_data").rename(columns={"Unnamed: 1": "gene"})
    inf = inf.drop_duplicates("gene", keep=False).set_index("gene")
    a1 = pd.read_csv(f"{hv.OUT}/A1_agreement_with_Hein_labels.tsv", sep="\t").set_index("atlas_confidence")
    a2 = pd.read_csv(f"{hv.OUT}/A2_pair_similarity.tsv", sep="\t")
    a3 = pd.read_csv(f"{hv.OUT}/A3_atlas_vs_uniprot.tsv", sep="\t")

    stats = []
    # c: unannotated proteins, by confidence, vs label-permutation chance
    un = a3[(a3.type == "no_UniProt_location") & a3.Hein_label.notna()]
    c_rows = []
    for tier, s in [("High", un[un.confidence == "High"]), ("Medium", un[un.confidence == "Medium"]),
                    ("High + Medium", un)]:
        obs = (s.Hein_label == s.atlas).mean()
        null = np.array([(RNG.permutation(s.Hein_label.values) == s.atlas.values).mean() for _ in range(NPERM)])
        p = (1 + (null >= obs).sum()) / (NPERM + 1)
        c_rows.append(dict(tier=tier, n=len(s), observed=obs, expected=null.mean(), P=p))
        stats.append(dict(panel="c", test=f"unannotated, {tier}", n=len(s), observed=obs, expected=null.mean(), P=p))
    c_df = pd.DataFrame(c_rows).set_index("tier")

    # d: confirmed relocations, all atlas confidence levels
    mv = movers(atlas, inf, ["High", "Medium", "Low"])
    d_rows = []
    for name, hit in TESTS:
        o, e, p = perm_test(mv, hit)
        d_rows.append(dict(test=name, n=len(mv), observed=o, expected=e, P=p))
        stats.append(dict(panel="d", test=name, n=len(mv), observed=o, expected=e, P=p))
    d_df = pd.DataFrame(d_rows).set_index("test")
    origin_top = (mv["from"] == mv.top).mean()
    stats.append(dict(panel="d", test="origin = atlas top", n=len(mv), observed=origin_top))

    # e: top two by confidence
    e_rows = []
    for tier, conf in [("High", ["High"]), ("Medium", ["Medium"]), ("Low", ["Low"]),
                       ("All", ["High", "Medium", "Low"])]:
        m = movers(atlas, inf, conf)
        o, e, p = perm_test(m, TESTS[1][1])
        e_rows.append(dict(tier=tier, n=len(m), observed=o, expected=e, P=p))
        stats.append(dict(panel="e", test=f"top two, {tier}", n=len(m), observed=o, expected=e, P=p))
    e_df = pd.DataFrame(e_rows).set_index("tier")
    pd.DataFrame(stats).to_csv(f"{FIG}/ED_hein2025_validation_stats.tsv", sep="\t", index=False)
    print(pd.DataFrame(stats).round(4).to_string(index=False))

    EXP = Line2D([], [], color=INK, lw=1.0, label="Expected (permuted)")
    with plt.rc_context():
        ed.nm_rc()
        fig = plt.figure(figsize=(183 * MM, 118 * MM))
        gs = fig.add_gridspec(2, 3, hspace=0.75, wspace=0.75, left=0.075, right=0.985, top=0.9, bottom=0.1,
                              width_ratios=[1, 1.1, 1.0])

        # a  agreement by confidence
        axa = ax = fig.add_subplot(gs[0, 0])
        tiers = ["High", "Medium", "Low"]
        x = np.arange(len(tiers))
        ax.bar(x - 0.19, a1.loc[tiers, "atlas_agrees_Hein_pct_same_set"], 0.36, color=NAVY[3], lw=0, label="Atlas")
        ax.bar(x + 0.19, a1.loc[tiers, "UniProt_agrees_Hein_pct"], 0.36, color=GREY, lw=0, label="UniProt")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{t}\n(n = {int(a1.loc[t, 'n_also_UniProt']):,})" for t in tiers])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Agreement with organelle-IP label (%)")
        ax.set_xlabel("Atlas confidence")
        ax.legend(**{**KEY, "ncol": 2})
        ed.nm_style(ax)

        # b  pair similarity AUROC
        axb = ax = fig.add_subplot(gs[0, 1])
        rows = [("CORUM complexes", a2[a2.labels.str.startswith("CORUM")].AUROC.iloc[0], GREY_D),
                ("Atlas neighbourhood", a2[(a2.labels == "atlas_component")].AUROC.iloc[0], NAVY[3]),
                ("Atlas compartment", a2[(a2.labels == "atlas_compartment") &
                                         (a2.gene_set == "single UniProt class")].AUROC.iloc[0], NAVY[2]),
                ("UniProt compartment", a2[a2.labels == "uniprot_compartment"].AUROC.iloc[0], GREY)]
        y = np.arange(len(rows))[::-1]
        ax.barh(y, [r[1] - 0.5 for r in rows], left=0.5, color=[r[2] for r in rows], height=0.62, lw=0)
        for yi, r in zip(y, rows):
            ax.text(r[1] + 0.008, yi, f"{r[1]:.2f}", va="center", fontsize=5.5, color=INK)
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows])
        ax.set_xlim(0.5, 0.9)
        ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
        ax.set_xlabel("Same-group pairs: AUROC of\norganelle-IP profile similarity")
        ed.nm_style(ax)

        # c  unannotated proteins
        axc = ax = fig.add_subplot(gs[0, 2])
        t3 = ["High", "Medium", "High + Medium"]
        x = np.arange(len(t3))
        ax.bar(x, 100 * c_df.loc[t3, "observed"], 0.6, color=[NAVY[3], NAVY[2], NAVY[3]], lw=0)
        ax.scatter(x, 100 * c_df.loc[t3, "expected"], marker="_", s=110, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{'Both' if '+' in t else t}\n({int(c_df.loc[t, 'n'])})" for t in t3])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Agreement with organelle-IP label (%)")
        ax.set_xlabel("Atlas confidence (n), no UniProt location")
        ax.legend(handles=[EXP], **{**KEY, "ncol": 1})
        ed.nm_style(ax)

        # d  movers: destination predicted
        axd = ax = fig.add_subplot(gs[1, 0:2])
        names = [n for n, _ in TESTS]
        x = np.arange(len(names))
        cols = [NAVY[3], NAVY[3], NAVY[2], GREY, GREY, GREY]
        ax.bar(x, 100 * d_df.loc[names, "observed"], 0.6, color=cols, lw=0)
        ax.scatter(x, 100 * d_df.loc[names, "expected"], marker="_", s=150, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(names)
        ax.set_ylim(0, 100)
        ax.set_xlim(-0.6, len(names) - 0.4)
        ax.set_ylabel(f"Confirmed relocations whose\ndestination is predicted (%; n = {len(mv)})")
        ax.legend(handles=[Patch(color=NAVY[3], lw=0, label="Atlas"), Patch(color=GREY, lw=0, label="Reference"),
                           EXP], **{**KEY, "ncol": 3})
        ed.nm_style(ax)

        # e  by confidence
        axe = ax = fig.add_subplot(gs[1, 2])
        t4 = ["High", "Medium", "Low", "All"]
        x = np.arange(len(t4))
        ax.bar(x, 100 * e_df.loc[t4, "observed"], 0.6, color=[NAVY[3], NAVY[2], NAVY[1], GREY_D], lw=0)
        ax.scatter(x, 100 * e_df.loc[t4, "expected"], marker="_", s=110, color=INK, lw=1.0, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{t}\n({int(e_df.loc[t, 'n'])})" for t in t4])
        ax.set_ylim(0, 100)
        ax.set_ylabel("Destination in atlas top two (%)")
        ax.set_xlabel("Atlas confidence (n relocating)")
        ax.legend(handles=[EXP], **{**KEY, "ncol": 1})
        ed.nm_style(ax)

        for axx, letter, dx in [(axa, "a", -0.06), (axb, "b", -0.125), (axc, "c", -0.06), (axd, "d", -0.06),
                                (axe, "e", -0.06)]:
            bb = axx.get_position()
            fig.text(bb.x0 + dx, bb.y1 + 0.065, letter, fontsize=8, fontweight="bold", va="bottom")
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/ED_hein2025_validation.{ext}", dpi=300)
        plt.close(fig)

    with pd.ExcelWriter(f"{FIG}/ED_hein2025_validation_source_data.xlsx") as xw:
        a1.to_excel(xw, sheet_name="a_agreement")
        a2.to_excel(xw, sheet_name="b_pairs", index=False)
        c_df.to_excel(xw, sheet_name="c_unannotated")
        d_df.to_excel(xw, sheet_name="d_destination")
        e_df.to_excel(xw, sheet_name="e_by_confidence")
        mv[["predicted_compartment", "confidence", "runner", "from", "to", "subcellular_remodeling_score",
            "uniprot_coarse", "HPA_location", "HCM_localization"]].to_excel(xw, sheet_name="d_movers")
    print(f"{FIG}/ED_hein2025_validation.pdf")


if __name__ == "__main__":
    main()
