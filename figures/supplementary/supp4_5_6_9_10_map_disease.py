#!/usr/bin/env python3
"""Supplementary Figures 4-8 for the proximity map and disease analyses (main Fig. 5), drawn from the analysis tables
in the Nature Methods style of Figs 2-5 (figures/nm_style.py): 183 mm wide, Arial 5-7 pt, bold lowercase
letters outside the plots, no in-panel titles; compartment colours (Okabe-Ito) as in Fig. 5a.
Replaces the drawing in supp_map_figures.py / ed_map_construction.py / the plot() functions of
disease_neighbourhood_enrichment.py and disease_candidate_prediction.py for these pages (those still write the tables).

SuppFig_map_neighbourhoods  the 20 neighbourhoods: size, top GO cellular-component term, top proteins and baits,
                            recovery in refits on 80% of baits
SuppFig_map_examples        a,b example assignments of poorly characterised proteins, localized (a) or not (b) by the
                            Human Cell Map
SuppFig_map_construction    a choice of k; b recovery of each neighbourhood; c protein-level stability by confidence tier;
                            d agreement by subset (High + Medium) with permuted baselines
SuppFig_disease_enrichment  disease gene sets x neighbourhoods (log2 odds ratio; dot = significant after adjustment)
SuppFig_disease_prediction  a ROC AUC per Mendelian disease group vs neighbourhood-only, bait-count and matched random
                            sets; b ROC curves, examples; c ClinVar pathogenic genes outside the OMIM training set among
                            top candidates; d top candidates outside known disease complexes
Usage: python3 supp_map_nm.py     Output: Results/BaitInteractomes/figures/SuppFig_{map,disease}_*.{pdf,png},
                                          *_panels/, *_source_data.xlsx
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

B = _HPA_ROOT
S = f"{_CODE}"
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
DIS = f"{B}/Results/BaitInteractomes/integrated/disease"
FIG = f"{B}/Results/BaitInteractomes/figures"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


nm = _load("nm_style", f"{_CODE}/figures/nm_style.py")
sys.path.insert(0, S)
emc = _load("ed_map_construction", f"{S}/figures/panels/ed_map_construction.py")       # agreement + permutation baseline
smf = _load("supp_map_figures", f"{S}/figures/panels/supp_map_figures.py")             # example protein lists
INK, INK2, GREY, GREY_D = nm.INK, nm.INK2, nm.GREY, nm.GREY_D
DARK, MID, LIGHT = nm.NAVY[3], nm.NAVY[2], nm.NAVY[1]
NOPRED = "#d3d1c7"
CCOL = {"Mitochondrion": "#CC79A7", "ER / nuclear envelope": "#009E73", "Plasma membrane / junction": "#D55E00",
        "Cytoskeleton / centrosome": "#DDCC77", "Cytosol / RNA granules": "#E69F00", "Nucleus": "#0072B2",
        "Nucleolus": "#56B4E9", "Golgi / endolysosome": "#882255"}
CNAME = {"Golgi": "Golgi / endolysosome", "Endosome / lysosome / vesicle": "Golgi / endolysosome", "No prediction (low specificity)": "No prediction"}
REFS = [("UniProt", "agrees_uniprot", "uniprot_coarse", DARK),
        ("HPA (E/S)", "agrees_HPA_enhanced_supported", "HPA_location", MID),
        ("Human Cell Map", "agrees_HCM", "HCM_localization", LIGHT)]
DIV = LinearSegmentedColormap.from_list("div", [nm.NAVY[3], "#7d95b3", "#f1f0ec", "#eba071", "#D55E00"])
DZ = {"Bone marrow failure / ribosomopathy": "Bone-marrow failure / ribosomopathy",
      "Congenital disorder of glycosylation": "Congenital disorder of glycosylation",
      "Charcot-Marie-Tooth / neuropathy": "Charcot–Marie–Tooth / neuropathy",
      "ALS / frontotemporal dementia": "ALS / frontotemporal dementia",
      "Intellectual disability (NDD)": "Intellectual disability",
      "CGC tumour suppressor": "Tumour suppressors (CGC)"}
ROC_PICK = ["Mitochondrial disease", "Ciliopathy", "Bone marrow failure / ribosomopathy",
            "Congenital disorder of glycosylation"]
ROC_COL = ["#CC79A7", "#0072B2", "#E69F00", "#009E73"]
CAND = ["Mitochondrial disease", "Ciliopathy", "CGC tumour suppressor"]
N_CAND = 6


def short_list(s, n, maxc):
    """First n names of a comma-separated list, fewer if the text would exceed maxc characters."""
    out = []
    for x in str(s).split(", ")[:n]:
        if out and len(", ".join(out + [x])) > maxc:
            break
        out.append(x)
    return ", ".join(out)


def cname(c):
    return CNAME.get(c, c)


def ccol(c):
    return CCOL.get(cname(c), NOPRED)


def letter(fig, ax, ch, dx=-0.045, dy=0.012):
    nm.letter(fig, ax, ch, dx=dx, dy=dy)


def save(fig, name, panels=None, sheets=None):
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/{name}.{ext}", dpi=300)
    if panels:
        nm.save_panels(fig, panels, f"{FIG}/{name}_panels", name.replace("SuppFig_", "") + "_")
    if sheets:
        with pd.ExcelWriter(f"{FIG}/{name}_source_data.xlsx") as xw:
            for k, v in sheets.items():
                v.to_excel(xw, sheet_name=k[:31], index=False)
    plt.close(fig)
    print(f"written {FIG}/{name}.pdf")


def table(ax, rows, cols, widths, dot_col=None, fs=5.5, hfs=5.5, zebra=True):
    """Text table in an axis-off panel. rows: dicts; cols: [(key, header)]; widths: axis fractions."""
    ax.axis("off")
    ax.set_xlim(0, 1)
    n = len(rows)
    ax.set_ylim(n + 0.5, -0.6)
    x = np.cumsum([0] + list(widths[:-1]))
    for xi, (_, h) in zip(x, cols):
        ax.text(xi, -0.15, h, fontsize=hfs, fontweight="bold", color=INK, va="center")
    ax.plot([0, 1], [0.45, 0.45], color=nm.AXIS, lw=0.5)
    for i, r in enumerate(rows, start=1):
        if zebra and i % 2 == 0:
            ax.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=nm.BAND, lw=0, zorder=0))
        for j, ((k, _), xi) in enumerate(zip(cols, x)):
            v = str(r.get(k, ""))
            if k == dot_col:
                ax.scatter(xi + 0.005, i, s=9, color=ccol(r.get("compartment")), lw=0, zorder=3)
                ax.text(xi + 0.013, i, v, fontsize=fs, color=INK2, va="center")
            else:
                ax.text(xi, i, v, fontsize=fs, color=INK if j == 0 else INK2, va="center",
                        fontweight="bold" if j == 0 else "normal")


# ---------------------------------------------------------------------------------------------------- Supp Fig 4
def fig_neighbourhoods():
    c = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t").sort_values("component")
    rec = pd.read_csv(f"{PM}/stability/component_recovery.tsv", sep="\t").set_index("component").recovery_rate
    rows = [dict(num=str(r.component), name=r.neighbourhood.replace(" (channel baits)", ""),
                 compartment=r.compartment, n=f"{int(r.n_preys):,}",
                 go=f"{str(r.top_GO_CC).strip()} ({r.GO_P:.0e})".replace("e-0", "e-"),
                 prot=short_list(r.top_preys, 5, 40), baits=short_list(r.top_baits, 4, 32),
                 rec=f"{rec.get(r.component, np.nan) * 100:.0f}") for r in c.itertuples()]
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 112 * nm.MM))
    ax = fig.add_axes([0.01, 0.075, 0.98, 0.91])
    table(ax, rows, [("num", "#"), ("name", "Neighbourhood"), ("n", "Proteins"), ("go", "Top GO cellular component (P)"),
                     ("prot", "Top proteins"), ("baits", "Top baits"), ("rec", "Recovered (%)")],
          [0.022, 0.235, 0.05, 0.205, 0.235, 0.183, 0.07], dot_col="name", fs=5.2)
    seen = [cname(x) for x in dict.fromkeys(c.compartment)]
    hs = [Patch(color=CCOL.get(x, NOPRED), label=x) for x in dict.fromkeys(seen)]
    fig.legend(handles=hs, ncol=5, loc="lower left", bbox_to_anchor=(0.005, 0.0), fontsize=5.2, frameon=False,
               handlelength=0.8, handleheight=0.8, columnspacing=1.0, handletextpad=0.4)
    save(fig, "SuppFig_map_neighbourhoods", sheets={"neighbourhoods": pd.DataFrame(rows)})


# ---------------------------------------------------------------------------------------------------- Supp Fig 5
def fig_examples():
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t").set_index("protein")

    def rows_for(genes):
        out = []
        for g in genes:
            r = d.loc[g]
            hpa = str(r.HPA_location).rstrip(";").replace(";", ", ") if isinstance(r.HPA_location, str) else "–"
            hpa = hpa if len(hpa) <= 30 else hpa[:28] + "…"
            rel = f" ({r.HPA_reliability[0]})" if isinstance(r.HPA_reliability, str) else ""
            agree = "" if pd.isna(r.agrees_HPA) else ("yes" if r.agrees_HPA else "no")
            out.append(dict(protein=g, nb=r.component_label, compartment=r.predicted_compartment, conf=r.confidence,
                            cov=f"{int(r.n_baits_binding)} ({int(r.n_projects_binding)})", hpa=f"{hpa}{rel}",
                            agree=agree, nn=", ".join(str(r.neighbours).split(", ")[:5])))
        return out

    cols = [("protein", "Protein"), ("nb", "Neighbourhood"), ("conf", "Confidence"), ("cov", "Baits (projects)"),
            ("hpa", "HPA location (reliability)"), ("agree", "HPA agrees"), ("nn", "Nearest neighbours in the map")]
    w = [0.085, 0.215, 0.07, 0.085, 0.19, 0.065, 0.29]
    a, b = rows_for(smf.IN_HCM), rows_for(smf.NOT_HCM)
    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 112 * nm.MM))
    ax1 = fig.add_axes([0.02, 0.555, 0.97, 0.415])
    table(ax1, a, cols, w, dot_col="nb")
    ax2 = fig.add_axes([0.02, 0.035, 0.97, 0.465])
    table(ax2, b, cols, w, dot_col="nb")
    for ax, ch in ((ax1, "a"), (ax2, "b")):
        letter(fig, ax, ch, dx=-0.018, dy=-0.005)
    save(fig, "SuppFig_map_examples", panels={"a": ax1, "b": ax2},
         sheets={"a_in_HumanCellMap": pd.DataFrame(a), "b_not_in_HumanCellMap": pd.DataFrame(b)})


# ---------------------------------------------------------------------------------------------------- Supp Fig 6
def fig_construction():
    ks = pd.read_csv(f"{PM}/k_sweep.tsv", sep="\t")
    rec = pd.read_csv(f"{PM}/stability/component_recovery.tsv", sep="\t")
    ps = pd.read_csv(f"{PM}/stability/prey_stability.tsv", sep="\t")
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t")
    ni = pd.read_csv(f"{PM}/integration_gain/proteins_needing_integration.tsv", sep="\t").set_index("prey")
    nh = pd.read_csv(f"{PM}/sensitivity_without_HCM_projects/protein_localization_predictions.tsv", sep="\t")

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 150 * nm.MM))
    g = fig.add_gridspec(2, 2, left=0.075, right=0.985, top=0.965, bottom=0.12, width_ratios=[1, 2.1],
                         height_ratios=[1.15, 1], wspace=0.75, hspace=0.42)

    gt = fig.add_gridspec(2, 2, left=0.075, right=0.815, top=0.965, bottom=0.12, width_ratios=[1, 1.75],
                          height_ratios=[1.15, 1], wspace=0.95, hspace=0.42)      # top row: room for the key

    # a  choice of k
    ax_a = fig.add_subplot(gt[0, 0])
    for col, lab, c, mk in (("uniprot_crossfit", "UniProt agreement", DARK, "o"), ("hpa", "HPA agreement", MID, "s"),
                            ("stability_ARI", "Stability (ARI)", "#D55E00", "^")):
        ax_a.plot(ks.k, ks[col], "-", marker=mk, color=c, ms=2.6, lw=0.9, label=lab)
    ax_a.axvline(emc.K_USED, color=GREY_D, ls="--", lw=0.5)
    ax_a.set_xticks(ks.k)
    ax_a.set_ylim(0.4, 1.04)
    ax_a.set_xlabel("Number of neighbourhoods (k)")
    ax_a.set_ylabel("Agreement or stability")
    ax_a.legend(fontsize=5.2, frameon=False, loc="lower left", handlelength=1.4)
    nm.clean(ax_a)

    # b  recovery of each neighbourhood
    ax_b = fig.add_subplot(gt[0, 1])
    r = rec.sort_values(["recovery_rate", "median_cosine"])
    y = np.arange(len(r))
    ax_b.barh(y, r.recovery_rate * 100, 0.68, color=[ccol(c) for c in r.compartment], lw=0)
    for yi, rr in zip(y, r.recovery_rate):
        ax_b.text(rr * 100 + 1.2, yi, f"{rr * 100:.0f}", va="center", fontsize=5, color=INK2)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([f"{n.replace(' (channel baits)', '')} ({c})" for n, c in zip(r.neighbourhood, r.component)],
                         fontsize=5.2)
    ax_b.set_xlim(0, 108)
    ax_b.set_ylim(-0.6, len(r) - 0.4)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.axvline(70, color=GREY_D, ls=":", lw=0.5)
    ax_b.set_xlabel("Refits in which the neighbourhood is recovered (%)")
    seen = list(dict.fromkeys(cname(c) for c in r.compartment[::-1]))
    ax_b.legend(handles=[Patch(color=CCOL.get(c, NOPRED), label=c) for c in seen], fontsize=5, frameon=False,
                loc="lower left", bbox_to_anchor=(1.03, 0.0), handlelength=0.8, handleheight=0.8, borderaxespad=0)
    nm.clean(ax_b)

    # c  protein-level stability
    ax_c = fig.add_subplot(g[1, 0])
    tiers = ["High", "Medium", "Low"]
    data = [ps.loc[ps.confidence == t, "compartment_stability"].dropna().values * 100 for t in tiers]
    bp = ax_c.boxplot(data, positions=range(3), widths=0.55, whis=(5, 95), showfliers=False, patch_artist=True,
                      medianprops=dict(color="white", lw=0.9), whiskerprops=dict(color=GREY_D, lw=0.5),
                      capprops=dict(color=GREY_D, lw=0.5), boxprops=dict(lw=0))
    for patch, c in zip(bp["boxes"], [DARK, MID, LIGHT]):
        patch.set_facecolor(c)
    bp["medians"][2].set_color(INK)
    for i, dd in enumerate(data):
        ax_c.text(i, 103, f"{np.median(dd):.0f}%", ha="center", fontsize=5.2, color=INK)
    ax_c.set_xticks(range(3))
    ax_c.set_xticklabels([f"{t}\n{len(dd):,}" for t, dd in zip(tiers, data)])
    ax_c.set_ylim(0, 110)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_xlabel("Confidence tier (proteins)")
    ax_c.set_ylabel("Refits keeping the compartment (%)")
    nm.clean(ax_c)

    # d  validation by subset
    hm = d[d.confidence.isin(["High", "Medium"])].set_index("protein")
    hm["needs_integration"] = ni.needs_integration.reindex(hm.index).fillna(False).astype(bool)
    nhm = nh[nh.confidence.isin(["High", "Medium"])].set_index("protein")
    subsets = [("All", hm), ("Not in Human\nCell Map", hm[~hm.in_HumanCellMap]),
               ("Placed only by\nintegration", hm[hm.needs_integration]),
               ("Poorly\ncharacterized", hm[hm.poorly_characterised]),
               ("No UniProt\nlocation", hm[hm.no_UniProt_location]), ("Map without\nHCM data", nhm)]
    rows = []
    for name, sd in subsets:
        for ref, acol, tcol, _ in REFS:
            o, b_, n = emc.agree_with_baseline(sd, acol, tcol)
            rows.append(dict(subset=name.replace("\n", " "), reference=ref, n=n, agreement=o, baseline=b_))
    vt = pd.DataFrame(rows)
    ax_d = fig.add_subplot(g[1, 1])
    xs = np.arange(len(subsets))
    for j, (ref, _, _, c) in enumerate(REFS):
        q = vt[vt.reference == ref].set_index("subset").reindex([s.replace("\n", " ") for s, _ in subsets])
        x = xs + (j - 1) * 0.27
        ax_d.bar(x, q.agreement * 100, 0.25, color=c, label=ref, lw=0)
        ax_d.hlines(q.baseline * 100, x - 0.125, x + 0.125, color=INK, lw=0.9)
        for xi, a_ in zip(x, q.agreement):
            if pd.notna(a_):
                ax_d.text(xi, a_ * 100 + 1.5, f"{a_ * 100:.0f}", ha="center", fontsize=4.8, color=INK2)
            else:
                ax_d.text(xi, 1.5, "n/a", ha="center", fontsize=4.6, color=GREY_D, rotation=90, va="bottom")
    ax_d.set_xticks(xs)
    ax_d.set_xticklabels([s for s, _ in subsets], fontsize=5.4)
    ax_d.set_ylim(0, 100)
    ax_d.set_ylabel("Agreement, high + medium (%)")
    hs = [Patch(color=c, label=ref) for ref, _, _, c in REFS] + [Line2D([], [], color=INK, lw=0.9,
                                                                        label="Permuted baseline")]
    ax_d.legend(handles=hs, ncol=4, **{**nm.KEY, "bbox_to_anchor": (0, 1.0)})
    nm.clean(ax_d)

    for ax, ch, dx in ((ax_a, "a", -0.06), (ax_b, "b", -0.27), (ax_c, "c", -0.06), (ax_d, "d", -0.05)):
        letter(fig, ax, ch, dx=dx)
    save(fig, "SuppFig_map_construction", panels={"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d},
         sheets={"a_k_sweep": ks, "b_recovery": rec,
                 "c_protein_stability": ps.groupby("confidence").compartment_stability.describe().reset_index(),
                 "d_validation_by_subset": vt})


# ---------------------------------------------------------------------------------------------------- Supp Fig 7
def fig_enrichment():
    r = pd.read_csv(f"{DIS}/enrichment_components.tsv", sep="\t")
    comps = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t")
    n_prot = len(pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t", usecols=[0]))
    corder = ["Mitochondrion", "ER / nuclear envelope", "Golgi", "Endosome / lysosome / vesicle", "Plasma membrane / junction",
              "Cytoskeleton / centrosome", "Cytosol / RNA granules", "Nucleolus", "Nucleus",
              "No prediction (low specificity)"]
    comps = comps.assign(o=comps.compartment.map({c: i for i, c in enumerate(corder)})).sort_values(["o", "component"])
    cols = [f"{c} {n}" for c, n in zip(comps.component, comps.neighbourhood)]
    fams = [("Mendelian (OMIM)", "Mendelian, all"), ("Mendelian: organ system", "Mendelian, organ system"),
            ("Mendelian: disease group", "Mendelian, disease group"), ("ClinVar", "ClinVar"),
            ("GWAS (P < 5e-8)", "GWAS (P < 5 × 10$^{-8}$)"), ("Cancer", "Cancer genes")]
    rows = []
    for f, flab in fams:
        sub = r[(r.family == f) & (r.gene_set != "All GWAS genes")]
        keep = sub.groupby("gene_set").significant.any()
        names = [x for x in keep.index if keep[x] or f in ("Mendelian (OMIM)", "ClinVar", "GWAS (P < 5e-8)", "Cancer")]
        names = sorted(names, key=lambda x: -sub[sub.gene_set == x].odds_ratio.max())
        if names:
            rows.append((flab, None))
            rows += [(f, x) for x in names]
    a = r.overlap
    dd = n_prot - r.n_unit - r.n_set + r.overlap
    r = r.assign(lor_cc=np.log2((a + 0.5) * (dd + 0.5) / ((r.n_unit - a + 0.5) * (r.n_set - a + 0.5))))
    idx = r.set_index(["family", "gene_set", "unit"])
    lor = np.full((len(rows), len(cols)), np.nan)
    sig = np.zeros_like(lor, dtype=bool)
    for i, (f, x) in enumerate(rows):
        if x is None:
            continue
        for j, cc in enumerate(cols):
            if (f, x, cc) in idx.index:
                lor[i, j] = idx.loc[(f, x, cc)].lor_cc
                sig[i, j] = bool(idx.loc[(f, x, cc)].significant)
    nset = r.drop_duplicates(["family", "gene_set"]).set_index(["family", "gene_set"]).n_set

    nm.rc()
    h = 3.0 * len(rows) + 37
    fig = plt.figure(figsize=(183 * nm.MM, h * nm.MM))
    top = 1 - 4 / h
    bot = 33 / h
    ax = fig.add_axes([0.30, bot, 0.62, top - bot])
    hm = ax.imshow(np.ma.masked_invalid(np.clip(lor, -3, 3)), aspect="auto", cmap=DIV, vmin=-3, vmax=3,
                   interpolation="nearest")
    yy, xx = np.where(sig)
    ax.scatter(xx, yy, s=5, color=INK, lw=0)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([c.replace(" (channel baits)", "") for c in cols], rotation=60, ha="right",
                       rotation_mode="anchor", fontsize=5.2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f if x is None else f"{DZ.get(x, x)} ({nset[(f, x)]:,})" for f, x in rows], fontsize=5.2)
    for t, (f, x) in zip(ax.get_yticklabels(), rows):
        if x is None:
            t.set_fontweight("bold")
            t.set_fontsize(5.5)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in range(1, len(cols)):                                 # white gaps between compartments
        if comps.compartment.iloc[j] != comps.compartment.iloc[j - 1]:
            ax.axvline(j - 0.5, color="white", lw=1.4)
    # compartment strip above the heatmap
    for j, c in enumerate(comps.compartment):
        ax.add_patch(plt.Rectangle((j - 0.5, -1.25), 1, 0.55, color=ccol(c), clip_on=False, lw=0))
    ax.set_ylim(len(rows) - 0.5, -1.3)
    cax = fig.add_axes([0.945, top - 0.16, 0.012, 0.15])
    cb = fig.colorbar(hm, cax=cax)
    cb.set_label("log2 odds ratio", fontsize=5.5)
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    out = pd.DataFrame(lor, columns=cols, index=[f if x is None else x for f, x in rows]).reset_index(names="gene_set")
    save(fig, "SuppFig_disease_enrichment", sheets={"log2OR_cc": out, "all_tests": r.drop(columns="genes")})


# ---------------------------------------------------------------------------------------------------- Supp Fig 8
def fig_prediction():
    auc = pd.read_csv(f"{DIS}/candidates/auc.tsv", sep="\t")
    roc = pd.read_csv(f"{DIS}/candidates/roc_curves.tsv.gz", sep="\t")
    cvv = pd.read_csv(f"{DIS}/candidates/clinvar_validation.tsv", sep="\t")

    nm.rc()
    fig = plt.figure(figsize=(183 * nm.MM, 160 * nm.MM))
    g = fig.add_gridspec(2, 2, left=0.24, right=0.985, top=0.93, bottom=0.075, width_ratios=[1.35, 1],
                         height_ratios=[1.15, 1], wspace=0.35, hspace=0.42)

    # a  AUC per disease group
    ax_a = fig.add_subplot(g[0, 0])
    a = auc[auc.family == "Mendelian: disease group"].sort_values("auc_map")
    y = np.arange(len(a))
    for yi, lo, hi in zip(y, a.auc_null_mean, a.auc_null_95):
        ax_a.plot([lo, hi], [yi, yi], color=GREY, lw=3.2, solid_capstyle="butt", zorder=1)
    ax_a.scatter(a.auc_map, y, s=16, color=DARK, zorder=3, lw=0)
    ax_a.scatter(a.auc_component, y, s=14, facecolor="white", edgecolor=MID, lw=0.7, zorder=2)
    ax_a.scatter(a.auc_bait_count, y, s=14, marker="|", color=INK2, lw=0.8, zorder=2)
    ax_a.axvline(0.5, color=GREY_D, lw=0.5, ls="--")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([f"{DZ.get(x, x)} ({n})" for x, n in zip(a.gene_set, a.n_genes)], fontsize=5.4)
    ax_a.set_ylim(-0.6, len(a) - 0.4)
    ax_a.set_xlim(0.3, 1)
    ax_a.set_xlabel("ROC AUC, recovering known disease genes")
    hs = [Line2D([], [], marker="o", ls="", color=DARK, ms=3.5, label="Map neighbours"),
          Line2D([], [], marker="o", ls="", mfc="white", mec=MID, ms=3.5, label="Neighbourhood only"),
          Line2D([], [], marker="|", ls="", color=INK2, ms=4, label="Bait count"),
          Line2D([], [], color=GREY, lw=3.2, label="Matched random sets (mean–95th pct.)")]
    ax_a.legend(handles=hs, ncol=2, **{**nm.KEY, "fontsize": 5.2, "handlelength": 1.4, "handletextpad": 0.6})
    nm.clean(ax_a)

    # b  ROC curves
    ax_b = fig.add_subplot(g[0, 1])
    au = auc.set_index("gene_set").auc_map
    for x, c in zip(ROC_PICK, ROC_COL):
        q = roc[roc.gene_set == x]
        ax_b.plot(q.fpr, q.tpr, color=c, lw=1.0, label=f"{DZ.get(x, x)} ({au[x]:.2f})")
    ax_b.plot([0, 1], [0, 1], color=GREY_D, lw=0.5, ls="--")
    ax_b.set_xlim(0, 1)
    ax_b.set_ylim(0, 1.02)
    ax_b.set_aspect("equal")
    ax_b.set_xlabel("False-positive rate")
    ax_b.set_ylabel("True-positive rate")
    ax_b.legend(fontsize=5, frameon=False, loc="lower right", handlelength=1.2, borderaxespad=0.1)
    nm.clean(ax_b)

    # c  ClinVar support for top candidates (classes with any ClinVar-only gene among the top 1%)
    ax_c = fig.add_subplot(g[1, 0])
    c = cvv[cvv.clinvar_only_in_top > 0].sort_values("frac_top")
    y = np.arange(len(c))
    hgt = 0.26
    for k, (col, lab, colr) in enumerate((("frac_rest", "Other proteins", LIGHT),
                                          ("frac_novel", "Top 1%, outside known complexes", MID),
                                          ("frac_top", "Top 1% candidates", DARK))):
        ax_c.barh(y + (k - 1) * hgt, c[col] * 100, hgt * 0.92, color=colr, lw=0, label=lab)
    xm = c.frac_top.max() * 100 * 1.85
    for yi, r in zip(y, c.itertuples()):
        lab = f"{r.clinvar_only_in_top}/{r.top_candidates}, P = {r.P:.2g}; outside: {r.clinvar_only_in_novel}/" \
              f"{r.novel_candidates}, P = {r.P_novel:.2g}"
        ax_c.text(max(r.frac_top, r.frac_novel) * 100 + xm * 0.015, yi, lab, va="center", fontsize=4.8, color=INK2)
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([DZ.get(x, x) for x in c.gene_set], fontsize=5.4)
    ax_c.set_xlim(0, xm)
    ax_c.set_ylim(-0.6, len(c) - 0.4)
    ax_c.set_xlabel("ClinVar pathogenic genes for the same class,\nnot in the OMIM training set (%)")
    hh, ll = ax_c.get_legend_handles_labels()
    ax_c.legend(hh[::-1], ll[::-1], ncol=3, **{**nm.KEY, "fontsize": 5.2, "columnspacing": 0.8})
    nm.clean(ax_c)

    # d  top candidates outside known disease complexes
    ax_d = fig.add_subplot(g[1, 1])
    ax_d.axis("off")
    yt, rows_out = 1.0, []
    for dz in CAND:
        q = pd.read_csv(f"{DIS}/candidates/candidates_{dz.replace(' ', '_')}.tsv", sep="\t")
        q = q[q.novel.astype(str) == "True"].sort_values("rank").head(N_CAND)
        ax_d.text(0, yt, DZ.get(dz, dz), fontsize=5.6, fontweight="bold", color=INK, transform=ax_d.transAxes,
                  va="top")
        yt -= 0.058
        for r in q.itertuples():
            star = "*" if str(getattr(r, "ClinVar_PLP_same_disease", "")) == "True" else ""
            near = ", ".join(str(r.known_disease_neighbours).split(", ")[:3])
            ax_d.text(0.02, yt, f"{r.protein}{star}", fontsize=5.2, color=INK, transform=ax_d.transAxes, va="top")
            ax_d.text(0.24, yt, f"{r.score:.2f}", fontsize=5.0, color=INK2, transform=ax_d.transAxes, va="top")
            ax_d.text(0.36, yt, near, fontsize=5.0, color=INK2, transform=ax_d.transAxes, va="top")
            rows_out.append(dict(disease=dz, protein=r.protein, rank=r.rank, score=r.score, nearest_known=near,
                                 neighbourhood=r.predicted_neighbourhood, clinvar_same_disease=star == "*"))
            yt -= 0.043
        yt -= 0.02
    ax_d.text(0.24, 1.06, "Score", fontsize=5.2, color=INK, transform=ax_d.transAxes, va="top", fontweight="bold")
    ax_d.text(0.36, 1.06, "Nearest known disease genes", fontsize=5.2, color=INK, transform=ax_d.transAxes,
              va="top", fontweight="bold")

    ax_b.apply_aspect()                                           # square ROC panel: put b level with a
    dyb = ax_a.get_position().y1 - ax_b.get_position().y1 + 0.035
    for ax, ch, dx in ((ax_a, "a", -0.215), (ax_b, "b", -0.06), (ax_c, "c", -0.215), (ax_d, "d", -0.045)):
        letter(fig, ax, ch, dx=dx, dy=dyb if ch == "b" else 0.035)
    save(fig, "SuppFig_disease_prediction", panels={"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d},
         sheets={"a_auc": auc, "b_roc_examples": roc[roc.gene_set.isin(ROC_PICK)], "c_clinvar": cvv,
                 "d_candidates": pd.DataFrame(rows_out)})


if __name__ == "__main__":
    which = sys.argv[1:] or ["neighbourhoods", "examples", "construction", "enrichment", "prediction"]
    for w in which:
        globals()[f"fig_{w}"]()
