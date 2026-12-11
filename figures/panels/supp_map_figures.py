#!/usr/bin/env python3
"""Supplementary Figures for the proximity map (main Fig. 5).

SuppFig_map_neighbourhoods  the 20 NMF neighbourhoods: number, name, compartment, proteins, top GO cellular-component
                            term (enrichment P), top proteins (highest weight), top baits, and recovery in refits on 80%
                            of baits (stability/component_recovery.tsv).
SuppFig_map_examples        high-confidence assignments for poorly characterised proteins or proteins without a
                            UniProt location: a, examples also localized by the Human Cell Map (consistency); b, examples
                            the Human Cell Map does not localize (new). Columns: predicted neighbourhood, confidence,
                            baits (projects) binding, HPA location and reliability (tick = agrees with the predicted
                            compartment), five nearest neighbours in the map.
SuppFig_disease_enrichment, SuppFig_disease_prediction
                            copies of fig_disease_neighbourhoods / fig_disease_candidates (disease scripts) under their
                            Supplementary names.
Inputs: integrated/proximity_map/{nmf_components.tsv, protein_localization_predictions.tsv, stability/}
Output: Results/BaitInteractomes/figures/SuppFig_map_*.{pdf,png} (+ _source_data.xlsx), SuppFig_disease_*.{pdf,png}
Usage: python3 supp_map_figures.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

B = _HPA_ROOT
PM = f"{B}/Results/BaitInteractomes/integrated/proximity_map"
FIG = f"{B}/Results/BaitInteractomes/figures"
INK, INK2, MUTED, GRID = "#2b2a27", "#52514e", "#8a8983", "#e8e7e2"
CC = {"Mitochondrion": "#eb6834", "ER / nuclear envelope": "#1baf7a", "Plasma membrane / junction": "#eda100",
      "Cytoskeleton / centrosome": "#e87ba4", "Cytosol / RNA granules": "#6250d6", "Nucleus": "#2a78d6",
      "Nucleolus": "#008300"}
IN_HCM = ["KIAA1671", "CCDC138", "THNSL1", "SMIM12", "RRP15", "KRI1", "R3HDM1"]   # 2026-11-13: SMIM12 replaces C8orf82 (now Low)
NOT_HCM = ["LRRC42", "RBMS2", "RLIG1", "RBM12B", "CHLSN", "CUSTOS", "NHSL3", "ZNF746"]


def table(ax, rows, cols, widths, title, dot_col=None, fs=4.9, row_h=1.0):
    """Draw a simple text table: rows = list of dicts, cols = [(key, header)], widths in axis fractions."""
    ax.axis("off")
    ax.set_xlim(0, 1)
    n = len(rows)
    ax.set_ylim(n + 1.2, -0.2)
    x = [sum(widths[:i]) for i in range(len(widths))]
    for xi, (_, h) in zip(x, cols):
        ax.text(xi, 0, h, fontsize=fs + 0.3, fontweight="bold", color=INK, va="center")
    ax.plot([0, 1], [0.55, 0.55], color=MUTED, lw=0.5)
    for i, r in enumerate(rows, start=1):
        if i % 2 == 0:
            ax.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color="#f6f5f1", lw=0, zorder=0))
        for j, ((k, _), xi) in enumerate(zip(cols, x)):
            v = r.get(k, "")
            if dot_col is not None and k == dot_col:
                ax.scatter(xi + 0.006, i, s=10, color=CC.get(r.get("compartment"), MUTED), lw=0, zorder=3)
                ax.text(xi + 0.016, i, v, fontsize=fs, color=INK2, va="center")
            else:
                ax.text(xi, i, v, fontsize=fs, color=INK if j == 0 else INK2, va="center",
                        fontweight="bold" if j == 0 else "normal")
    ax.set_title(title, loc="left", fontsize=7, color=INK, fontweight="bold")


def neighbourhoods():
    c = pd.read_csv(f"{PM}/nmf_components.tsv", sep="\t")
    rec = pd.read_csv(f"{PM}/stability/component_recovery.tsv", sep="\t").set_index("component").recovery_rate
    rows = []
    for r in c.sort_values("component").itertuples():
        rows.append(dict(num=str(r.component), name=r.neighbourhood, compartment=r.compartment,
                         n=f"{int(r.n_preys):,}", go=f"{str(r.top_GO_CC).strip()} ({r.GO_P:.0e})",
                         prot=", ".join(str(r.top_preys).split(", ")[:6]),
                         baits=", ".join(str(r.top_baits).split(", ")[:4]),
                         rec=f"{rec.get(r.component, float('nan')) * 100:.0f}%"))
    fig = plt.figure(figsize=(7.2, 4.4))
    ax = fig.add_axes([0.01, 0.02, 0.98, 0.93])
    table(ax, rows, [("num", "#"), ("name", "Neighbourhood"), ("n", "Proteins"), ("go", "Top GO CC term (P)"),
                     ("prot", "Top proteins"), ("baits", "Top baits"), ("rec", "Recovered")],
          [0.025, 0.215, 0.05, 0.19, 0.27, 0.19, 0.06], "The 20 neighbourhoods of the proximity map",
          dot_col="name", fs=4.3)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_map_neighbourhoods.{ext}", dpi=300)
    plt.close(fig)
    return pd.DataFrame(rows)


def examples():
    d = pd.read_csv(f"{PM}/protein_localization_predictions.tsv", sep="\t").set_index("protein")

    def rows_for(genes):
        out = []
        for g in genes:
            r = d.loc[g]
            hpa = str(r.HPA_location).rstrip(";") if isinstance(r.HPA_location, str) else "–"
            hpa = hpa.replace(";", ", ")
            if len(hpa) > 34:
                hpa = hpa[:32] + "…"
            mark = "" if pd.isna(r.agrees_HPA) else (" ✓" if r.agrees_HPA else " ✗")
            rel = f" [{r.HPA_reliability[0]}]" if isinstance(r.HPA_reliability, str) else ""
            out.append(dict(protein=g, nb=r.component_label, compartment=r.predicted_compartment,
                            conf=r.confidence, cov=f"{int(r.n_baits_binding)} ({int(r.n_projects_binding)})",
                            hpa=f"{hpa}{rel}{mark}", nn=", ".join(str(r.neighbours).split(", ")[:5]),
                            reason="no UniProt location" if r.no_UniProt_location else "poorly characterised"))
        return out

    cols = [("protein", "Protein"), ("nb", "Predicted neighbourhood"), ("conf", "Conf."),
            ("cov", "Baits (proj.)"), ("hpa", "HPA [reliability] agrees"), ("nn", "Nearest neighbours in the map")]
    w = [0.085, 0.235, 0.06, 0.075, 0.215, 0.33]
    a, b = rows_for(IN_HCM), rows_for(NOT_HCM)
    fig = plt.figure(figsize=(7.2, 4.6))
    ax1 = fig.add_axes([0.01, 0.53, 0.98, 0.42])
    table(ax1, a, cols, w, "a  Also localized by the Human Cell Map", dot_col="nb")
    ax2 = fig.add_axes([0.01, 0.04, 0.98, 0.45])
    table(ax2, b, cols, w, "b  Not localized by the Human Cell Map", dot_col="nb")
    if not os.environ.get("NMSTYLE"):                 # in-panel sentence omitted in the NMstyle pilot
        fig.text(0.01, 0.005, "All high confidence except KRI1 (medium). HPA reliability: E, enhanced; S, supported; "
                 "A, approved; ✓/✗, HPA location includes / excludes the predicted compartment; –, no HPA annotation.",
                 fontsize=4.5, color=MUTED)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/SuppFig_map_examples.{ext}", dpi=300)
    plt.close(fig)
    return pd.DataFrame(a).assign(group="in HCM"), pd.DataFrame(b).assign(group="not in HCM")


def main():
    plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    nb = neighbourhoods()
    a, b = examples()
    with pd.ExcelWriter(f"{FIG}/SuppFig_map_source_data.xlsx") as xw:
        nb.to_excel(xw, sheet_name="neighbourhoods", index=False)
        pd.concat([a, b]).to_excel(xw, sheet_name="examples", index=False)
    for src, dst in (("fig_disease_neighbourhoods", "SuppFig_disease_enrichment"),
                     ("fig_disease_candidates", "SuppFig_disease_prediction")):
        for ext in ("pdf", "png"):
            shutil.copyfile(f"{FIG}/{src}.{ext}", f"{FIG}/{dst}.{ext}")
    print("written: SuppFig_map_neighbourhoods, SuppFig_map_examples, SuppFig_disease_enrichment, "
          "SuppFig_disease_prediction")


if __name__ == "__main__":
    if "--force" not in sys.argv:
        sys.exit(f"SUPERSEDED by supp_map_nm.py (Nature Methods style, 2026-11-13); run with --force to redraw the old pages")
    main()
