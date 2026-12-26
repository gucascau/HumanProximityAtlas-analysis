#!/usr/bin/env python3
"""Supplementary Table: new localization predictions of the Human Proximity Atlas (compartment supported neither by
UniProt nor by the Human Cell Map; the Fig. 5 rule, since 2026-11-23), formatted for the manuscript from integrated/new_predictions/new_predictions.tsv
(new_predictions.py).

Sheets: README, All new predictions, Prioritized (high/medium confidence, >= 1 independent agreement, no conflict),
No UniProt location, UniProt general only.
Output: Results/BaitInteractomes/Manuscript/Supplementary_Table_new_predictions.xlsx
Usage: python3 table_new_predictions.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

SRC = _HPA_ROOT + "/Results/BaitInteractomes/integrated/new_predictions/new_predictions.tsv"
OUT = _HPA_ROOT + "/Results/BaitInteractomes/Manuscript/Supplementary_Table_new_predictions.xlsx"
MAP = _HPA_ROOT + "/Results/BaitInteractomes/integrated/proximity_map/protein_localization_predictions.tsv"
TEMPORAL = _HPA_ROOT + "/Results/BaitInteractomes/integrated/temporal_holdout/test1_colabelling.tsv"


def summary_numbers():
    """README numbers, read from the current outputs (2026-12-26: were typed in and went stale after rebuilds)."""
    t = pd.read_csv(SRC, sep="\t", usecols=["protein", "confidence"])
    n_map = len(pd.read_csv(MAP, sep="\t", usecols=["protein"]))
    odds = pd.read_csv(TEMPORAL, sep="\t").set_index("subset").loc["new predictions (not in UniProt or HCM)",
                                                                       "MH_odds_ratio"]
    return {"n_new": f"{len(t):,}", "n_map": f"{n_map:,}",
            "n_hm": f"{int(t.confidence.isin(['High', 'Medium']).sum()):,}", "odds": f"{odds:.2f}"}
CLASS = {"no UniProt location": "No UniProt location", "UniProt general only": "UniProt general location only",
         "contradicts UniProt": "Contradicts UniProt"}
COLS = [("protein", "Protein", 12), ("protein_name", "Protein name", 40),
        ("predicted_compartment", "Predicted compartment", 24), ("neighbourhood", "Neighborhood", 30),
        ("confidence", "Confidence", 11), ("map_score", "Map score", 9), ("reproducibility", "Reproducibility", 13),
        ("baits_binding", "Baits calling", 11), ("projects_binding", "Projects calling", 12),
        ("class", "Category", 30), ("UniProt_location", "UniProt location", 45),
        ("HPA_location", "HPA location", 30), ("HPA_reliability", "HPA reliability", 13),
        ("HumanCellMap_localization", "Human Cell Map localization", 24), ("HPA", "HPA", 11),
        ("OpenCell", "OpenCell", 11), ("OpenCell_compartments", "OpenCell compartments", 24),
        ("organelle_IP", "Organelle-IP", 12), ("organelle_IP_label", "Organelle-IP label", 22),
        ("n_independent_support", "Independent agreements", 13), ("n_independent_conflict", "Independent conflicts", 13),
        ("UniProt_secreted", "UniProt: secreted", 11), ("poorly_characterised", "Poorly characterized", 12),
        ("nearest_neighbours", "Nearest map neighbors", 45)]
def readme(n):
    return [
        ("Supplementary Table | New localization predictions of the Human Proximity Atlas", True),
        ("", False),
        ("Definition. A new prediction is a protein assigned to a compartment by the proximity map (high, medium or low "
         "confidence) when that compartment is supported neither by UniProt (subcellular location, full annotation) nor "
         "by the Human Cell Map (NMF localization). This is the definition of new assignments used in the temporal "
         "hold-out (Fig. 5b) and the imaging analysis (Fig. 5g). Locations are compared as broad compartments (Methods). "
         f"{n['n_new']} of the {n['n_map']} assigned proteins meet this definition ({n['n_hm']} of high or medium "
         "confidence).", False),
        ("", False),
        ("Caution. As a group, new assignments of the map built from projects released before 2023 did not replicate in "
         f"later projects (temporal hold-out, odds ratio {n['odds']}; Fig. 5b), and new assignments did not agree with imaging "
         "above chance (Fig. 5g). They are localization hypotheses for experimental testing; the independent-"
         "evidence columns and the Prioritized sheet indicate which are best supported.", False),
        ("", False),
        ("Sheets", True),
        (f"All new predictions - all {n['n_new']}, ordered by confidence, then number of independent agreements and conflicts.", False),
        ("Prioritized - high or medium confidence, at least one independent agreement and no independent conflict.", False),
        ("No UniProt location - no UniProt subcellular location.", False),
        ("UniProt general only - UniProt gives only a general location (for example 'Membrane', 'Secreted', "
         "'Endomembrane system') that maps to no specific compartment; the atlas refines it.", False),
        ("", False),
        ("Columns", True),
        ("Predicted compartment / Neighborhood - broad compartment and NMF neighborhood assigned by the proximity map.", False),
        ("Confidence - map confidence tier (Methods). Map score - share of the protein's NMF weight in its neighborhood. "
         "Reproducibility - fraction of bait-resampled refits giving the same compartment.", False),
        ("Baits calling / Projects calling - number of atlas bait genes and projects that call the protein.", False),
        ("Category - how the prediction relates to UniProt: no UniProt location; UniProt general location only (a location "
         "such as 'Membrane' or 'Secreted' that maps to no specific compartment); or contradicts UniProt.", False),
        ("Human Cell Map localization - the Human Cell Map NMF localization ('not localized' when absent); by definition it "
         "never supports the predicted compartment. Its projects are part of the atlas input, so it is not used as "
         "independent evidence.", False),
        ("HPA, OpenCell, Organelle-IP - independent references, none used to build or name the map: whether each places the "
         "protein in the predicted compartment (agrees), elsewhere (differs) or does not cover it (blank). HPA: "
         "immunofluorescence, all reliability grades. OpenCell: live-cell imaging, all annotation grades "
         "(Cho et al., 2022). Organelle-IP: uninfected HEK293T low-resolution labels (Hein et al., 2025); the atlas "
         "nucleolus, cytoskeleton and Golgi classes are compared as nucleus, cytosol and plasma membrane, as merged by the "
         "authors.", False),
        ("Independent agreements / conflicts - number of the three references that agree / differ.", False),
        ("UniProt: secreted - UniProt lists the protein as secreted; ER or Golgi assignments may reflect the secretory route.",
         False),
        ("Poorly characterized - UniProt annotation score <= 3 or uncharacterized family name.", False),
        ("Nearest map neighbors - the ten most similar proteins by cosine similarity of bait profiles.", False),
        ("", False),
        ("Source: integrated/new_predictions/new_predictions.tsv (5_evaluation/new_predictions.py).", False)]


def write_sheet(wb, title, df):
    ws = wb.create_sheet(title)
    head_fill = PatternFill("solid", fgColor="DCE5EF")
    for j, (_, lab, w) in enumerate(COLS, 1):
        c = ws.cell(row=1, column=j, value=lab)
        c.font = Font(name="Arial", bold=True, size=10)
        c.fill = head_fill
        c.alignment = Alignment(wrap_text=True, vertical="center")
        ws.column_dimensions[get_column_letter(j)].width = w
    for i, r in enumerate(df.to_dict("records"), 2):
        for j, (key, _, _) in enumerate(COLS, 1):
            v = r[key]
            if isinstance(v, float) and pd.isna(v):
                v = None
            elif isinstance(v, bool):
                v = "yes" if v else ""
            c = ws.cell(row=i, column=j, value=v)
            c.font = Font(name="Arial", size=10)
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(COLS))}{len(df) + 1}"
    ws.row_dimensions[1].height = 30


def main():
    t = pd.read_csv(SRC, sep="\t", keep_default_na=False, na_values=[""])
    for col in ("HPA", "OpenCell", "organelle_IP", "UniProt_location", "HPA_location", "HPA_reliability",
                "HumanCellMap_localization", "OpenCell_compartments", "organelle_IP_label"):
        t[col] = t[col].fillna("")
    t["UniProt_location"] = t.UniProt_location.str.replace("SUBCELLULAR LOCATION:", "", regex=False).str.strip()
    t["HPA_location"] = t.HPA_location.str.strip(";")
    t["class"] = t["class"].map(CLASS)
    t["UniProt_secreted"] = t.UniProt_secreted.astype(str).str.lower().eq("true")
    t["poorly_characterised"] = t.poorly_characterised.astype(str).str.lower().eq("true")
    hm = t.confidence.isin(["High", "Medium"])
    sheets = {"All new predictions": t,
              "Prioritized": t[hm & (t.n_independent_support > 0) & (t.n_independent_conflict == 0)],
              "No UniProt location": t[t["class"] == CLASS["no UniProt location"]],
              "UniProt general only": t[t["class"] == CLASS["UniProt general only"]]}
    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    ws.column_dimensions["A"].width = 130
    for i, (txt, bold) in enumerate(readme(summary_numbers()), 1):
        c = ws.cell(row=i, column=1, value=txt)
        c.font = Font(name="Arial", bold=bold, size=11 if i == 1 else 10)
        c.alignment = Alignment(wrap_text=True, vertical="top")
    for name, df in sheets.items():
        write_sheet(wb, name, df)
    wb.save(OUT)
    for name, df in sheets.items():
        print(f"{name:22s} {len(df):5d} rows")
    print(OUT)


if __name__ == "__main__":
    main()
