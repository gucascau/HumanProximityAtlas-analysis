#!/usr/bin/env python3
"""Supplementary Tables 1-9 for the manuscript (numbered in order of first citation), each an .xlsx with a README
sheet, the data sheets and a 'columns' sheet describing every column.

 ST1 Projects and comparisons                     release 1_experiments
 ST2 ProxLabToolkit benchmark                     Results/Benchmark (Fig. 2, Extended Data Figs 1-4)
 ST3 Calls and bait-protein pairs                 release 2_calls
 ST4 Protein map                                  release 3_organisation/protein_map
 ST5 Neighbourhoods, bait clusters, cores, background   release 3_organisation
 ST6 New localization predictions                 integrated/new_predictions + release validation_candidates
 ST7 Disease                                      release 4_applications/disease_*
 ST8 WT1 query                                    integrated/wt1_query (+ ranking/)
 ST9 (not used in the manuscript, 2026-11-19) WT1 ChIP-seq co-occupancy   Results/WT1ChIPcooccupancy
Release tables use the release data dictionary for column descriptions; new tables carry their own.
Output: Results/BaitInteractomes/Manuscript/Supplementary_Tables/ST1-ST9_*.xlsx
Usage: python3 make_supplementary_tables.py [ST1 ST8 ...]   (default: ST1-ST8; ST9 only when named)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import sys

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill

B = _HPA_ROOT
R = f"{B}/Results"
REL = f"{R}/BaitInteractomes/release/HumanProximityAtlas_v1.0"
INT = f"{R}/BaitInteractomes/integrated"
BM = f"{R}/Benchmark"
WQ = f"{INT}/wt1_query"
CH = f"{R}/WT1ChIPcooccupancy"
OUT = f"{R}/BaitInteractomes/Manuscript/Supplementary_Tables"
RULE = ("Call rule (ProxLabToolkit default): adjusted P <= 0.05, log2 fold change > 0.25 and >= 3 intensity tests "
        "significant.")
DD = pd.read_csv(f"{REL}/data_dictionary.tsv", sep="\t")
DROP_METHODS = {"ProxLabToolkit (q 0.10)"}


def rel(f):
    return pd.read_csv(f"{REL}/{f}", sep="\t", low_memory=False)


def rel_cols(f, df):
    d = DD[DD.file == f].set_index("column").description
    return {c: d.get(c, "") for c in df.columns}


def no_q10(df):
    return df[~df.method.isin(DROP_METHODS)] if "method" in df.columns else df


def write(name, title, about, sheets):
    """sheets: list of (sheet_name, DataFrame, {column: description}, short description)"""
    os.makedirs(OUT, exist_ok=True)
    path = f"{OUT}/{name}.xlsx"
    num = os.path.basename(name).split("_")[0][2:]
    readme = [f"Supplementary Table {num} | {title}", ""] + about + ["", "Sheets"]
    readme += [f"{s}: {d} ({len(df):,} rows)" for s, df, _, d in sheets]
    readme += ["columns: description of every column in the data sheets"]
    cols = []
    for s, df, desc, _ in sheets:
        for c in df.columns:
            cols.append((s, c, desc.get(c, "")))
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame({"x": readme}).to_excel(xw, sheet_name="README", index=False, header=False)
        for s, df, _, _ in sheets:
            df.to_excel(xw, sheet_name=s[:31], index=False)
        pd.DataFrame(cols, columns=["sheet", "column", "description"]).to_excel(xw, sheet_name="columns", index=False)
    wb = load_workbook(path)
    ws = wb["README"]
    ws.column_dimensions["A"].width = 140
    for i, row in enumerate(ws.iter_rows(), 1):
        c = row[0]
        c.alignment = Alignment(wrap_text=True, vertical="top")
        c.font = Font(name="Arial", size=11 if i == 1 else 10, bold=(i == 1 or c.value == "Sheets"))
    fill = PatternFill("solid", fgColor="DCE5EF")
    for s in wb.sheetnames[1:]:
        ws = wb[s]
        for c in ws[1]:
            c.font = Font(name="Arial", bold=True, size=10)
            c.fill = fill
        ws.freeze_panes = "A2"
        for j, c in enumerate(ws[1], 1):
            ws.column_dimensions[c.column_letter].width = min(45, max(10, len(str(c.value)) + 2))
    wb["columns"].column_dimensions["C"].width = 110
    wb.save(path)
    print(f"{name}: " + ", ".join(f"{s} {len(df)}" for s, df, _, _ in sheets))


# ---------------------------------------------------------------------------------------------------------------- ST1
def st1():
    M = "Method (ProxLabToolkit, its ablations and single statistical tests, or a published scoring tool)"
    bs = no_q10(pd.read_csv(f"{BM}/benchmark_summary.tsv", sep="\t"))
    bs_d = {"method": M, "comparisons": "Real bait-versus-control comparisons scored",
            "median_calls": "Median calls per comparison at the method's default threshold",
            "loc_true": "Calls whose UniProt compartment overlaps the bait's (cytosol / RNA-granule class ignored)",
            "loc_annot": "Calls with a UniProt compartment annotation (denominator for localization precision)",
            "phys_true": "Calls that are known physical interactions of the bait (BioGRID non-PL, BioPlex, CORUM, HuRI, "
                         "IntAct non-PL)", "calls": "Total calls over all comparisons",
            "precision_loc": "loc_true / loc_annot", "precision_phys": "phys_true / calls",
            "auc_loc": "Median per-comparison ROC AUC, localization ground truth",
            "auc_phys": "Median per-comparison ROC AUC, physical-interaction ground truth",
            "null_mean_calls": "Mean calls per control-versus-control null comparison (all are false)",
            "null_frac_any": "Fraction of null comparisons with >= 1 call",
            "median_jaccard_top50": "Median Jaccard index of the top-50 ranked proteins for the same bait gene in "
                                    "different projects"}
    nul = no_q10(pd.read_csv(f"{BM}/benchmark_null.tsv", sep="\t"))
    nul_d = {"null": "Null split (control runs divided into pseudo-bait and pseudo-control groups)", "method": M,
             "n_tested": "Proteins tested", "n_calls": "Calls (all false positives)"}
    sp = no_q10(pd.read_csv(f"{BM}/spikein_summary.tsv", sep="\t"))
    sp_d = {"method": M, "comparisons": "Semi-synthetic spike-in comparisons scored",
            "coverage": "Fraction of spiked proteins inside the method's tested universe",
            "calls": "Mean calls per comparison", "sens_default": "Sensitivity at the method's default threshold",
            "fdr_pooled": "False discovery rate pooled over comparisons, default threshold",
            "fdp_median": "Median false discovery proportion per comparison, default threshold",
            "frac_fdp_over_10pct": "Fraction of comparisons with false discovery proportion > 10%",
            "sens_1": "Sensitivity at the null-matched cut-off of 1 false call per null comparison",
            "fp_1": "False calls achieved at that cut-off", "sens_5": "Sensitivity at 5 false calls per null comparison",
            "fp_5": "False calls achieved at that cut-off", "auc": "ROC AUC", "pauc": "Partial ROC AUC (FPR <= 0.1)"}
    fc = no_q10(pd.read_csv(f"{BM}/spikein_by_fc.tsv", sep="\t"))
    fc_d = {"method": M, "stratum": "Stratification (planted log2 fold change, or control-intensity tertile)",
            "level": "Stratum level", "sens_default": "Sensitivity at the default threshold",
            "sens_5": "Sensitivity at 5 false calls per null comparison"}
    mf = no_q10(pd.read_csv(f"{BM}/matched_fpr_summary.tsv", sep="\t"))
    mf_d = {"method": M, "target": "Target false calls per null comparison used to set the method's cut-off",
            "mean_calls": "Mean calls per real comparison at that cut-off",
            "mean_loc_true": "Mean localization-consistent calls per comparison",
            "mean_phys_true": "Mean known physical interactions per comparison",
            "precision_loc": "Localization precision", "precision_phys": "Physical-interaction precision",
            "median_pauc_loc": "Median partial AUC (FPR <= 0.1), localization", "median_pauc_phys":
            "Median partial AUC (FPR <= 0.1), physical interactions"}
    rp = no_q10(pd.read_csv(f"{BM}/reproducibility_summary.tsv", sep="\t"))
    rp_d = {"method": M, "n_baits": "Bait genes profiled in >= 2 projects", "n_pairs": "Cross-project comparison pairs"}
    for c in rp.columns[3:]:
        base = c.replace("_lo", "").replace("_hi", "")
        what = {"reproduced_1": "calls reproduced in both projects at 1 false call per null comparison",
                "reproduced_5": "calls reproduced at 5 false calls per null comparison",
                "reproduced_loc_1": "reproduced localization-consistent calls (1 false call)",
                "reproduced_loc_5": "reproduced localization-consistent calls (5 false calls)",
                "jaccard_1": "Jaccard index of calls (1 false call)", "jaccard_5": "Jaccard index of calls (5 false calls)",
                "enrichment_1": "reproduced calls / overlap expected by chance (1 false call)",
                "enrichment_5": "reproduced calls / overlap expected by chance (5 false calls)",
                "top50_jaccard": "Jaccard index of the top-50 proteins",
                "spearman": "Spearman correlation of scores over shared proteins"}.get(base, base)
        rp_d[c] = ("95% bootstrap CI, lower: " if c.endswith("_lo") else "95% bootstrap CI, upper: "
                   if c.endswith("_hi") else "Mean over baits: ") + what
    rr = no_q10(pd.read_csv(f"{BM}/robustness_ranks.tsv", sep="\t"))
    rr_d = {"method": M, "bottom4_comparisons": "Fraction of comparisons in which the method ranks among the bottom 4",
            "bottom4_projects": "Fraction of projects in which it ranks among the bottom 4",
            "median_rank": "Median rank over comparisons"}
    qc = no_q10(pd.read_csv(f"{BM}/qc_sensitivity/summary.tsv", sep="\t"))
    qc_d = {"set": "Comparison set: toolkit QC (benchmark set), method-independent raw QC, or all comparisons",
            "method": M, "comparisons": "Comparisons in the set",
            "default_median_calls": "Median calls per comparison at the default threshold",
            "default_precision_loc": "Localization precision, default threshold",
            "default_precision_phys": "Physical-interaction precision, default threshold",
            "median_pauc_loc": "Median partial AUC, localization", "median_pauc_phys": "Median partial AUC, physical",
            "mean_loc_true_1.0": "Mean localization-consistent calls at 1 false call per null comparison",
            "mean_phys_true_1.0": "Mean physical-interaction calls at 1 false call",
            "precision_loc_1.0": "Localization precision at 1 false call",
            "mean_loc_true_5.0": "Mean localization-consistent calls at 5 false calls",
            "mean_phys_true_5.0": "Mean physical-interaction calls at 5 false calls",
            "precision_loc_5.0": "Localization precision at 5 false calls"}
    sheets = [("real_comparisons", bs, bs_d, f"accuracy on {int(bs.comparisons.max())} real comparisons at default thresholds"),
              ("null_calls", nul, nul_d, "calls per method on every control-versus-control null split"),
              ("spikein", sp, sp_d, "semi-synthetic spike-in comparisons (known truth)"),
              ("spikein_by_stratum", fc, fc_d, "spike-in sensitivity by planted fold change and abundance"),
              ("matched_error", mf, mf_d, "real comparisons at null-matched false-call rates"),
              ("reproducibility", rp, rp_d, "cross-project reproducibility for the same bait gene"),
              ("robustness_ranks", rr, rr_d, "how often each method ranks among the worst"),
              ("qc_sensitivity", qc, qc_d, "benchmark repeated without the toolkit-based comparison QC")]
    deps = [f"{BM}/rerun_robust_vs_{a}/summary.tsv" for a in ("brown", "kost")]
    deps = [f for f in deps if os.path.exists(f)]
    if deps:
        d = pd.concat([pd.read_csv(f, sep="\t") for f in deps], ignore_index=True)
        d = d.rename(columns={d.columns[0]: "version_method"})
        d = d[d.version_method.str.contains("ProxLabToolkit")].drop_duplicates(["version_method", "subset"])
        d["version_method"] = d.version_method.str.replace(" ProxLabToolkit", "").map(
            {"robust": "robust (ProxLabToolkit default)", "brown": "empirical Brown's method",
             "kost": "mean correlation of -2 ln p (Kost-McDermott)"})
        dd = {"version_method": "Dependence correction used in the ProxLabToolkit combination (same method tables, same "
                                "splits)", "subset": "all splits, or splits whose null had <= 5 "
              "toolkit calls (exchangeable controls)", "splits": "Spike-in splits", "sens": "Sensitivity, default threshold",
              "fdr": "Pooled false discovery rate, default threshold", "sens_matched1": "Sensitivity at 1 false call per "
              "null split", "sens_matched5": "Sensitivity at 5 false calls per null split",
              "sens[complete]": "Sensitivity for spiked proteins quantified in all control runs",
              "sens[some missing]": "... missing in some control runs", "sens[all missing]": "... missing in all control runs",
              "null_calls_mean": "Mean calls per null split", "null_frac_any": "Fraction of null splits with >= 1 call"}
        sheets.append(("dependence_correction", d, dd,
                       "ProxLabToolkit with the robust dependence correction vs the empirical Brown's method"))
    write("ST2_toolkit_benchmark", "ProxLabToolkit benchmark",
          ["Benchmark of ProxLabToolkit against SAINTexpress, a Perseus-style t-test, CompPASS, HGScore, SFINX, MiST, "
           "CRAPome fold changes and the single statistical methods on the same comparisons and samples (Methods).",
           RULE + " SAINTexpress: BFDR <= 0.05. The bait itself and endogenously biotinylated carboxylases are excluded "
           "from every evaluation.",
           "Null comparisons: control runs split into pseudo-bait and pseudo-control groups; every call is false. "
           "Spike-ins: known log2 fold changes planted into control runs. Matched error: each method's cut-off set on the "
           "null splits to give the same number of false calls per comparison.",
           "dependence_correction: the robust estimate of the dependence between tests (normal scores, robust pairwise "
           "correlation, Kost-McDermott mapping; default) versus the empirical Brown's method (sample covariance of the "
           "-2 ln p terms) and the mean correlation of the -2 ln p terms inserted into the Kost-McDermott cubic, on the "
           "same null and spike-in splits."], sheets)


# ---------------------------------------------------------------------------------------------------------- ST2-ST5, ST7
def st_release(name, title, about, files):
    sheets = []
    for f, s, d, *drop in files:
        df = rel(f)
        if drop:   # columns left out of the manuscript table (still in the release tsv)
            df = df.drop(columns=[c for c in drop[0] if c in df.columns])
        sheets.append((s, df, rel_cols(f, df), d))
    write(name, title, about + [RULE, "Human Proximity Atlas v1.0 (release package: tab-separated versions and the data "
                                      "dictionary)."], sheets)


def st2():
    st_release("ST1_projects_and_comparisons", "Projects and comparisons in the atlas",
               ["Public proximity-labeling projects and this study's WT1 experiment, the bait-versus-control comparisons "
                "built from them, and the comparisons excluded by quality control with the reason."],
               # 2026-12-23: 'collection' dropped from the projects and excluded sheets, as in the authors' curated ST1
               [("1_experiments/projects.tsv", "projects", "projects with ProteomeXchange or MassIVE identifiers",
                 ["collection"]),
                ("1_experiments/comparisons.tsv", "comparisons", "comparisons in the atlas"),
                ("1_experiments/comparisons_excluded.tsv", "comparisons_excluded", "comparisons excluded by QC or as not proximity labelling",
                 ["collection"])])


CALL_DROP = ["project", "collection", "technology", "bait_condition", "protein_name", "protein_function_class",
             "protein_location_class", "prior_evidence", "is_background_carboxylase"]


def st3():
    """Calls without columns repeated from ST1 (comparison attributes) and ST4 / pairs (protein attributes), to keep
    the file under the 30 MB supplementary-file limit."""
    calls = rel("2_calls/calls.tsv.gz")
    calls = calls.drop(columns=[c for c in CALL_DROP if c in calls.columns])
    pairs = rel("2_calls/pairs.tsv.gz")
    write("ST3_calls_and_pairs", "Bait-protein calls and bait gene-protein pairs",
          ["Every protein called for a bait in each comparison, and the unique bait gene-protein pairs with their "
           "support across comparisons and prior evidence. Comparison attributes (project, collection, labeling "
           "technology, bait condition) are in Supplementary Table 1 by comparison_id; protein names, classes and prior "
           "evidence are in the pairs sheet and Supplementary Table 4. Full per-comparison statistics for all tested "
           "proteins are in the data release (comparison_statistics.tsv.gz).", RULE],
          [("calls", calls, rel_cols("2_calls/calls.tsv.gz", calls), "calls per comparison"),
           ("pairs", pairs, rel_cols("2_calls/pairs.tsv.gz", pairs), "unique bait gene-protein pairs")])


def st4():
    n_map = len(rel("3_organisation/protein_map.tsv"))
    st_release("ST4_protein_map", "Proximity map: neighborhood, compartment and confidence for every mapped protein",
               ["NMF neighborhood (k = 20), predicted compartment, confidence tier, reproducibility over bait-resampled "
                f"refits, nearest map neighbors and agreement with UniProt, HPA and the Human Cell Map for the {n_map:,} "
                "mapped proteins."],
               [("3_organisation/protein_map.tsv", "protein_map", "one row per mapped protein")])


def st5():
    st_release("ST5_neighborhoods_and_organisation", "Neighborhoods, bait clusters, compartment cores and background",
               ["The 20 neighborhoods of the proximity map, the 15 bait clusters, compartment-associated cores of "
                "reproducibly co-called proteins, and broadly bound background proteins."],
               [("3_organisation/neighbourhoods.tsv", "neighborhoods", "the 20 neighborhoods"),
                ("3_organisation/bait_clusters.tsv", "bait_clusters", "bait genes and their cluster"),
                ("3_organisation/compartment_cores.tsv", "compartment_cores", "compartment-associated cores"),
                ("3_organisation/background_proteins.tsv", "background_proteins", "broadly bound background proteins")])


def st7():
    st_release("ST7_disease", "Disease genes and proximity neighborhoods",
               ["Enrichment of Mendelian (OMIM), ClinVar, GWAS and cancer gene sets in each neighborhood, adjusted for "
                "bait coverage and annotation score; performance of neighbor-based disease-gene prediction; ranked "
                "candidates; and the ClinVar check of top candidates outside the training set."],
               [("4_applications/disease_enrichment.tsv", "disease_enrichment", "all neighborhood x gene-set tests"),
                ("4_applications/disease_prediction_performance.tsv", "prediction_performance", "ROC AUC by disease class"),
                ("4_applications/disease_candidates.tsv", "disease_candidates", "ranked candidates"),
                ("4_applications/disease_candidates_clinvar_check.tsv", "clinvar_check", "ClinVar check")])


# ---------------------------------------------------------------------------------------------------------------- ST6
def st6():
    from table_new_predictions import summary_numbers   # README numbers from the current outputs (2026-12-26)
    n = summary_numbers()
    src = f"{R}/BaitInteractomes/Manuscript/Supplementary_Table_new_predictions.xlsx"
    agree = ("whether the reference places the protein in the predicted compartment (agrees), elsewhere (differs) or "
             "does not cover it (blank)")
    cols_desc = {
        "Protein": "Gene symbol", "Protein name": "UniProt protein name",
        "Predicted compartment": "Broad compartment assigned by the proximity map",
        "Neighborhood": "NMF neighborhood assigned by the proximity map", "Confidence": "Map confidence tier (Methods)",
        "Map score": "Share of the protein's NMF weight in its neighborhood",
        "Reproducibility": "Fraction of bait-resampled refits giving the same compartment",
        "Baits calling": "Atlas bait genes that call the protein", "Projects calling": "Projects that call the protein",
        "Category": "How the prediction relates to UniProt: no UniProt location; UniProt general location only (a "
                    "location such as 'Membrane' or 'Secreted' that maps to no specific compartment); or contradicts "
                    "UniProt",
        "UniProt location": "UniProt subcellular location (full annotation)",
        "HPA location": "Human Protein Atlas immunofluorescence location", "HPA reliability": "HPA reliability grade",
        "HPA": "HPA immunofluorescence (all reliability grades): " + agree,
        "Human Cell Map localization": "Human Cell Map NMF localization ('not localized' when absent); by definition "
                                       "it never supports the predicted compartment; not used as independent evidence "
                                       "because its projects are part of the atlas input",
        "OpenCell": "OpenCell live-cell imaging (Cho et al., 2022; all annotation grades): " + agree,
        "OpenCell compartments": "OpenCell compartments",
        "Organelle-IP": "Organelle-IP, uninfected HEK293T (Hein et al., 2025): " + agree + "; atlas nucleolus, "
                        "cytoskeleton and Golgi compared as nucleus, cytosol and plasma membrane, as merged by the authors",
        "Organelle-IP label": "Organelle-IP low-resolution label",
        "Independent agreements": "Number of the three independent references (HPA, OpenCell, organelle-IP) that agree",
        "Independent conflicts": "Number of the three independent references (HPA, OpenCell, organelle-IP) that differ",
        "UniProt: secreted": "UniProt lists the protein as secreted; ER or Golgi assignments may reflect the secretory "
                             "route", "Poorly characterized": "UniProt annotation score <= 3 or uncharacterized family name",
        "Nearest map neighbors": "The ten most similar proteins by cosine similarity of bait profiles"}
    sheets = []
    for s, d in (("All new predictions", "all new predictions"),
                 ("Prioritized", "high/medium confidence, >= 1 independent agreement, no conflict"),
                 ("No UniProt location", "no UniProt subcellular location"),
                 ("UniProt general only", "UniProt gives only a general location")):
        df = pd.read_excel(src, sheet_name=s)
        desc = {c: cols_desc.get(c, "") for c in df.columns}
        sheets.append((s.replace(" ", "_").lower(), df, desc, d))
    vc = rel("4_applications/validation_candidates.tsv")
    sheets.append(("validation_candidates", vc, rel_cols("4_applications/validation_candidates.tsv", vc),
                   "shortlist for experimental validation of map localizations"))
    write("ST6_new_localization_predictions", "New localization predictions of the Human Proximity Atlas",
          ["A new prediction is a protein assigned to a compartment by the proximity map (high, medium or low "
           "confidence) when that compartment is supported neither by UniProt (full annotation) nor by the Human Cell "
           "Map; compared as broad compartments (Methods). This is the definition of new assignments in the temporal "
           "hold-out (Fig. 5b) and the imaging analysis (Fig. 5g). "
           f"{n['n_new']} of the {n['n_map']} assigned proteins meet it ({n['n_hm']} of high or medium confidence).",
           "Caution: as a group, new assignments of the map built from projects released before 2023 did not replicate "
           f"in later projects (odds ratio {n['odds']}; Fig. 5b), and new assignments did not agree with imaging above chance "
           "(Fig. 5g); they are hypotheses for testing. Independent-evidence columns, none used to build or name the "
           "map: HPA immunofluorescence, OpenCell (Cho et al., 2022) and organelle-IP (Hein et al., 2025)."], sheets)


# ---------------------------------------------------------------------------------------------------------------- ST8
WT1_EXCLUDE = {"PAX3-FOXO1"}   # fusion-oncoprotein bait left out of the WT1 reference-bait comparisons (2026-12-14)


def st8():
    w = pd.read_csv(f"{WQ}/wt1_comparison.tsv", sep="\t")
    w_d = {"comparison_id": "Atlas comparison (WT1 -KTS induced versus mock)", "bait_gene": "Bait gene",
           "prey": "Tested protein", "max_logFC": "Maximum log2 fold change over the intensity tests",
           "FinaladjP_FisherCorrected": "ProxLabToolkit combined adjusted P (dependence-corrected Fisher)",
           "n_methods_hit": "Intensity tests significant", "Fused_Score": "ProxLabToolkit fused count x intensity score",
           "called": "Called by the default rule", "known_partner":
           "Known WT1 interactor from non-proximity evidence (BioGRID, IntAct, BioPlex, HuRI, CORUM)"}
    en = pd.read_csv(f"{WQ}/neighbourhood_enrichment.tsv", sep="\t")
    en_d = {"neighbourhood": "Neighborhood of the held-out map (map rebuilt without WT1)", "compartment": "Compartment",
            "called": "WT1 calls in the neighborhood", "tested": "WT1-tested proteins in the neighborhood",
            "frac_called": f"Share of the {int(en.called.sum())} WT1 calls that have a held-out neighborhood (of 340 calls)",
            "frac_tested": f"Share of the {int(en.tested.sum()):,} tested proteins that have a held-out neighborhood (of 2,253 tested): on the "
                           "held-out map and outside any low-specificity component",
            "odds_ratio": "Fisher's exact odds ratio", "P": "Fisher's exact P", "FDR": "Benjamini-Hochberg FDR",
            "fold": "frac_called / frac_tested (Fig. 6d)"}
    pl = pd.read_csv(f"{WQ}/bait_placement.tsv", sep="\t")
    pl_d = {"neighbourhood": "Neighborhood", "share": "Share of the WT1 bait's non-negative least-squares weights"}
    nb = pd.read_csv(f"{WQ}/nearest_baits.tsv", sep="\t")
    nb = nb[~nb.bait.isin(WT1_EXCLUDE)].sort_values("overlap", ascending=False).reset_index(drop=True)
    nb_d = {"bait": "Atlas bait gene", "shared": "Partners shared with WT1", "n_partners": "Partners of the bait",
            "overlap": "Otsuka-Ochiai overlap of partner lists (Fig. 6e)", "function_class": "Bait function class"}
    cos = pd.read_csv(f"{WQ}/ranking/P2_bait_cosine_full_vs_masked.tsv", sep="\t")
    cos = cos[~cos.bait_gene.isin(WT1_EXCLUDE)].copy()        # re-ranked without the excluded bait, as Supp. Fig. 15b
    cos["rank_full"], cos["rank_masked"] = (cos.cosine_full.rank(ascending=False),
                                            cos.cosine_masked.rank(ascending=False))
    cos = cos.sort_values("rank_full").reset_index(drop=True)
    cos_d = {"bait_gene": "Atlas bait gene", "cosine_full": "Cosine between WT1 and bait neighborhood weights "
             "(Supplementary Fig. 14d)", "cosine_masked": "Same, weak component masked", "rank_full": "Rank (1 = closest)",
             "rank_masked": "Rank with the weak component masked"}
    nn = pd.read_csv(f"{WQ}/network_nodes.tsv", sep="\t")
    nn_d = dict(w_d, n_other_baits="Other atlas bait genes calling the protein (Fig. 6f)",
                neighbourhood="Held-out neighborhood", compartment="Compartment")
    ne = pd.read_csv(f"{WQ}/network_edges.tsv", sep="\t")
    ne_d = {"a": "Partner", "b": "Partner", "cobinding": "Cosine of the two proteins' atlas binding profiles (edge if "
            ">= 0.5)", "string": "STRING v12 combined score (>= 700 shown)"}
    rk = pd.read_csv(f"{WQ}/ranking/P3_ranking_all_calls.tsv", sep="\t")
    rk_d = {"prey": "WT1 call", "max_logFC": "WT1 log2 fold change", "Fused_Score": "Fused score",
            "other_bait_calls": "Other atlas bait genes calling the protein (raw count, as in Fig. 6)",
            "other_bait_quantified": "Other atlas bait genes whose comparisons quantified the protein",
            "frac_other": "other_bait_calls / other_bait_quantified (rarity)",
            "sparse_quantification": "Quantified for < 50 other bait genes",
            "atlas_mappable": "Protein is on the held-out map", "heldout_neighbourhood": "Held-out neighborhood",
            "heldout_neighbourhood_masked": "Neighborhood with the weak component masked",
            "rank_WT1_only_all340": "Rank by log2 fold change among all 340 calls (unmapped proteins keep this rank)",
            "rank_A": "Ranking A, WT1 enrichment (log2 fold change), among mappable calls (Fig. 6c)",
            "rank_B": "Ranking B, rarity across other baits (ascending frac_other)",
            "rank_C": "Ranking C, WT1 enrichment + atlas context (mean of the percentile ranks of log2 fold change and "
                      "atlas_score; Fig. 6c)",
            "atlas_score": "Dot product of the protein's normalized held-out NMF weights with the WT1 neighborhood "
                           "profile (positive log2 enrichment of mean weight among calls over tested proteins, pseudocount "
                           "0.01), built leaving the protein out",
            "rank_C_masked": "Ranking C with the weak component masked", "rank_C_fused": "Ranking C with fused score "
            "in place of log2 fold change", "HC_rank_A": "Ranking A among the 60 high-confidence calls",
            "HC_rank_B": "Ranking B among high-confidence calls", "HC_rank_C": "Ranking C among high-confidence calls "
            "(profile from high-confidence calls)", "high_confidence": "Fused score >= 0.95",
            "promoted_vs_both": "In the ranking-C top 20 but outside both the A and B top 20s",
            "promotion_survives_mask": "Also in the ranking-C top 20 with the weak component masked",
            "promotion_survives_HC": "Also promoted among high-confidence calls"}
    sc = pd.read_csv(f"{WQ}/ranking/P3_shortlist_changes.tsv", sep="\t")
    sc_d = {"analysis": "primary, weak component masked, high-confidence calls only, fused score",
            "candidates": "Calls ranked", "C_not_in_A": "Ranking-C top 20 not in the ranking-A top 20",
            "C_not_in_B": "Ranking-C top 20 not in the ranking-B top 20", "C_not_in_A_or_B": "Not in either",
            "C_not_in_A_or_B_proteins": "Those proteins"}
    pf = pd.read_csv(f"{WQ}/ranking/P3_wt1_profiles.tsv", sep="\t").rename(columns={"Unnamed: 0": "neighbourhood"})
    pf_d = {c: "Positive log2 enrichment of mean NMF weight among WT1 calls over tested proteins" for c in pf.columns}
    pf_d["neighbourhood"] = "Neighborhood"
    mp = pd.read_csv(f"{WQ}/ranking/P1_matched_pairs.tsv", sep="\t")
    mp_d = {"published_id": "Published map component", "published_name": "Its neighborhood name",
            "heldout_id": "Matched held-out component (one-to-one Hungarian matching)",
            "r": "Correlation of protein weights over the 7,012 shared proteins",
            "shared_proteins": "Proteins in both maps", "published_best_heldout": "Held-out component best correlated "
            "with the published component", "published_best_heldout_r": "Its correlation",
            "published_next_heldout": "Best held-out component other than the match", "published_next_heldout_r": "r",
            "heldout_best_published": "Published component best correlated with the held-out component",
            "heldout_best_published_r": "r", "heldout_next_published": "Best published component other than the match",
            "heldout_next_published_r": "r", "resampling_recovery_rate":
            "Fraction of bait-resampled refits of the full map recovering the component (cosine >= threshold)",
            "resampling_median_cosine": "Median cosine to the matched component over the refits"}
    em = pd.read_csv(f"{WQ}/ranking/P2_enrichment_full_vs_masked.tsv", sep="\t")
    em_d = {c: ("Component kept: " if c.endswith("_full") else "Weak component masked: " if c.endswith("_masked")
                else "") + c.replace("_full", "").replace("_masked", "") for c in em.columns}
    em_d["neighbourhood"] = "Neighborhood"
    write("ST8_WT1_query", "WT1 proximity labeling queried against the atlas",
          ["WT1 (-KTS) miniTurbo proximity labeling in conditionally immortalized human podocytes, induced versus mock, scored with ProxLabToolkit and "
           "queried against a proximity map rebuilt without the WT1 comparison (held-out map). " + RULE,
           "Rankings were prespecified: A, WT1 enrichment; B, rarity across other baits; C, WT1 enrichment plus atlas "
           "context. Primary comparison on the 323 atlas-mappable calls; sensitivity analyses with the weakest held-out "
           f"component masked (published '{mp.iloc[0].published_name}', matched r = {mp.iloc[0].r:.2f}), on the "
           f"{len(nn)} high-confidence calls and with fused score.",
           "The fusion-oncoprotein bait PAX3-FOXO1 is left out of the reference-bait comparisons "
           "(nearest_baits_overlap, nearest_baits_cosine), as in Fig. 6e and Supplementary Figs 14d and 15b."],
          [("tested_proteins", w, w_d, "all 2,253 proteins tested in the WT1 comparison"),
           ("neighborhood_enrichment", en, en_d, "WT1 calls by held-out neighborhood (Fig. 6d)"),
           ("bait_placement", pl, pl_d, "WT1 bait weights over neighborhoods (Fig. 6d, right column)"),
           ("nearest_baits_overlap", nb, nb_d, "atlas baits by partner overlap with WT1 (Fig. 6e; Supplementary Fig. 14d)"),
           ("nearest_baits_cosine", cos, cos_d, "atlas baits by neighborhood-weight similarity (Supplementary Figs 14d and 15b)"),
           ("partner_network_nodes", nn, nn_d, "the 60 high-confidence partners (Fig. 6f; Supplementary Fig. 14e)"),
           ("partner_network_edges", ne, ne_d, "co-binding and STRING edges (Fig. 6f)"),
           ("ranking_all_calls", rk, rk_d, "all 340 calls with the three rankings and sensitivity ranks (Fig. 6c; Supplementary Fig. 15c,d)"),
           ("ranking_shortlist_changes", sc, sc_d, "entries into the atlas-assisted top 20"),
           ("ranking_wt1_profiles", pf, pf_d, "WT1 neighborhood profiles used for the atlas score"),
           ("heldout_matched_pairs", mp, mp_d, "the 20 matched component pairs, best alternatives, resampling"),
           ("enrichment_kept_vs_masked", em, em_d, "Fig. 6d enrichment with the weak component kept or masked (Supplementary Fig. 15a)")])


# ---------------------------------------------------------------------------------------------------------------- ST9
def st9():
    al = pd.read_csv(f"{CH}/cooccupancy_all_datasets.tsv", sep="\t")
    al_d = {"file": "ENCODE peak file (GRCh38 IDR thresholded peaks)", "experiment": "ENCODE experiment",
            "target": "ChIP target", "cell": "Biosample", "peaks": "Peaks on chr1-22, X",
            "observed": "Fraction of WT1 distal sites overlapping >= 1 peak",
            "expected": "Same fraction for random distal sites (10x, same exclusions)", "enrichment": "observed / expected",
            "rank_all": "Rank among all datasets", "pct_all": "Percentile among all datasets (100 = most enriched)",
            "pct_within_cell": "Percentile among datasets of the same cell line (cell lines with >= 20 datasets)",
            "rank_nonHEK293": "Rank among datasets outside HEK293/HEK293T",
            "pct_nonHEK293": "Percentile among datasets outside HEK293/HEK293T",
            "BioID": "Target in the WT1 BioID: called, tested but not called, or not tested",
            "regulator": "Target annotated as a transcription or chromatin regulator"}
    bt = pd.read_csv(f"{CH}/cooccupancy_by_target.tsv", sep="\t")
    bt_d = {"target": "ChIP target", "enrichment": "Median enrichment over the target's datasets",
            "pct_all": "Median percentile, all datasets", "pct_nonHEK293": "Median percentile outside HEK293/HEK293T",
            "pct_within_cell": "Median within-cell-line percentile", "datasets": "Datasets",
            "BioID": al_d["BioID"], "regulator": al_d["regulator"]}
    sheets = [("cooccupancy_all_datasets", al, al_d, "WT1 distal-site overlap for every ENCODE TF ChIP-seq dataset"),
              ("cooccupancy_by_target", bt, bt_d, "summary per ChIP target")]
    extra = [("motif_prevalence.tsv", "motif_prevalence", "% of sites with >= 1 motif instance (HOMER annotatePeaks)",
              {"motif": "HOMER known motif (AP1_any = AP-1, JunB or Fosl2; WT1_any = WT1 or Egr1)",
               "pct_WT1_distal": "% of WT1 distal sites", "pct_HEK293_background":
               "% of 20,000 distal peaks of other HEK293 ChIP-seq experiments (accessible background)",
               "pct_WT1_proximal": "% of WT1 promoter-proximal / CpG-island sites",
               "odds_ratio_distal_vs_background": "Fisher's exact odds ratio, WT1 distal vs background", "P": "Fisher P"}),
             ("motif_cobinding.tsv", "chip_cobinding", "overlap of WT1 distal sites with AP-1 or EP300 ChIP peaks",
              {"peak_set": "Union of ENCODE peaks for AP-1 factors (JUN, JUNB, JUND, FOS, FOSL1, FOSL2, ATF3) or EP300, "
                           "any cell line", "datasets": "ENCODE datasets in the union",
               "pct_WT1_distal": "% of WT1 distal sites overlapping", "pct_WT1_with_AP1_motif": "% of those with an AP-1 motif",
               "pct_WT1_without_AP1_motif": "% of those without", "pct_HEK293_background": "% of background sites",
               "pct_background_with_AP1_motif": "% of background sites with an AP-1 motif",
               "pct_background_without_AP1_motif": "% of background sites without"}),
             ("motif_signal_by_class.tsv", "signal_by_motif_class", "WT1 ChIP signal of distal sites by motif class",
              {"class": "Motif class", "size": "Sites", "median": "Median WT1 signalValue", "mean": "Mean signalValue"}),
             ("motif_by_signal_decile.tsv", "motif_by_signal_decile", "motif presence by WT1 signal decile",
              {"signal_decile": "Decile of WT1 signalValue (1 = weakest)", "sites": "Sites", "pct_AP1": "% with AP-1 motif",
               "pct_WT1": "% with WT1/EGR motif", "median_signal": "Median signalValue"})]
    for f, s, d, desc in extra:
        if os.path.exists(f"{CH}/{f}"):
            sheets.append((s, pd.read_csv(f"{CH}/{f}", sep="\t"), desc, d))
    for tag, lab in (("homer_genomic_bg", "GC-matched random genomic background"),
                     ("homer_hek293_bg", "distal peaks of other HEK293 ChIP-seq experiments")):
        f = f"{CH}/{tag}/knownResults.txt"
        if os.path.exists(f):
            k = pd.read_csv(f, sep="\t")
            k.columns = [c.split("(")[0].strip() if c.startswith(("# of", "% of")) else c for c in k.columns]
            k = k.iloc[:, :9]
            sheets.append((f"motifs_{tag.split('_')[1]}_bg", k, {c: "HOMER known-motif enrichment output" for c in k.columns},
                           f"HOMER known motifs at WT1 distal sites vs {lab}"))
    about = ["WT1 ChIP-seq in HEK293 (ENCODE ENCSR966PJJ, ENCFF006ZKN; the cell line of the WT1 BioID): peak summits "
             "+/- 100 bp; distal sites exclude 2 kb around GENCODE v48 TSSs, CpG islands, the ENCODE blacklist and "
             "assembly gaps (12,971 of 26,060 sites).",
             "Co-occupancy with every released human ENCODE TF ChIP-seq experiment (3,445 datasets, 1,132 targets, 187 "
             "cell types; one IDR thresholded peak file each). Most datasets are from other cell lines, so within-cell-line "
             "percentiles are given; HEK293 datasets rank highest because they share the cell line.",
             "Motifs: HOMER findMotifsGenome.pl (hg38, -size given, known motifs) at WT1 distal sites against a GC-matched "
             "random genomic background and against distal peaks of other HEK293 ChIP-seq experiments (accessible "
             "chromatin of the same cell line, the more stringent comparison); per-site motif counts from annotatePeaks.pl.",
             "Scripts: Scripts/WT1ChIPcooccupancy/wt1_chip_cooccupancy.py and wt1_motif_signal.py."]
    if len(sheets) == 2:
        about.append("Motif sheets: pending (HOMER run not finished when this table was written).")
    os.makedirs(f"{OUT}/not_used", exist_ok=True)
    write("not_used/ST9_WT1_ChIP_cooccupancy", "Co-occupancy of WT1-bound sites with other transcription factors", about, sheets)


TABLES = {"ST1": st2, "ST2": st1, "ST3": st3, "ST4": st4, "ST5": st5, "ST6": st6, "ST7": st7, "ST8": st8, "ST9": st9}

if __name__ == "__main__":
    for k in (sys.argv[1:] or [t for t in TABLES if t != "ST9"]):
        TABLES[k]()
