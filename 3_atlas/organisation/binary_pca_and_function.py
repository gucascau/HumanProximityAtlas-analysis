#!/usr/bin/env python3
"""Binary bait interactomes, their PCA, and a functional classification of baits and binding proteins.

Input: Results/BaitInteractomes/integrated/long_results.tsv.gz (integrate_ok_results.py), UniProt
annotation of the reviewed human proteome (Datasets/Annotations/uniprot_human_swissprot_annotations.tsv.gz).

1. Binding proteins: per comparison, preys with FinaladjP_FisherCorrected <= ADJ_P and max_logFC > LOGFC
   (enriched in the bait); the bait itself is removed from its own profile.
2. PCA of the comparisons x binding-protein 0/1 matrix (proteins bound in >= MIN_N comparisons):
   'binary' = 0/1 as is; 'binary_l2' = each comparison scaled to unit length (cosine geometry), so
   baits with many binders do not dominate. Both centred.
3. Functional class of every bait and binding protein from UniProt keywords: one primary class by the
   priority in FUNCTION (most specific first), all matching classes in function_all; proteins with no matching
   keyword fall back to GO molecular function, then biological process (FUNCTION_GO_*; function_source says which); primary
   localization from UniProt subcellular-location keywords (priority LOCATION), all in location_all.

Results/BaitInteractomes/integrated/
  binary/binding_proteins.tsv.gz          comparison x binding protein (long), with prey function
  binary/matrix_binary.tsv.gz             binding protein x comparison 0/1
  binary/pca_{binary,binary_l2}.{png,pdf}, pca_scores_*.tsv, pca_loadings_*.tsv, pca_variance_*.tsv
  annotation/protein_function_classes.tsv every bait / binding protein: classes + UniProt fields
  annotation/bait_function_summary.tsv    bait class x binding-protein class counts
  pca/pca_fused_score_{top50,raw}.{png,pdf}  Fused_Score PCAs (integrate_ok_results.py) redrawn with the same
                                          collection / function / localization panels as the binary PCA
Usage: python3 binary_pca_and_function.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MIN_METHODS = 3   # ProxLabToolkit call: adj. P <= 0.05, logFC > 0.25 and >= 3 intensity methods agree

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
UNI = f"{B}/Datasets/Annotations/uniprot_human_swissprot_annotations.tsv.gz"
HGNC = f"{B}/Datasets/ProxLabelTest/HGNC/hgnc_complete_set.txt"
ADJ_P, LOGFC, MIN_N = 0.05, 0.25, 3

# (class, UniProt keywords) - first match wins
# Function class: first matching rule, in this order, on the protein's UniProt keywords (KW); proteins with no
# matching keyword fall back to GO molecular function terms, then GO biological process terms (FUNCTION_GO, regex,
# same class names). Order resolves proteins with several classes (e.g. a secreted protease stays a protease).
FUNCTION = [
    ("Kinase", ["Kinase"]),
    ("Phosphatase", ["Protein phosphatase"]),
    ("Ubiquitin system", ["Ubl conjugation pathway", "Proteasome"]),
    ("Chromatin regulator", ["Chromatin regulator"]),
    ("Transcription regulator", ["Transcription regulation", "Activator", "Repressor"]),
    ("Translation", ["Ribosomal protein", "Protein biosynthesis", "Initiation factor", "Elongation factor"]),
    ("RNA processing", ["mRNA processing", "mRNA splicing", "rRNA processing", "Ribonucleoprotein",
                        "mRNA transport", "RNA-binding", "Ribosome biogenesis", "tRNA processing"]),
    ("DNA replication/repair", ["DNA replication", "DNA repair", "DNA damage", "DNA recombination"]),
    ("Transcription regulator", ["DNA-binding", "Zinc-finger"]),
    ("GTPase/regulator", ["GTP-binding", "GTPase activation", "Guanine-nucleotide releasing factor"]),
    ("Respiratory chain/OXPHOS", ["Respiratory chain", "Electron transport", "Oxidative phosphorylation"]),
    ("Chaperone/protease", ["Chaperone", "Protease"]),
    ("Cell cycle/division", ["Cell cycle", "Cell division", "Mitosis"]),
    ("Membrane trafficking", ["Protein transport", "ER-Golgi transport", "Endocytosis", "Exocytosis",
                              "Autophagy"]),
    ("Cytoskeleton/motor", ["Actin-binding", "Microtubule", "Motor protein", "Intermediate filament",
                            "Cytoskeleton"]),
    ("Adhesion/junction", ["Cell adhesion", "Cell junction", "Tight junction", "Gap junction"]),
    ("Receptor/signaling", ["Receptor", "Transducer"]),
    ("Transporter/channel", ["Ion channel", "Ion transport", "Transport"]),
    ("Metabolic enzyme", ["Oxidoreductase", "Transferase", "Hydrolase", "Lyase", "Isomerase", "Ligase",
                          "Translocase"]),
    # added 2026-11-08; placed last so they only classify proteins no earlier rule covers
    ("Immunity", ["Immunity", "Innate immunity", "Adaptive immunity", "Inflammatory response", "Antiviral defense"]),
    ("Receptor/signaling", ["Apoptosis", "Wnt signaling pathway", "Notch signaling pathway",
                            "Signal transduction inhibitor", "Necrosis"]),
    ("Secreted/extracellular", ["Secreted", "Extracellular matrix", "Protease inhibitor", "Cytokine",
                                "Growth factor", "Hormone"]),
]
# GO fallback (only for proteins with no matching keyword). Molecular function first, then biological process.
# Broad terms ("RNA binding", "catalytic activity") come last so that a more specific term wins.
FUNCTION_GO_MF = [
    ("Kinase", r"\bkinase activity"),
    ("Phosphatase", r"phosphatase activity"),
    ("Ubiquitin system", r"ubiquitin|SUMO|NEDD8|proteasome"),
    ("Chromatin regulator", r"histone|chromatin|nucleosom"),
    ("Transcription regulator", r"DNA-binding transcription|transcription coregulator|transcription coactivator|"
                                r"transcription corepressor|cis-regulatory region sequence-specific"),
    ("Translation", r"translation (initiation|elongation|release|regulator)|structural constituent of ribosome"),
    ("DNA replication/repair", r"damaged DNA|DNA helicase|DNA polymerase|DNA clamp|DNA replication origin"),
    ("GTPase/regulator", r"GTPase|guanyl-nucleotide exchange|GTP binding"),
    ("Chaperone/protease", r"peptidase activity|unfolded protein binding|protein folding chaperone|heat shock protein binding"),
    ("Cytoskeleton/motor", r"actin|microtubule|tubulin|cytoskeletal|motor activity|myosin|dynein|kinesin|spectrin"),
    ("Adhesion/junction", r"cell adhesion|cadherin|integrin binding|cell-cell adhesion"),
    ("Secreted/extracellular", r"cytokine activity|growth factor activity|hormone activity|"
                               r"extracellular matrix structural|peptidase inhibitor|endopeptidase inhibitor"),
    ("Receptor/signaling", r"receptor activity|signaling receptor|signaling adaptor|kinase regulator activity|"
                           r"kinase inhibitor activity|phosphatase regulator activity|scaffold activity"),
    ("Transporter/channel", r"transmembrane transporter|channel activity|transporter activity|carrier activity"),
    ("Membrane trafficking", r"SNARE|clathrin|COPII|COPI\b|Rab GTPase binding|phosphatidylinositol.*binding"),
    ("Metabolic enzyme", r"(oxidoreductase|transferase|hydrolase|lyase|isomerase|ligase|dehydrogenase|reductase|"
                         r"synthase|synthetase|oxidase|esterase|lipase|deacylase|deaminase|mutase|catalytic) activity"),
    ("RNA processing", r"RNA binding|mRNA|rRNA|tRNA|snRNA|snoRNA|spliceosom"),
]
FUNCTION_GO_BP = [
    ("Immunity", r"immune|inflammatory response|defense response to (virus|bacterium)|antigen processing"),
    ("DNA replication/repair", r"DNA repair|DNA replication|double-strand break"),
    ("Cell cycle/division", r"cell cycle|cell division|mitotic|chromosome segregation"),
    ("Membrane trafficking", r"vesicle-mediated transport|endocytosis|exocytosis|autophagy|protein transport|"
                             r"Golgi vesicle|endosomal transport|vesicle fusion|protein targeting"),
    ("RNA processing", r"mRNA processing|RNA splicing|rRNA processing|ribosome biogenesis|tRNA processing"),
    ("Translation", r"\btranslation\b|translational"),
    ("Transcription regulator", r"regulation of transcription|transcription by RNA polymerase"),
    ("Receptor/signaling", r"signal transduction|signaling pathway|apoptotic process|cell surface receptor"),
    ("Cytoskeleton/motor", r"cytoskeleton organization|actin filament|microtubule"),
    ("Adhesion/junction", r"cell adhesion|cell junction"),
    ("Metabolic enzyme", r"metabolic process|biosynthetic process|catabolic process"),
]
LOCATION = [
    ("Mitochondrion", ["Mitochondrion"]),
    ("Peroxisome", ["Peroxisome"]),
    ("Endoplasmic reticulum", ["Endoplasmic reticulum"]),
    ("Golgi", ["Golgi apparatus"]),
    ("Endosome/lysosome", ["Endosome", "Lysosome"]),
    ("Plasma membrane/junction", ["Cell membrane", "Cell junction", "Tight junction", "Gap junction"]),
    ("Cytoskeleton", ["Cytoskeleton"]),
    ("Nucleus", ["Nucleus"]),
    ("Cytoplasm", ["Cytoplasm"]),
    ("Secreted", ["Secreted"]),
]
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#b4b2a9"


def annotation():
    u = pd.read_csv(UNI, sep="\t", dtype=str).fillna("")
    u["kw"] = u.Keywords.str.split(";").apply(set)
    by_gene = {}
    for r in u.itertuples():                      # primary symbol(s) first, then synonyms
        for g in re.split(r"[ ;]+", r[3]):          # e.g. "HBA1; HBA2" for identical paralogues
            if g:
                by_gene.setdefault(g, r.Index)
    for r in u.itertuples():
        for s in re.split(r"[ ;]+", r[4]):
            if s:
                by_gene.setdefault(s, r.Index)
    if os.path.exists(HGNC):                      # current HGNC symbol -> its previous symbols in UniProt
        h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "prev_symbol"]).fillna("")
        for r in h.itertuples():
            if r.symbol not in by_gene:
                for p in r.prev_symbol.split("|"):
                    if p in by_gene:
                        by_gene[r.symbol] = by_gene[p]
                        break
    return u, by_gene


def classify(kw, rules):
    hits = list(dict.fromkeys(c for c, words in rules if kw & set(words)))
    return (hits[0] if hits else "Other/unclassified"), ";".join(hits)


def classify_go(mf, bp):
    """GO fallback for proteins without a matching keyword: first matching MF rule, else first matching BP rule."""
    for terms, rules, src in ((mf, FUNCTION_GO_MF, "GO molecular function"), (bp, FUNCTION_GO_BP, "GO biological process")):
        t = re.sub(r"\[GO:\d+\]", "", terms or "")
        for c, rx in rules:
            if re.search(rx, t, flags=re.I):
                return c, src
    return "Other/unclassified", ""


def annotate(genes, u, by_gene):
    rows = []
    for g in sorted(genes):
        i = by_gene.get(g)
        if i is None:
            rows.append(dict(gene=g, function_class="Not in UniProt", location_class="Not in UniProt"))
            continue
        r = u.loc[i]
        f, fa = classify(r.kw, FUNCTION)
        src = "UniProt keyword" if fa else ""
        if not fa:
            f, src = classify_go(r["Gene Ontology (molecular function)"], r["Gene Ontology (biological process)"])
        lc, la = classify(r.kw, LOCATION)
        rows.append(dict(gene=g, function_class=f, function_source=src, function_all=fa, location_class=lc,
                         location_all=la,
                         uniprot=r.Entry, protein_name=r["Protein names"][:150],
                         protein_family=r["Protein families"], keywords=r.Keywords))
    return pd.DataFrame(rows)


def pca(b, l2):
    x = b.values.astype(float)
    if l2:
        x = x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)
    x = x - x.mean(axis=0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    k = 10
    sc = pd.DataFrame(u[:, :k] * s[:k], index=b.index, columns=[f"PC{i + 1}" for i in range(k)])
    ld = pd.DataFrame(vt[:k].T, index=b.columns, columns=sc.columns)
    return sc, ld, var


def panel(ax, sc, col, var, title):
    lv = sc[col].fillna("NA")
    order = [v for v in lv.value_counts().index if v not in ("NA", "Other/unclassified", "Not in UniProt")]
    keep = order[:len(SLOTS)]
    grey = ~lv.isin(keep)
    if grey.any():
        ax.scatter(sc.PC1[grey], sc.PC2[grey], s=14, c=OTHER, linewidths=0.4, edgecolors="white",
                   label=f"other / unclassified (n={grey.sum()})", zorder=1)
    for i, v in enumerate(keep):
        sel = lv == v
        ax.scatter(sc.PC1[sel], sc.PC2[sel], s=18, c=SLOTS[i], linewidths=0.4, edgecolors="white",
                   label=f"{v} (n={sel.sum()})", zorder=2)
    ax.set_xlabel(f"PC1 ({var[0] * 100:.1f}%)")
    ax.set_ylabel(f"PC2 ({var[1] * 100:.1f}%)")
    ax.set_title(title, loc="left", fontsize=11)
    ax.grid(color="#e8e7e2", linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))


def main():
    for d in ("binary", "annotation"):
        os.makedirs(f"{IN}/{d}", exist_ok=True)
    comp = pd.read_csv(f"{IN}/comparisons.tsv", sep="\t").set_index("comparison_id")
    long = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t",
                       usecols=["comparison_id", "bait_gene", "prey", "max_logFC", "FinaladjP_FisherCorrected", "n_methods_hit",
                                "Fused_Score", "Confidence"])
    bind = long[(long.FinaladjP_FisherCorrected <= ADJ_P) & (long.max_logFC > LOGFC) & (long.n_methods_hit >= MIN_METHODS) &
                (long.prey != long.bait_gene)]

    u, by_gene = annotation()
    ann = annotate(set(bind.prey) | set(comp.bait_gene), u, by_gene)
    ann.to_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t", index=False)
    a = ann.set_index("gene")
    bind = bind.join(a[["function_class", "location_class"]], on="prey")
    bind.to_csv(f"{IN}/binary/binding_proteins.tsv.gz", sep="\t", index=False)

    b = pd.crosstab(bind.comparison_id, bind.prey).clip(upper=1)
    b = b.reindex(comp.index, fill_value=0)
    b = b.loc[:, b.sum() >= MIN_N]
    b.T.to_csv(f"{IN}/binary/matrix_binary.tsv.gz", sep="\t")
    n_bind = b.sum(axis=1)

    meta = comp[["bait_gene", "collection", "dataset", "comparison", "proteins_tested"]].copy()
    meta["n_binding"] = bind.groupby("comparison_id").size().reindex(meta.index).fillna(0).astype(int)
    meta["bait_function"] = meta.bait_gene.map(a.function_class)
    meta["bait_location"] = meta.bait_gene.map(a.location_class)

    for tag, l2 in (("binary", False), ("binary_l2", True)):
        sc, ld, var = pca(b, l2)
        sc = meta.join(sc)
        sc.to_csv(f"{IN}/binary/pca_scores_{tag}.tsv", sep="\t")
        ld.to_csv(f"{IN}/binary/pca_loadings_{tag}.tsv", sep="\t")
        pd.DataFrame({"PC": [f"PC{i + 1}" for i in range(len(var))], "variance_explained": var}).head(20) \
          .to_csv(f"{IN}/binary/pca_variance_{tag}.tsv", sep="\t", index=False)
        fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
        panel(ax[0], sc, "collection", var, "a  Collection")
        panel(ax[1], sc, "bait_function", var, "b  Bait function (UniProt keywords)")
        panel(ax[2], sc, "bait_location", var, "c  Bait localization (UniProt)")
        how = "unit-length scaled" if l2 else "0/1, unscaled"
        fig.suptitle(f"PCA of {len(b)} bait comparisons on binding proteins (adj. P <= {ADJ_P}, logFC > {LOGFC}, >= {MIN_METHODS} methods; "
                     f"{b.shape[1]} proteins bound in >= {MIN_N} comparisons; {how})",
                     x=0.01, ha="left", fontsize=12)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(f"{IN}/binary/pca_{tag}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)
        rho = sc.PC1.corr(n_bind.reindex(sc.index), method="spearman")
        print(f"[{tag}] variance PC1-5 {np.round(var[:5] * 100, 1)}; Spearman(PC1, n binding) = {rho:.2f}")
        for pc in ("PC1", "PC2"):
            print(f"  {pc} +: {', '.join(ld[pc].nlargest(8).index)} | -: {', '.join(ld[pc].nsmallest(8).index)}")

    # the Fused_Score PCAs (computed by integrate_ok_results.py, before this annotation exists) redrawn with the same
    # three panels as the binary PCA, so the two representations are coloured by the same UniProt classes
    for tag, how in (("top50", "top 50 preys per comparison, unit-length scaled"), ("raw", "all preys, unscaled")):
        f = f"{IN}/pca/pca_scores_{tag}.tsv"
        if not os.path.exists(f):
            continue
        sc = pd.read_csv(f, sep="\t", index_col=0)
        sc["bait_function"] = sc.bait_gene.map(a.function_class)
        sc["bait_location"] = sc.bait_gene.map(a.location_class)
        var = pd.read_csv(f"{IN}/pca/pca_variance_{tag}.tsv", sep="\t").iloc[:, 1].values
        var = var / 100 if var.max() > 1 else var
        fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
        panel(ax[0], sc, "collection", var, "a  Collection")
        panel(ax[1], sc, "bait_function", var, "b  Bait function (UniProt keywords / GO)")
        panel(ax[2], sc, "bait_location", var, "c  Bait localization (UniProt)")
        fig.suptitle(f"PCA of {len(sc)} bait comparisons on dual-branch Fused_Score ({how})", x=0.01, ha="left",
                     fontsize=12)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(f"{IN}/pca/pca_fused_score_{tag}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)

    summ = bind.join(meta[["bait_function"]], on="comparison_id") \
               .pivot_table(index="bait_function", columns="function_class", values="prey", aggfunc="count", fill_value=0)
    summ.to_csv(f"{IN}/annotation/bait_function_summary.tsv", sep="\t")

    print(f"binding proteins: {len(bind)} calls, {bind.prey.nunique()} proteins; per comparison median "
          f"{int(meta.n_binding.median())} (range {meta.n_binding.min()}-{meta.n_binding.max()}); "
          f"{(meta.n_binding == 0).sum()} comparisons with none")
    baits = ann[ann.gene.isin(comp.bait_gene)]
    print("bait function classes:", baits.function_class.value_counts().to_dict())
    print("bait location classes:", baits.location_class.value_counts().to_dict())
    preys = ann[ann.gene.isin(bind.prey)]
    print("binding-protein function classes:", preys.function_class.value_counts().to_dict())


if __name__ == "__main__":
    main()
