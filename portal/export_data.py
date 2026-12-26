#!/usr/bin/env python3
"""Export the integrated proximity-labelling results to the static Human Proximity Atlas website.

Writes site/data/:
  index.json            stats, compartments, neighbourhoods, search list [gene, is_bait, is_prey, compartment, n_baits]
  bait/<GENE>.json      bait: comparisons (study metadata) and binding proteins per comparison, network support,
                        core/periphery class where assessed
  protein/<GENE>.json   protein: proximity-map prediction, nearest neighbours, reference annotations, baits that
                        bind it, disease gene sets and candidate ranks
  map.json              t-SNE coordinates of the mapped proteins (7,023) with compartment and confidence
  downloads.json        the Downloads page list (release tables copied to site/downloads/)
  neighbourhoods.json   the 20 NMF components with top proteins/baits and significant disease enrichments
  studies.json          the projects (QC-passing comparisons)
  network.json          one edge per bait-protein pair for the gene network view (python3 export_data.py network)
  partnernet/<BAIT>.json partner network of each bait drawn as Fig. 6d (python3 export_data.py partnernet)
  neighbournet/<GENE>.json co-binding neighbours of every binding protein, Fig. 6d style (... neighbournet)
  query/atlas_map.json  the map for the in-browser "Query your data" page, + query/example_WT1.tsv (... query)
  query/benchmark.json  hold-out benchmark of the query (... querybench; also run by ... query)
and site/downloads/ (the release tables, gzipped). PXD058982 (re-deposit of PXD013527) is left out everywhere.
Run make_release.py first: the protein UniProt status and the downloads come from the release.
Usage: python3 export_data.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import gzip
import json
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd

B = _HPA_ROOT
IN = f"{B}/Results/BaitInteractomes/integrated"
SITE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "site")
DATA, DL = f"{SITE}/data", f"{SITE}/downloads"
DROP = "PXD058982"
VERSION = "1.0 (December 2026)"   # = release HumanProximityAtlas_v1.0: robust dependence correction + >= 3-test vote; rebuilt 2026-12-22 without 5 non-PL comparisons
REL = f"{B}/Results/BaitInteractomes/release/HumanProximityAtlas_v1.0"   # built by make_release.py
COMPARTMENTS = ["Mitochondrion", "ER / nuclear envelope", "Golgi", "Endosome / lysosome / vesicle",
                "Plasma membrane / junction", "Cytoskeleton / centrosome", "Cytosol / RNA granules", "Nucleolus",
                "Nucleus", "No prediction (low specificity)"]
CONF = ["High", "Medium", "Low", "Not assigned"]


def safe(g):
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(g))


def r(x, d=3):
    try:
        return None if pd.isna(x) else round(float(x), d)
    except (TypeError, ValueError):
        return None


def s(x):
    return None if pd.isna(x) or x == "" else str(x)


def dump(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f, separators=(",", ":"), allow_nan=False)


def main():
    for d in (f"{DATA}/bait", f"{DATA}/protein", DL):
        os.makedirs(d, exist_ok=True)
    # per-gene files are rewritten from scratch, so genes that left the atlas do not keep stale pages
    for d in (f"{DATA}/bait", f"{DATA}/protein"):
        for f in os.listdir(d):
            if f.endswith(".json"):
                os.remove(os.path.join(d, f))

    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.PXD_ID != DROP]
    proj = pd.read_csv(f"{IN}/tables/project_summary.tsv", sep="\t")
    # 2026-12-26: comparison counts as in the release and Supplementary Table 1 (recounted from the atlas; the summary
    # table gave PXD015531 117 instead of 119)
    rel_proj = pd.read_csv(f"{REL}/1_experiments/projects.tsv", sep="\t").set_index("project").comparisons_in_atlas
    proj["comparisons_qc_pass"] = proj.PXD.map(rel_proj).fillna(proj.comparisons_qc_pass).astype(int)
    proj = proj[(proj.PXD != DROP) & (proj.comparisons_qc_pass > 0)]
    pinfo = proj.set_index("PXD")
    pairs = pd.read_csv(f"{IN}/tables/bait_binding_pairs.tsv.gz", sep="\t", low_memory=False)
    pairs = pairs[pairs.PXD_ID != DROP]
    sup = pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t",
                      usecols=["bait_gene", "prey", "support_category", "supporting_sources"])
    sup = sup.set_index(["bait_gene", "prey"])
    core = pd.read_csv(f"{IN}/bait_comparison_changes/core_periphery_proteins.tsv", sep="\t")
    core = core.set_index(["bait_gene", "prey"]).cls
    ann = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").set_index("gene")
    clus = pd.read_csv(f"{IN}/heatmap/bait_clusters.tsv", sep="\t").set_index("bait_gene").cluster
    pm = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t", keep_default_na=False,
                     na_values=[""]).set_index("protein")
    comps = pd.read_csv(f"{IN}/proximity_map/nmf_components.tsv", sep="\t")
    ts = pd.read_csv(f"{IN}/proximity_map/tsne_coordinates.tsv", sep="\t", index_col=0)
    gsets = pd.read_csv(f"{IN}/disease/gene_sets.tsv", sep="\t")
    cand = pd.read_csv(f"{IN}/disease/candidates/top_candidates.tsv", sep="\t")
    enr = pd.read_csv(f"{IN}/disease/enrichment_components.tsv", sep="\t")
    status = pd.read_csv(f"{REL}/3_organisation/protein_map.tsv", sep="\t").set_index("protein").prediction_status

    # ---- studies
    studies = []
    for p in proj.itertuples():
        studies.append(dict(pxd=p.PXD, collection=s(p.collection), repository=s(p.repository),
                            massive=s(p.MassIVE_ID), pmid=s(str(p.pmid).split(".")[0]) if pd.notna(p.pmid) else None,
                            technology=s(p.technology), cell_line=s(p.cell_line),
                            comparisons=int(p.comparisons_qc_pass), baits=int(p.bait_genes_qc_pass),
                            pairs=int(p.binding_pairs) if pd.notna(p.binding_pairs) else 0,
                            tier=int(p.reliability_tier) if pd.notna(p.reliability_tier) else None,
                            bait_genes=s(p.bait_genes)))
    dump(studies, f"{DATA}/studies.json")

    # ---- baits
    comp_meta = {}
    for c in summ.itertuples():
        pi = pinfo.loc[c.PXD_ID] if c.PXD_ID in pinfo.index else None
        comp_meta[c.comparison_id] = dict(
            id=c.comparison_id, pxd=c.PXD_ID, technology=s(c.technology), enzyme=s(c.enzyme_detail),
            condition=s(c.bait_condition), controls=s(c.control_conditions), n_bait=int(c.n_bait_samples),
            n_ctrl=int(c.n_control_samples), tested=int(c.proteins_tested) if pd.notna(c.proteins_tested) else None,
            bait_rank=int(c.bait_rank) if pd.notna(c.bait_rank) else None, n_binding=int(c.n_binding_proteins),
            n_high=int(c.n_high_confidence), representative=bool(c.is_representative),
            cell_line=s(pi.cell_line) if pi is not None else None,
            tier=int(pi.reliability_tier) if pi is not None and pd.notna(pi.reliability_tier) else None,
            pmid=s(str(pi.pmid).split(".")[0]) if pi is not None and pd.notna(pi.pmid) else None)
    pairs["support"] = [sup.support_category.get((b, p)) for b, p in zip(pairs.bait_gene, pairs.binding_protein)]
    n_bait = 0
    for bait, g in summ.groupby("bait_gene"):
        cids = list(g.sort_values(["is_representative", "n_binding_proteins"], ascending=False).comparison_id)
        idx = {c: i for i, c in enumerate(cids)}
        pp = pairs[pairs.comparison_id.isin(cids)]
        rows = [[p.binding_protein, idx[p.comparison_id], r(p.logFC, 2), r(p.adj_P_value, 6), r(p.Fused_Score, 3),
                 s(p.Confidence), s(p.Evidence), bool(p.is_background_carboxylase)]
                for p in pp.itertuples()]
        preys = sorted(set(pp.binding_protein))
        info = {p: [s(sup.support_category.get((bait, p))), s(sup.supporting_sources.get((bait, p))),
                    s(core.get((bait, p)))] for p in preys}
        a = ann.loc[bait] if bait in ann.index else None
        dump(dict(gene=bait, name=s(a.protein_name) if a is not None else None,
                  function=s(a.function_class) if a is not None else None,
                  location=s(a.location_class) if a is not None else None,
                  cluster=int(clus[bait]) if bait in clus.index else None,
                  core_assessed=bool((core.index.get_level_values(0) == bait).any()),
                  comparisons=[comp_meta[c] for c in cids],
                  cols=["prey", "comparison", "logFC", "adjP", "fused", "confidence", "evidence", "background"],
                  rows=rows, info=info), f"{DATA}/bait/{safe(bait)}.json")
        n_bait += 1

    # ---- proteins
    set_members = {}
    for gs in gsets.itertuples():
        for gene in str(gs.genes).split(", "):
            set_members.setdefault(gene, []).append(f"{gs.family}: {gs.gene_set}")
    cand_by = {}
    for c in cand.itertuples():
        cand_by.setdefault(c.protein, []).append(dict(set=c.gene_set, rank=int(c.rank), score=r(c.score, 3),
                                                      novel=bool(c.novel) if "novel" in cand else None))
    bound = pairs.groupby("binding_protein")
    prey_list = sorted(set(pairs.binding_protein))
    for prey in prey_list:
        g = bound.get_group(prey)
        rows = [[p.bait_gene, p.comparison_id, r(p.logFC, 2), r(p.adj_P_value, 6), r(p.Fused_Score, 3),
                 s(p.Confidence), s(p.support)] for p in g.itertuples()]
        a = ann.loc[prey] if prey in ann.index else None
        m = None
        if prey in pm.index:
            x = pm.loc[prey]
            m = dict(component=int(x.component), neighbourhood=s(x.component_label),
                     compartment=s(x.predicted_compartment), confidence=s(x.confidence), score=r(x.score),
                     second=s(x.second_component_label), second_score=r(x.second_score),
                     reproducibility=r(x.reproducibility, 2), n_baits=int(x.n_baits_binding),
                     n_projects=int(x.n_projects_binding) if pd.notna(x.n_projects_binding) else None,
                     neighbours=s(x.neighbours), neighbour_function=s(x.neighbour_function_suggestion),
                     uniprot=s(x.uniprot_location), hpa=s(x.HPA_location), hpa_reliability=s(x.HPA_reliability),
                     hcm=s(x.HCM_localization), poorly=bool(x.poorly_characterised),
                     no_uniprot_location=bool(x.no_UniProt_location), status=s(status.get(prey)),
                     annotation_score=r(x.uniprot_annotation_score, 1))
        dump(dict(gene=prey, name=s(a.protein_name) if a is not None else None,
                  uniprot=s(a.uniprot) if a is not None else None,
                  function=s(a.function_class) if a is not None else None,
                  location=s(a.location_class) if a is not None else None, map=m,
                  cols=["bait", "comparison", "logFC", "adjP", "fused", "confidence", "support"], rows=rows,
                  disease_sets=set_members.get(prey, []), candidate=cand_by.get(prey, [])),
             f"{DATA}/protein/{safe(prey)}.json")

    # ---- map
    t = ts.reindex(pm.index)
    dump(dict(genes=list(pm.index), x=[r(v, 2) for v in t.tSNE1], y=[r(v, 2) for v in t.tSNE2],
              compartment=[COMPARTMENTS.index(c) if c in COMPARTMENTS else len(COMPARTMENTS) - 1
                           for c in pm.predicted_compartment],
              confidence=[CONF.index(c) for c in pm.confidence], component=[int(c) for c in pm.component],
              compartments=COMPARTMENTS, confidences=CONF), f"{DATA}/map.json")

    # ---- neighbourhoods
    nb = []
    for c in comps.itertuples():
        e = enr[(enr.unit == f"{c.component} {c.neighbourhood}") & enr.significant].sort_values("odds_ratio",
                                                                                                ascending=False)
        nb.append(dict(component=int(c.component), name=s(c.neighbourhood), compartment=s(c.compartment),
                       n=int(c.n_preys), go=s(c.top_GO_CC), go2=s(c.GO_CC_2), go3=s(c.GO_CC_3),
                       top_proteins=s(c.top_preys), top_baits=s(c.top_baits),
                       reproducibility=r(c.median_reproducibility, 2),
                       disease=[dict(set=x.gene_set, family=x.family, overlap=int(x.overlap), expected=r(x.expected, 1),
                                     odds_ratio=r(x.odds_ratio, 1), bh=r(x.BH, 6)) for x in e.itertuples()]))
    dump(nb, f"{DATA}/neighbourhoods.json")

    # ---- index / search
    baits = set(summ.bait_gene)
    genes = sorted(baits | set(prey_list))
    nbind = pairs.groupby("binding_protein").bait_gene.nunique()
    search = []
    for gname in genes:
        comp = pm.predicted_compartment.get(gname)
        search.append([gname, int(gname in baits), int(gname in nbind.index),
                       COMPARTMENTS.index(comp) if comp in COMPARTMENTS else -1, int(nbind.get(gname, 0))])
    stats = dict(projects=len(studies), comparisons=int(len(summ)), baits=len(baits),
                 pairs=int(len(pairs)), proteins=len(prey_list), mapped=int(len(pm)),
                 assigned=int((pm.confidence != "Not assigned").sum()),
                 confident=int(pm.confidence.isin(["High", "Medium"]).sum()), version=VERSION)
    dump(dict(stats=stats, compartments=COMPARTMENTS, confidences=CONF,
              neighbourhoods={int(c.component): s(c.neighbourhood) for c in comps.itertuples()},
              genes=search), f"{DATA}/index.json")

    # ---- downloads: the release tables (make_release.py), gzipped, with a manifest for the Downloads page
    for f in os.listdir(DL):
        os.remove(os.path.join(DL, f))
    man = pd.read_csv(f"{REL}/MANIFEST.tsv", sep="\t")
    layer_name = {1: "1 Experiments", 2: "2 Calls", 3: "3 Organisation", 4: "4 Applications"}
    blurb = {
        "1_experiments/projects.tsv": "Projects (data sets) analysed, with metadata, QC and reliability tier",
        "1_experiments/comparisons.tsv": "Bait-vs-control comparisons in the atlas",
        "1_experiments/comparisons_excluded.tsv": "Comparisons excluded by QC, with the reason",
        "2_calls/calls.tsv.gz": "Calls: one row per comparison and called protein (log2FC, P, adjusted P, fused score, "
                                "support tier, prior evidence)",
        "2_calls/pairs.tsv.gz": "Unique bait gene-protein pairs with prior evidence, reference resources and reproducibility",
        "3_organisation/protein_map.tsv": "Proximity map: neighbourhood, compartment, confidence, relation to UniProt and "
                                          "nearest neighbours for every mapped protein",
        "3_organisation/neighbourhoods.tsv": "The 20 neighbourhoods with GO terms, top proteins and baits, recovery",
        "3_organisation/bait_clusters.tsv": "Bait clusters by labelling profile",
        "3_organisation/compartment_cores.tsv": "Compartment-associated core proteins",
        "3_organisation/background_proteins.tsv": "Broadly bound proteins: an empirical background list",
        "4_applications/disease_enrichment.tsv": "Disease gene-set enrichment per neighbourhood",
        "4_applications/disease_prediction_performance.tsv": "Disease-gene prediction from map neighbours (ROC AUC)",
        "4_applications/disease_candidates.tsv": "Top-ranked candidate disease genes per class",
        "4_applications/disease_candidates_clinvar_check.tsv": "ClinVar check of the candidates",
        "4_applications/validation_candidates.tsv": "Shortlist for experimental validation of map localisations"}
    files = []
    for m in man.itertuples():
        if m.file not in blurb:
            continue
        name = os.path.basename(m.file)
        out = name if name.endswith(".gz") else name + ".gz"
        src = f"{REL}/{m.file}"
        if name.endswith(".gz"):
            shutil.copy2(src, f"{DL}/{out}")
        else:
            with open(src, "rb") as fi, gzip.open(f"{DL}/{out}", "wb") as fo:
                shutil.copyfileobj(fi, fo)
        files.append(dict(file=out, layer=layer_name[int(m.layer)], rows=int(m.rows), desc=blurb[m.file]))
    for extra, d_ in (("data_dictionary.tsv", "Description of every column of every table"),
                      ("README.md", "Release notes: contents, call rule, identifiers, how to read the map")):
        shutil.copy2(f"{REL}/{extra}", f"{DL}/{extra}")
        files.append(dict(file=extra, layer="Documentation", rows=None, desc=d_))
    dump(files, f"{DATA}/downloads.json")
    print(stats, f"| bait files {n_bait}, protein files {len(prey_list)}")
    network()
    partner_networks()
    neighbour_networks()


def network():
    """data/network.json: one edge per bait-protein pair (collapsed over comparisons) for the gene network view.
    edges: [bait index, protein index, best fused score x100, n comparisons, support code, high, core code,
            max log2FC x10]
    support code: 1 known physical, 2 CORUM, 3 known by PL, 4 HCM same raw data, 5 novel (0 unknown);
    core code: 1 core, 2 recurrent, 3 context-specific, 0 not assessed. Background carboxylases excluded."""
    pairs = pd.read_csv(f"{IN}/tables/bait_binding_pairs.tsv.gz", sep="\t", low_memory=False,
                        usecols=["PXD_ID", "bait_gene", "binding_protein", "Fused_Score", "Confidence", "logFC",
                                 "is_background_carboxylase"])
    pairs = pairs[(pairs.PXD_ID != DROP) & ~pairs.is_background_carboxylase.astype(bool)]
    sup = pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t",
                      usecols=["bait_gene", "prey", "support_category"]).set_index(["bait_gene", "prey"]).support_category
    core = pd.read_csv(f"{IN}/bait_comparison_changes/core_periphery_proteins.tsv", sep="\t")
    core = core.set_index(["bait_gene", "prey"]).cls
    pm = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t", keep_default_na=False,
                     na_values=[""]).set_index("protein")
    pairs["hi"] = pairs.Confidence.eq("High")
    agg = pairs.groupby(["bait_gene", "binding_protein"]).agg(f=("Fused_Score", "max"), n=("Fused_Score", "size"),
                                                              hi=("hi", "any"), lfc=("logFC", "max")).reset_index()
    genes = sorted(set(agg.bait_gene) | set(agg.binding_protein))
    gi = {g: i for i, g in enumerate(genes)}
    CORE = {"core": 1, "recurrent": 2, "context-specific": 3}
    edges = []
    for e in agg.itertuples():
        sc = sup.get((e.bait_gene, e.binding_protein))
        edges.append([gi[e.bait_gene], gi[e.binding_protein], int(round((e.f if pd.notna(e.f) else 0) * 100)), int(e.n),
                      int(str(sc)[0]) if isinstance(sc, str) and str(sc)[0].isdigit() else 0, int(e.hi),
                      CORE.get(core.get((e.bait_gene, e.binding_protein)), 0),
                      int(round((e.lfc if pd.notna(e.lfc) else 0) * 10))])
    comp = [COMPARTMENTS.index(c) if c in COMPARTMENTS else -1 for c in pm.predicted_compartment.reindex(genes)]
    dump(dict(genes=genes, compartment=comp, compartments=COMPARTMENTS, bait=sorted(gi[b] for b in set(agg.bait_gene)),
              edges=edges), f"{DATA}/network.json")
    print(f"network: {len(genes)} genes, {len(edges)} edges")


FUNC = ["Transcription regulator", "Chromatin regulator", "Ubiquitin system", "RNA processing", "Receptor/signaling",
        "Membrane trafficking", "Other/unclassified"]   # Fig. 6d function classes (fill colours in network.js)


def partner_networks(max_partners=80, min_fused=0.95, edge=0.5, string_min=700):
    """data/partnernet/<BAIT>.json: the partner network of every atlas bait gene, built as Fig. 6d.
    Partners: proteins the bait calls with best fused score >= min_fused that are on the proximity map (top
    max_partners by fused score, then log2FC). Links: co-binding in the atlas = cosine similarity of the two partners'
    map profiles over all other baits (the bait's own column left out) >= edge; STRING v12 combined score >=
    string_min. Node attributes: function class (fill), map compartment (ring), number of other baits calling the
    partner (specificity), known non-PL physical or CORUM partner of the bait (asterisk).
    JSON: {bait, total, shown, func, comp, nodes: [[gene, func, comp, n_other, known, fused x100]],
           edges: [[i, j, cosine x100 (0 if below edge), STRING score (0 if none)]]}"""
    sys.path.insert(0, f"{_CODE}")
    import proximity_map as pmap
    m, _, _, _ = pmap.load_matrix()
    pairs = pd.read_csv(f"{IN}/tables/bait_binding_pairs.tsv.gz", sep="\t", low_memory=False,
                        usecols=["PXD_ID", "bait_gene", "binding_protein", "Fused_Score", "logFC",
                                 "is_background_carboxylase"])
    pairs = pairs[(pairs.PXD_ID != DROP) & ~pairs.is_background_carboxylase.astype(bool)
                  & (pairs.bait_gene != pairs.binding_protein)]
    agg = pairs.groupby(["bait_gene", "binding_protein"]).agg(f=("Fused_Score", "max"), lfc=("logFC", "max")).reset_index()
    nbaits = agg.groupby("binding_protein").bait_gene.nunique()
    sup = pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t",
                      usecols=["bait_gene", "prey", "support_category"]).set_index(["bait_gene", "prey"]).support_category
    fc = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").drop_duplicates("gene") \
        .set_index("gene").function_class
    comp = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t").set_index("protein") \
        .predicted_compartment
    mapped = set(m.index)
    # STRING links among map proteins
    info = pd.read_csv(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.info.v12.0.txt.gz", sep="\t",
                       usecols=[0, 1])
    s2g = dict(zip(info.iloc[:, 0], info.iloc[:, 1]))
    string = {}
    with gzip.open(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.links.detailed.v12.0.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p1, p2, *rest = line.split()
            sc = int(rest[-1])
            if sc < string_min:
                continue
            g1, g2 = s2g.get(p1), s2g.get(p2)
            if g1 in mapped and g2 in mapped and g1 < g2:
                string[(g1, g2)] = sc
    out = f"{DATA}/partnernet"
    os.makedirs(out, exist_ok=True)
    M = m.values
    col = {b: i for i, b in enumerate(m.columns)}
    row = {g: i for i, g in enumerate(m.index)}
    n_files = 0
    for bait, g in agg.groupby("bait_gene"):
        cand = g[(g.f >= min_fused) & g.binding_protein.isin(mapped)].sort_values(["f", "lfc"], ascending=False)
        total = len(cand)
        cand = cand.head(max_partners)
        genes = list(cand.binding_protein)
        nodes, edges = [], []
        for e in cand.itertuples():
            fcl = fc.get(e.binding_protein)
            sc = sup.get((bait, e.binding_protein))
            nodes.append([e.binding_protein, FUNC.index(fcl) if fcl in FUNC else len(FUNC) - 1,
                          COMPARTMENTS.index(comp.get(e.binding_protein)) if comp.get(e.binding_protein) in COMPARTMENTS
                          else -1,
                          int(nbaits.get(e.binding_protein, 1)) - 1,
                          int(isinstance(sc, str) and sc[:1] in ("1", "2")), int(round(e.f * 100))])
        if len(genes) > 1:
            X = M[[row[x] for x in genes]].copy()
            if bait in col:
                X[:, col[bait]] = 0                                   # the query bait's own column left out
            nrm = np.linalg.norm(X, axis=1, keepdims=True)
            X = X / np.where(nrm > 0, nrm, 1)
            S = X @ X.T
            for i in range(len(genes)):
                for j in range(i + 1, len(genes)):
                    a, b = sorted((genes[i], genes[j]))
                    st = string.get((a, b), 0)
                    if S[i, j] >= edge or st:
                        edges.append([i, j, int(round(S[i, j] * 100)) if S[i, j] >= edge else 0, st])
        dump(dict(bait=bait, total=total, shown=len(genes), func=FUNC, comp=COMPARTMENTS, nodes=nodes, edges=edges),
             f"{out}/{safe(bait)}.json")
        n_files += 1
    print(f"partner networks: {n_files} baits, {len(string)} STRING links among map proteins")


def neighbour_networks(k=30, min_cos=0.3, edge=0.5, string_min=700, keep=3):
    """data/neighbournet/<GENE>.json: co-binding neighbourhood of every binding protein, drawn like Fig. 6d.
    Profiles: the map matrix (scaled call strength per bait, row maximum 1) for ALL binding proteins (MIN_BAITS = 1,
    so proteins bound by a single bait are included). Neighbours: the k proteins with the highest cosine similarity of
    profiles to the query (cosine >= min_cos), among proteins bound by >= 2 baits (the map proteins). Links among query + neighbours: co-binding = each protein's `keep`
    strongest co-binding links with cosine >= edge (the neighbours are selected for similar profiles, so nearly all
    pairs pass the cut-off and the full graph is a hairball); STRING v12 combined score >= string_min (all). Node attributes as in partnernet; n = number of baits calling the protein.
    JSON: {gene, func, comp, nodes: [[gene, func, comp, n_baits, 0, cosine-to-query x100]] (node 0 = query),
           edges: [[i, j, cosine x100 (0 if below edge), STRING score (0 if none)]]}"""
    sys.path.insert(0, f"{_CODE}")
    import proximity_map as pmap
    pmap.MIN_BAITS = 1
    m, nb, _, _ = pmap.load_matrix()
    genes = list(m.index)
    fc = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t").drop_duplicates("gene") \
        .set_index("gene").function_class
    comp = pd.read_csv(f"{IN}/proximity_map/protein_localization_predictions.tsv", sep="\t").set_index("protein") \
        .predicted_compartment
    gset = set(genes)
    info = pd.read_csv(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.info.v12.0.txt.gz", sep="\t",
                       usecols=[0, 1])
    s2g = dict(zip(info.iloc[:, 0], info.iloc[:, 1]))
    string = {}
    with gzip.open(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.links.detailed.v12.0.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p1, p2, *rest = line.split()
            sc = int(rest[-1])
            if sc < string_min:
                continue
            g1, g2 = s2g.get(p1), s2g.get(p2)
            if g1 in gset and g2 in gset and g1 < g2:
                string[(g1, g2)] = sc
    X = m.values.astype(np.float32)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    fidx = [FUNC.index(fc.get(g)) if fc.get(g) in FUNC else len(FUNC) - 1 for g in genes]
    cidx = [COMPARTMENTS.index(comp.get(g)) if comp.get(g) in COMPARTMENTS else -1 for g in genes]
    nbv = nb.reindex(genes).fillna(0).astype(int).values
    out = f"{DATA}/neighbournet"
    os.makedirs(out, exist_ok=True)
    n_files, step = 0, 512
    for a in range(0, len(genes), step):
        S = X[a:a + step] @ X.T
        for r_ in range(S.shape[0]):
            q = a + r_
            sim = S[r_].copy()
            sim[q] = -1
            sim[nbv < 2] = -1          # neighbours bound by >= 2 baits: single-bait profiles are identical within a bait
            top = np.argpartition(-sim, k)[:k]
            top = top[np.argsort(-sim[top], kind="stable")]
            top = [t for t in top if sim[t] >= min_cos]
            ids = [q] + top
            sub = X[ids] @ X[ids].T
            nodes = [[genes[i], fidx[i], cidx[i], int(nbv[i]), 0, 100 if j == 0 else int(round(float(sim[i]) * 100))]
                     for j, i in enumerate(ids)]
            np.fill_diagonal(sub, -1)
            strong = set()
            for x in range(len(ids)):
                for y in np.argsort(-sub[x], kind="stable")[:keep]:
                    if sub[x, y] >= edge:
                        strong.add((min(x, y), max(x, y)))
            edges = []
            for x in range(len(ids)):
                for y in range(x + 1, len(ids)):
                    g1, g2 = sorted((genes[ids[x]], genes[ids[y]]))
                    st = string.get((g1, g2), 0)
                    co = (x, y) in strong
                    if co or st:
                        edges.append([x, y, int(round(float(sub[x, y]) * 100)) if co else 0, st])
            dump(dict(gene=genes[q], func=FUNC, comp=COMPARTMENTS, nodes=nodes, edges=edges),
                 f"{out}/{safe(genes[q])}.json")
            n_files += 1
    print(f"neighbour networks: {n_files} binding proteins, {len(string)} STRING links")


def query_bundle():
    """data/query/atlas_map.json: the proximity map as needed by the in-browser query (query.js, page #/query), and
    data/query/example_WT1.tsv (the WT1 -KTS ProxLabToolkit result, as a user would upload it).
    Same content as the atlas_query.py map bundle (Results/BaitInteractomes/integrated/atlas_query/map_full, the
    published map refitted exactly): protein weights W (proteins x 20, 4 significant decimals), bait weights H
    (20 x baits), components (published numbering), atlas binding profiles (sparse, x1000) for co-binding links,
    each bait's called proteins, per-protein numbers of bait genes calling / quantifying, function class, STRING v12
    links >= 700 among map proteins, UniProt accession -> gene.
    JSON: {version, K, comps: [[id, neighbourhood, compartment]], genes, assign (component index per gene), W (flat, row-major), baits, H (flat, row-major
           K x baits), bind: [[bait index, value x1000, ...] per map protein], pool (all proteins with counts),
           n_call, n_quant (per pool protein), partners: [[pool indices] per bait], func (names), fcls (per pool
           protein, index into func or -1), string: [i, j, score, ...] (map protein indices), acc: {accession: gene}}"""
    sys.path.insert(0, f"{_CODE}")
    import atlas_query as aq
    am = aq.AtlasMap.load(f"{IN}/atlas_query/map_full")
    out = f"{DATA}/query"
    os.makedirs(out, exist_ok=True)
    genes = list(am.W.index)
    gi = {g: i for i, g in enumerate(genes)}
    baits = list(am.H.columns)
    W = np.round(am.W.values, 5)
    H = np.round(am.H.values, 5)
    bind = []
    M = am.binding.loc[genes, baits].values
    for i in range(len(genes)):
        nz = np.flatnonzero(M[i] > 0)
        bind.append([int(x) for pair in zip(nz, np.round(M[i, nz] * 1000).astype(int)) for x in pair])
    pool = sorted(set(am.proteins.index) | set(genes) | {p for s in am.partners.values() for p in s})
    pi = {g: i for i, g in enumerate(pool)}
    cnt = am.proteins.reindex(pool).fillna(0).astype(int)
    fc = pd.read_csv(f"{IN}/annotation/protein_function_classes.tsv", sep="\t", dtype=str).drop_duplicates("gene")
    fcs = fc.set_index("gene").function_class
    fcls = [FUNC.index(fcs.get(g)) if fcs.get(g) in FUNC else -1 for g in pool]
    acc = {}
    for g, u in zip(fc.gene, fc.uniprot):
        if isinstance(u, str):
            for a in re.split(r"[;, ]", u):
                if a:
                    acc.setdefault(a, g)
    info = pd.read_csv(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.info.v12.0.txt.gz", sep="\t", usecols=[0, 1])
    s2g = dict(zip(info.iloc[:, 0], info.iloc[:, 1]))
    st = []
    with gzip.open(f"{B}/Datasets/PublishedNetwork/STRING_v12/9606.protein.links.detailed.v12.0.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p1, p2, *rest = line.split()
            sc = int(rest[-1])
            if sc < 700:
                continue
            a, b = gi.get(s2g.get(p1)), gi.get(s2g.get(p2))
            if a is not None and b is not None and a < b:
                st += [a, b, sc]
    comps = [[int(r.published_component), r.neighbourhood, r.compartment] for r in am.comps.itertuples()]
    assign = [int(x) for x in am.assign]                     # from unrounded weights (rounding could flip near-ties)
    dump(dict(version=VERSION, K=len(comps), comps=comps, genes=genes, assign=assign, W=[float(x) for x in W.ravel()], baits=baits,
              H=[float(x) for x in H.ravel()], bind=bind, pool=pool, n_call=[int(x) for x in cnt.n_bait_calls],
              n_quant=[int(x) for x in cnt.n_bait_quantified],
              partners=[sorted(pi[p] for p in am.partners.get(b, ())) for b in baits], func=FUNC, fcls=fcls,
              string=st, acc=acc), f"{out}/atlas_map.json")
    L = pd.read_csv(f"{IN}/long_results.tsv.gz", sep="\t")
    L[L.comparison_id == "WT1|WT1Proximity|NegKTSwt_vs_Mock"].drop(columns=["comparison_id", "bait_gene"]).to_csv(
        f"{out}/example_WT1.tsv", sep="\t", index=False)
    print(f"query bundle: {len(genes)} map proteins, {len(baits)} baits, {len(pool)} proteins with counts, "
          f"{len(st) // 3} STRING links, {len(acc)} accessions; "
          f"{os.path.getsize(f'{out}/atlas_map.json') / 1e6:.1f} MB")


def query_benchmark():
    """data/query/benchmark.json: the project hold-out benchmark of the query, for the reliability notes and the
    'How well does this work?' panel of #/query. Read from the source data of the supplementary figure
    (supp_query_benchmark.py, from atlas_query_benchmark.py) so the site and the figure show the same numbers.
    JSON: {placement: [[input, measure, accuracy, ci_low, ci_high, chance, n]], similar: [[input, measure, top10,
           all_atlas_baits, n]], ranking: [[input, label, mean_delta_AP, ci_low, ci_high, P, n, AP_score,
           AP_score_plus_context]], downsampling: [[n_calls, metric, mean, all_calls_same_comparisons]]}"""
    src = f"{B}/Results/BaitInteractomes/figures/SuppFig_query_benchmark_source_data.xlsx"
    x = pd.read_excel(src, sheet_name=None)
    def rows(df, cols):
        return [[(None if pd.isna(v) else float(f"{v:.4g}")) if isinstance(v, (float, np.floating)) else (int(v) if isinstance(v, (int, np.integer)) else str(v))
                 for v in t] for t in df[cols].itertuples(index=False)]
    out = dict(
        placement=rows(x["b_placement"], ["input", "measure", "accuracy", "ci_low", "ci_high", "chance", "n"]),
        similar=rows(x["d_similar_baits"].assign(measure=lambda d: d.measure.str.replace("\n", " ")),
                     ["input", "measure", "top10", "all_atlas_baits", "n"]),
        ranking=rows(x["f_ranking"], ["input", "label", "mean_delta_AP", "ci_low", "ci_high", "wilcoxon_P", "n_comparisons",
                                      "AP_score", "AP_score_plus_context"]),
        downsampling=rows(x["c_downsampling"], ["n_calls", "metric", "mean", "all_calls_same_comparisons"]),
        comparisons=int(x["per_comparison"].comparison_id.nunique()),
        projects=int(x["per_comparison"].PXD_ID.nunique()))
    os.makedirs(f"{DATA}/query", exist_ok=True)
    dump(out, f"{DATA}/query/benchmark.json")
    print(f"query benchmark: {out['comparisons']} comparisons, {out['projects']} projects")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["network"]:
        network()
    elif sys.argv[1:] == ["partnernet"]:
        partner_networks()
    elif sys.argv[1:] == ["neighbournet"]:
        neighbour_networks()
    elif sys.argv[1:] == ["query"]:
        query_bundle()
        query_benchmark()
    elif sys.argv[1:] == ["querybench"]:
        query_benchmark()
    else:
        main()
