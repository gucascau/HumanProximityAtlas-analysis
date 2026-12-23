# Human Proximity Atlas: analysis code

Code for the analyses, figures and Supplementary Tables of the Human Proximity Atlas paper (Wang et al., in preparation; reference to be added). The paper presents ProxLabToolkit, a calibrated method for scoring proximity-labeling data, and the atlas built by reprocessing public studies with it.

| Resource | Location |
|---|---|
| ProxLabToolkit (method; git submodule `ProxLabToolkit/`) | <https://github.com/gucascau/ProxLabToolkit> |
| Web portal | [portal URL to be added] (source: <https://github.com/gucascau/HumanProximityAtlas>) |
| Atlas data release v1.0 | [Zenodo DOI to be added] |
| WT1 proximity-labeling data | [PRIDE accession to be added] |

## Repository layout

The folders follow the order of the analysis. Each script begins with a description of what it does, what it reads and what it writes.

```text
1_reprocessing/            raw data -> FragPipe -> ProxLabToolkit scores for every comparison
  public_projects/           discovery, download, FragPipe and run annotation of public PRIDE/MassIVE projects (+ project lists)
  test_datasets/             the initial test datasets: conversion, FragPipe, toolkit inputs, SAINTexpress, toolkit runs
  rescoring/                 rescoring all comparisons with the final imputation rule and dependence correction
  wt1/                       ProxLabToolkit on the in-house WT1 experiment
2_benchmark/               null splits, spike-ins, matched error, reproducibility, QC dependence    (Figs 1-2, ED Figs 1-4)
  comparison_methods/        SAINTexpress, Perseus-style, MiST, CRAPome, CompPASS, HGScore
  rule_variants/             imputation-rule and dependence-correction variants                      (ED Fig. 2)
3_atlas/                   assembling and organising the atlas                                     (Fig. 3, ED Figs 5, 7)
  assembly/                  collect QC-passing comparisons, call table, project summary, sensitivity tiers
  organisation/              bait interactomes, clusters, shared binders, compartment cores, context
  network_comparison/        support from published networks, authors' hit lists, STRING
4_proximity_map/           NMF proximity map, stability, integration benchmarks, scoring dependence (Fig. 4, ED Figs 6, 8)
5_evaluation/              temporal hold-out, HPA, OpenCell, organelle-IP, new predictions          (Fig. 5, ED Fig. 9)
6_applications/
  disease/                   disease gene enrichment and prediction                                  (ED Fig. 10)
  atlas_query/               projecting new data into the atlas, project hold-out benchmark          (Fig. 6b)
  wt1/                       the WT1 example                                                         (Fig. 6c-e)
  tissue_proteome/           pan-tissue / pan-cancer proteome PXD063370                              (Supp Fig. 11)
figures/
  main/  extended_data/  supplementary/    one script per figure, named by figure number
  panels/                    panel code shared by the figure scripts
  nm_style.py                shared figure style;  make_figure_set.py  numbered copies for submission
tables/                    Supplementary Tables 1-8 and the atlas data release
pipelines/                 shell drivers that run the steps above in order (SLURM or bash)
portal/                    export of the portal's data files
ProxLabToolkit/            the method (git submodule)
```

## Getting the code

```bash
git clone --recursive https://github.com/gucascau/HumanProximityAtlas-analysis.git
# or, after a plain clone:
git submodule update --init
```

## Requirements

- **Python 3.12.** Install the packages in `requirements.txt`, the versions used for the paper: `pip install -r requirements.txt`.
- **R 4.3 or later** with the ProxLabToolkit dependencies: limma, DEqMS, ROTS, proDA, DEP, MSstats, metap, impute, imputeLCMD, MsCoreUtils, data.table, dplyr, tidyr, purrr, tibble and readr. See `ProxLabToolkit/DESCRIPTION` or the toolkit's Docker image.
- **Reprocessing and comparison methods**, needed only to rerun those steps:
  - FragPipe v22.0 (MSFragger v4.1, IonQuant, Philosopher);
  - ThermoRawFileParser;
  - ProteoWizard (Apptainer image), for SCIEX .wiff files;
  - SAINTexpress;
  - the R packages SMAD and sfinx, for the method benchmark.
- **A SLURM cluster** for the batch scripts (`*.sh` with `#SBATCH` headers). These can also be run with plain `bash`.

## Data folders and settings

The scripts read inputs from `Datasets/` and write everything to `Results/`. Neither is in git. The simplest set-up is to put both folders, or links to them, inside the repository folder, and to run every command from the repository folder:

```text
HumanProximityAtlas-analysis/
  Datasets/   inputs (see below)
  Results/    outputs, created by the scripts
  1_reprocessing/ ... figures/ tables/ ...
```

Settings, all optional:

| Variable | Meaning | Default |
|---|---|---|
| `HPA_ROOT` | folder holding `Datasets/` and `Results/` | the repository folder (shell scripts: the current folder) |
| `HPA_CODE` | the repository folder, for shell scripts started from elsewhere | the current folder |
| `SOFTWARE_DIR` | folder holding `fragpipe/` and `pwiz/` | `~/Software` |
| `PYTHON` | Python interpreter used by the shell drivers | `python3` |
| `CONDA_BASE` | conda installation, for scripts that activate an environment | `conda info --base` |

`reference_v1_published/` (in this repository; read from `HPA_ROOT`) holds the NMF prey weights and bait clusters of the first published map. `4_proximity_map/proximity_map.py` and `3_atlas/organisation/bait_heatmaps.py` renumber new NMF components and bait clusters to match them, so curated neighbourhood and cluster names stay attached to the same content; if you set `HPA_ROOT` elsewhere, copy or link this folder there.

Python and R scripts find the other scripts they load from their own location. SLURM log paths in the `#SBATCH` headers are relative to the folder the job is submitted from.

## Input data

Proximity-labeling projects:

- The public projects are listed in `1_reprocessing/public_projects/*_projects.tsv`; the excluded ones, with reasons, are in `excluded_projects.tsv`, `tierB_excluded.tsv` and `nonhuman_removed.tsv`.
- Raw files are downloaded from PRIDE/MassIVE by `1_reprocessing/public_projects/download_project.sh`.

Reference resources are expected under `Datasets/`:

| Folder | Contents |
|---|---|
| `Datasets/ProxLabelTest/FASTA/` | UniProt human Swiss-Prot with labeling-enzyme and tag sequences, decoys and contaminants |
| `Datasets/ProxLabelTest/HGNC/` | HGNC gene symbols |
| `Datasets/Annotations/` | UniProt annotations, project PubMed IDs and text, disease gene sets (OMIM, Orphanet, ClinVar, GWAS Catalog, COSMIC, IntOGen) |
| `Datasets/PublishedNetwork/` | BioGRID, IntAct, BioPlex, CORUM, HuRI, STRING v12, Human Cell Map v1 |
| `Datasets/External/Hein2025/` | Organelle-IP proteomics (PXD046440) |
| `Datasets/External/PXD063370/` | Pan-tissue and pan-cancer proteome |

Versions and sources are listed in the manuscript's Data availability section.

## Running the analysis

The drivers in `pipelines/` record the order in which the steps were run; each stops at the first failing step. Run them from the repository folder, for example `sbatch pipelines/rebuild_atlas.sh A`. A step can also be run on its own, for example `python3 4_proximity_map/proximity_map.py`.

| Stage | How it was run |
|---|---|
| 1. Reprocessing of public projects | `1_reprocessing/public_projects/`: `prepare_project_list.py`, `submit_projects.sh` (download → conversion → FragPipe per project), `verify_projects.py`, `annotate_pl_runs.py`, `prepare_pl_toolkit.py`, `add_curated_comparisons.py` |
| Test datasets | `1_reprocessing/test_datasets/`: `submit_all.sh`, `make_manifests.py`, `prepare_toolkit_inputs.py`, `run_saint.py` |
| ProxLabToolkit on every comparison | `1_reprocessing/test_datasets/run_toolkit_array.sh` → `run_toolkit_comparison.R`; final rule: `1_reprocessing/rescoring/rerun_impute_array.sh`, `rerun_consensus_array.sh`; WT1: `1_reprocessing/wt1/run_wt1_vs_mock.sh` |
| 2. Benchmark | `pipelines/run_benchmarks.sh`, then `pipelines/post_robust_chain.sh`; comparison methods in `2_benchmark/comparison_methods/`; ED Fig. 2 variants in `2_benchmark/rule_variants/` (`impute_variants_array.sh`, `impute_eval.py`, `rerun_eval_robust_vs_brown.py`; ED Fig. 2f missing-value rule comparison: `rerun_impute_final_array.sh`, then `rerun_eval_final_rules.py`) |
| Comparison curation | `3_atlas/assembly/apply_comparison_curation.py`, run once before the atlas: removes five atlas comparisons that are not proximity labelling (AP-MS, co-IP, control vs control, mismatched controls) and nine QC-failed ones (FLAG-IP, AP-MS) from the all-comparison analyses, and relabels one bait |
| Project metadata | `3_atlas/assembly/curation/` (curated publication, labelling enzyme, cell line and repository for every project and comparison; Supplementary Table 1), read by `3_atlas/assembly/metadata_curation.py`; `3_atlas/network_comparison/curate_project_pmids.py` writes the curated PubMed IDs used for the comparison with the authors' lists |
| 3. Atlas and 4. map | `pipelines/rebuild_atlas.sh A`, then `pipelines/rebuild_atlas.sh B`; `pipelines/rebuild_map_fig5.sh` (k sweep, stability, disease) |
| Integration benchmarks | `4_proximity_map/method_benchmark.py`, `size_matched_benchmark.py`, `hcm_vs_atlas.py`, `integration_gain_details.py` |
| Scoring and QC dependence | `pipelines/rerun_ed7_8.sh` (`scoring_atlas_benchmark.py`, `atlas_qc_variant.py`, `default_threshold_atlas.py`, `2_benchmark/qc_sensitivity_benchmark.py`) |
| 5. Evaluation | `pipelines/rerun_fig6_7.sh` (temporal hold-out, HPA, STRING, organelle-IP, WT1 query); `5_evaluation/opencell_validation.py`, `4_proximity_map/graph_communities.py`, `5_evaluation/new_predictions.py` |
| 6. Applications | `6_applications/atlas_query/atlas_query_benchmark.py`; `6_applications/wt1/wt1_atlas_ranking.py`; `6_applications/tissue_proteome/tphp_atlas_analysis.py`, `tphp_top_pairs.py` |
| Figures, tables, release | the scripts in `figures/` (below); `tables/make_supplementary_tables.py`; `tables/make_release.py`; `figures/make_figure_set.py`; `portal/export_data.py` |

## Projecting your own data into the atlas

```bash
python3 6_applications/atlas_query/atlas_query.py my_results.tsv --out my_query/
```

The script accepts ProxLabToolkit output and other result tables (SAINTexpress, limma, MSstats and others are recognised by their column names). Run it with `--help` for the options.

## Figures

Each figure script writes the PDF, PNG and source data to `Results/BaitInteractomes/figures/`. `figures/make_figure_set.py` then copies them under their manuscript numbers. Running a figure script with `NMSTYLE=1`, or through `figures/run_nmstyle.py`, produces the *Nature Methods*-style versions.

The figure scripts read the outputs of the analysis stages above (including tables that the stage scripts write to `Results/BaitInteractomes/figures/`), so run the stages first. Some figure scripts also read tables written by panel scripts in `figures/panels/`: run `plot_fig1c_cluster_markers.py` and `plot_fig1c_baits_by_function.py` before Fig. 3, ED5/ED7 and Supplementary Figs 1–3, and `fig_hein2025_validation.py` and `fig_hein2025_remodeling.py` before Fig. 5 and ED9.

| Figure | Title | Script |
|---|---|---|
| Fig. 1 | A single calibrated pipeline for reanalysing public proximity-labeling data | `figures/main/fig1_pipeline.py` |
| Fig. 2 | ProxLabToolkit controls false calls and is as accurate as the leading methods | `figures/main/fig2_calibration_accuracy.py` |
| Fig. 3 | Independent studies contain conserved spatial information | `figures/main/fig3_conserved_spatial_information.py` |
| Fig. 4 | Cross-study integration improves spatial mapping and expands coverage | `figures/main/fig4_integration.py` |
| Fig. 5 | Independent evaluations assess spatial assignments and their limits | `figures/main/fig5_evaluation.py` |
| Fig. 6 | The atlas places new experiments: hold-out performance and a worked example (WT1) | `figures/main/fig6_query_wt1.py` |
| Extended Data Figs 1, 2 | The reprocessed collection; calibration in detail | `figures/extended_data/ed1_ed2_collection_calibration.py` |
| Extended Data Fig. 3 | Further accuracy comparisons on real and spike-in data | `figures/extended_data/ed3_accuracy.py` |
| Extended Data Fig. 4 | The real-data benchmark does not depend on the toolkit-based QC | `figures/extended_data/ed4_qc_sensitivity.py` |
| Extended Data Figs 5, 7 | Agreement with original studies and references; organisation of the atlas | `figures/extended_data/ed5_ed7_atlas_validation_organisation.py` |
| Extended Data Fig. 6 | The spatial result does not depend on the scoring method or the QC set | `figures/extended_data/ed6_scoring_robustness.py` |
| Extended Data Fig. 8 | Confidence of map assignments and further integration analyses | `figures/extended_data/ed8_map_confidence.py` |
| Extended Data Fig. 9 | Orthogonal validation with organelle-IP proteomics and virus-induced relocalisation | `figures/extended_data/ed9_organelle_ip.py` |
| Extended Data Fig. 10 | Disease genes converge on proximity neighbourhoods | `figures/extended_data/ed10_disease.py` |
| Supplementary Figs 1–3 | Maps of the atlas; labeling enzymes; reproducible cores and broadly bound proteins | `figures/supplementary/supp1_2_3_atlas.py` |
| Supplementary Figs 4–6, 9, 10 | Map neighbourhoods, construction and examples; disease enrichment and prediction | `figures/supplementary/supp4_5_6_9_10_map_disease.py` |
| Supplementary Fig. 7 | Independent validation: temporal hold-out, HPA, OpenCell, STRING | `figures/supplementary/supp7_validation.py` |
| Supplementary Fig. 8 | Graph-based communities reproduce the map neighbourhoods | `figures/supplementary/supp8_graph_communities.py` |
| Supplementary Fig. 11 | The atlas in the human pan-tissue and pan-cancer proteome (PXD063370) | `figures/supplementary/supp11_tissue_proteome.py` |
| Supplementary Fig. 12 | Projecting new experiments into the atlas: project hold-out benchmark | `figures/supplementary/supp12_query_benchmark.py` |
| Supplementary Fig. 13 | WT1 wet-lab validation (experimental figure, no script) | |
| Supplementary Fig. 14 | WT1 query: data quality and robustness | `figures/supplementary/supp14_wt1_query.py` |
| Supplementary Fig. 15 | WT1 query: weak-component sensitivity and atlas-assisted candidate ranking | `figures/supplementary/supp15_wt1_ranking.py` |

Output file names inside `Results/` keep the working names used during the analysis (for example `Fig4_main.pdf` for Fig. 3). `make_figure_set.py` renames them to the manuscript numbers.

## Supplementary Tables

All are written by `tables/make_supplementary_tables.py`, to `Results/BaitInteractomes/Manuscript/Supplementary_Tables/`.

Run it after the figure scripts and `tables/table_new_predictions.py`, whose outputs it collects.

| Table | Contents | Built from |
|---|---|---|
| ST1 | Projects and comparisons | `3_atlas/assembly/make_project_summary.py`, `link_bait_results.py` |
| ST2 | ProxLabToolkit benchmark | `2_benchmark/` |
| ST3 | Calls and bait–protein pairs | `3_atlas/assembly/integrate_ok_results.py`, `make_bait_binding_table.py`; `3_atlas/network_comparison/annotate_binding_proteins.py` |
| ST4 | Protein map | `4_proximity_map/proximity_map.py` |
| ST5 | Neighbourhoods, bait clusters, cores, background | `4_proximity_map/proximity_map.py`; `3_atlas/organisation/bait_heatmaps.py`, `compartment_core_binding.py`, `shared_binding_proteins.py` |
| ST6 | New localization predictions | `5_evaluation/new_predictions.py`, `select_validation_candidates.py`; `tables/table_new_predictions.py` |
| ST7 | Disease | `6_applications/disease/` |
| ST8 | WT1 query | `6_applications/wt1/` |

The atlas data release (tables, data dictionary, and a MANIFEST with MD5 checksums and the generating script) is built by `tables/make_release.py`.

## Not included

The repository leaves out:

- scripts that edit the manuscript documents;
- superseded drafts of figure scripts;
- analyses that were tried but are not in the paper: AlphaFold-Multimer triage, WT1 ChIP-seq co-occupancy, PERISCOPE perturbation screen, spatial tissue proteomics (PXD078037), WT1 variant comparison.

## Citation

If you use this code or the atlas, please cite the paper (reference to be added) and ProxLabToolkit.

## License

MIT; see `LICENSE`. ProxLabToolkit (submodule) is also released under the MIT License.
