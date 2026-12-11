# Human Proximity Atlas: analysis code

Code for the analyses, figures and Supplementary Tables of the Human Proximity Atlas paper (Wang et al., in preparation; reference to be added). The paper presents ProxLabToolkit, a calibrated method for scoring proximity-labeling data, and the atlas built by reprocessing public studies with it.

The repository holds everything that sits around the statistics:

- reprocessing of the public PRIDE/MassIVE projects;
- the benchmarks;
- assembly of the atlas and the proximity map;
- the evaluations and applications;
- every main, Extended Data and Supplementary figure and Supplementary Table.

The statistical method, **ProxLabToolkit** (R), is kept in its own repository: <https://github.com/gucascau/ProxLabToolkit>. Here it is included as a git submodule at `Scripts/ProxLabToolkit`. The interactive portal (static website) is kept separately too, at <https://github.com/gucascau/HumanProximityAtlas>. This repository contains only the script that exports the portal's data, `Portal/export_data.py`.

| Resource | Location |
|---|---|
| ProxLabToolkit (method) | <https://github.com/gucascau/ProxLabToolkit> |
| Atlas data release v1.0 (tables) | [Zenodo DOI to be added] |
| Web portal | [portal URL to be added] (source: <https://github.com/gucascau/HumanProximityAtlas>) |
| WT1 proximity-labeling data | [PRIDE accession to be added] |

## Getting the code

```bash
git clone --recursive https://github.com/gucascau/HumanProximityAtlas-analysis.git
# or, after a plain clone:
git submodule update --init
```

## Requirements

- **Python 3.12.** Install the packages in `requirements.txt`, the versions used for the paper: `pip install -r requirements.txt`.
- **R 4.3 or later** with the ProxLabToolkit dependencies: limma, DEqMS, ROTS, proDA, DEP, MSstats, metap, impute, imputeLCMD, MsCoreUtils, data.table, dplyr, tidyr, purrr, tibble and readr. See `Scripts/ProxLabToolkit/DESCRIPTION` or the toolkit's Docker image.
- **Reprocessing and comparison methods**, needed only to rerun those steps:
  - FragPipe v22.0 (MSFragger v4.1, IonQuant, Philosopher);
  - ThermoRawFileParser;
  - ProteoWizard (Apptainer image), for SCIEX .wiff files;
  - SAINTexpress;
  - the R packages SMAD and sfinx, for the method benchmark.
- **A SLURM cluster** for the batch scripts (`*.sh` with `#SBATCH` headers). These can also be run with plain `bash`.

## Paths and settings

The scripts expect this layout under one root folder:

```
<root>/
  Scripts/      this repository's Scripts/ folder
  Datasets/     inputs: raw-data downloads, FASTA, reference resources (not in git)
  Results/      everything the scripts write (not in git)
```

| Variable | Meaning | Default |
|---|---|---|
| `HPA_ROOT` | the root folder above | Python: the repository root; R and shell: the current folder |
| `SOFTWARE_DIR` | folder holding `fragpipe/` and `pwiz/` | `~/Software` |
| `PYTHON` | Python interpreter used by the shell drivers | `python3` |
| `CONDA_BASE` | conda installation, for scripts that activate an environment | `conda info --base` |

Run shell and R scripts from the root folder, or set `HPA_ROOT`. SLURM log paths in the `#SBATCH` headers are relative to the folder the job is submitted from.

## Input data

Proximity-labeling projects:

- The public projects are listed in `Scripts/PLStream/*_projects.tsv`; the excluded ones, with reasons, are in `excluded_projects.tsv`, `tierB_excluded.tsv` and `nonhuman_removed.tsv`.
- Raw files are downloaded from PRIDE/MassIVE by `Scripts/PLStream/download_project.sh`.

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

## Pipeline

The shell drivers record the order in which the steps were run; each stops at the first failing step.

### 1. Reprocessing (`Scripts/PLStream`, `Scripts/ProxLabFragPipe`)

| Step | Script |
|---|---|
| Find candidate projects and triage them | `ProxLabFragPipe/triage_pl_candidates.py`, `PLStream/prepare_project_list.py`, `PLStream/verify_projects.py` |
| Download and convert raw data, run FragPipe (one SLURM job per project) | `PLStream/submit_projects.sh` → `process_project.sh` → `download_project.sh`; `ProxLabFragPipe/convert_raw_mzML.sh`, `convert_wiff_mzML.sh`, `run_fragpipe.sh` |
| Annotate runs (bait, control, condition) and define comparisons | `PLStream/annotate_pl_runs.py`, `prepare_pl_toolkit.py`, `add_curated_comparisons.py`, `summarize_pl_metadata.py` |
| Run ProxLabToolkit on every comparison | `ProxLabFragPipe/prepare_toolkit_inputs.py`, `run_toolkit_array.sh` → `run_toolkit_comparison.R` |
| Rerun scoring with the final imputation rule and dependence correction | `Benchmark/rerun_impute_array.sh` → `rerun_impute.R`; `Benchmark/rerun_consensus_array.sh` → `rerun_consensus.R` |

### 2. Benchmark (`Scripts/Benchmark`): Figs 1–2, Extended Data Figs 1–4, Supplementary Table 2

| Step | Script |
|---|---|
| Null splits, spike-ins, sensitivity, false-discovery proportion, reproducibility | `run_benchmarks.sh` (`benchmark_figure2.py`, `matched_fpr_benchmark.py`, `reproducibility_benchmark.py`, `spikein_benchmark.py`); `make_spikein.py`, `matched_fpr_by_source.py` |
| Comparison methods | `run_saint_benchmark.py` (+ `saint_array.sh`), `run_perseus_benchmark.py`, `run_mist_crapome_benchmark.py`, `run_mist_crapome_spike.py`, `run_compass_spike.R`, `run_multibait_benchmark.R` |
| Imputation rule and dependence-correction variants (Extended Data Fig. 2) | `impute_variants_array.sh` → `impute_variants.R`, `impute_eval.py`, `rerun_eval.py`, `rerun_eval_robust_vs_brown.py`, `post_robust_chain.sh`, `finish_kost_and_tables.sh` |
| QC dependence of the benchmark (Extended Data Fig. 4) | `rerun_qc.py`, `qc_independent.py`, `qc_sensitivity_benchmark.py` |

### 3. Atlas, map and evaluation (`Scripts/BaitInteractomes`, `Scripts/NetworkComparison`)

| Step | Script |
|---|---|
| Assemble the atlas, organize it, build the proximity map | `rebuild_atlas.sh A` (`integrate_ok_results.py` … `proximity_map.py`, `proximity_map.py noHCM`) |
| Analyses built on the map | `rebuild_atlas.sh B`; `rebuild_map_fig5.sh` (map sweep, `nmf_stability.py`, `integration_gain.py`, disease analyses) |
| Integration benchmarks (Fig. 4, Extended Data Fig. 8) | `method_benchmark.py`, `size_matched_benchmark.py`, `hcm_vs_atlas.py`, `integration_gain_details.py` |
| Independent evaluations (Fig. 5, Extended Data Fig. 9, Supplementary Figs 7–8) | `rerun_fig6_7.sh` (`temporal_holdout.py`, `hpa_concordance.py`, `NetworkComparison/string_comparison.py`, `hein2025_validation.py`); `opencell_validation.py`, `graph_communities.py`, `new_predictions.py` |
| Dependence on scoring method and QC set (Extended Data Figs 4, 6) | `rerun_ed7_8.sh` (`scoring_atlas_benchmark.py`, `atlas_qc_variant.py`, `default_threshold_atlas.py`, `Benchmark/qc_sensitivity_benchmark.py`) |
| Projecting new data, and the project hold-out benchmark (Fig. 6b, Supplementary Fig. 12) | `atlas_query.py`, `atlas_query_benchmark.py` |

### 4. Applications

| Step | Script |
|---|---|
| Disease genes (Extended Data Fig. 10, Supplementary Figs 9–10) | `BaitInteractomes/disease_neighbourhood_enrichment.py`, `disease_candidate_prediction.py` |
| Tissue proteome PXD063370 (Supplementary Fig. 11) | `TissueProteomePXD063370/tphp_atlas_analysis.py`, `tphp_top_pairs.py` |
| WT1 example: toolkit run, query and ranking (Fig. 6c–e, Supplementary Figs 13–14) | `WT1_ProjectScripts/PairwideComparisons/run_wt1_vs_mock.sh` → `run_wt1_vs_mock.R`; `BaitInteractomes/wt1_query.py`, `wt1_atlas_ranking.py` |

### 5. Outputs

| Output | Script |
|---|---|
| Figures numbered as in the manuscript (copies of each figure, source data and single panels) | `BaitInteractomes/make_figure_set.py` |
| Supplementary Tables 1–8 | `BaitInteractomes/make_supplementary_tables.py` |
| Atlas data release v1.0 (tables, data dictionary, MANIFEST with MD5 and generating script) | `BaitInteractomes/make_release.py` |
| Portal data | `Portal/export_data.py` |

Running a figure script with `NMSTYLE=1` (or through `run_nmstyle.py`) produces the *Nature Methods*-style versions. The shared style is in `Benchmark/nm_style.py`.

## Figures

Each figure script writes the PDF, PNG and source data to `Results/BaitInteractomes/figures/`; `make_figure_set.py` copies them under their manuscript numbers. The analyses each figure draws on are listed in the Pipeline section above.

| Figure | Title | Script |
|---|---|---|
| Fig. 1 | A single calibrated pipeline for reanalysing public proximity-labeling data | `BaitInteractomes/fig1_main.py` |
| Fig. 2 | ProxLabToolkit controls false calls and is as accurate as the leading methods | `Benchmark/fig2_merged.py` (panels from `fig2_main.py`, `fig3_main.py`) |
| Fig. 3 | Independent studies contain conserved spatial information | `BaitInteractomes/fig4_main.py` |
| Fig. 4 | Cross-study integration improves spatial mapping and expands coverage | `BaitInteractomes/fig4_integration.py` |
| Fig. 5 | Independent evaluations assess spatial assignments and their limits | `BaitInteractomes/fig5_evaluation.py` |
| Fig. 6 | The atlas places new experiments: hold-out performance and a worked example (WT1) | `BaitInteractomes/fig6_wt1_portal.py` |
| Extended Data Fig. 1 | The reprocessed collection | `Benchmark/ed_benchmark_figures.py` |
| Extended Data Fig. 2 | Calibration in detail | `Benchmark/ed_benchmark_figures.py` |
| Extended Data Fig. 3 | Further accuracy comparisons on real and spike-in data | `Benchmark/ed_comparable_accuracy.py` |
| Extended Data Fig. 4 | The real-data benchmark does not depend on the toolkit-based QC | `Benchmark/fig_qc_sensitivity.py` |
| Extended Data Fig. 5 | The reanalysis agrees with the original studies and independent references | `BaitInteractomes/ed_atlas_main.py` |
| Extended Data Fig. 6 | The spatial result does not depend on the scoring method or the QC set | `BaitInteractomes/fig_scoring_swap.py` |
| Extended Data Fig. 7 | Organisation of the atlas and sources of variation between studies | `BaitInteractomes/ed_atlas_main.py` |
| Extended Data Fig. 8 | Confidence of map assignments and further integration analyses | `BaitInteractomes/ed_map_confidence.py` |
| Extended Data Fig. 9 | Orthogonal validation with organelle-IP proteomics and virus-induced relocalisation | `BaitInteractomes/fig_ED_hein2025.py` |
| Extended Data Fig. 10 | Disease genes converge on proximity neighbourhoods | `BaitInteractomes/ed_disease.py` |
| Supplementary Fig. 1 | Maps of the atlas | `BaitInteractomes/supp_atlas_nm.py` |
| Supplementary Fig. 2 | Labeling enzymes | `BaitInteractomes/supp_atlas_nm.py` |
| Supplementary Fig. 3 | Reproducible cores and broadly bound proteins | `BaitInteractomes/supp_atlas_nm.py` |
| Supplementary Fig. 4 | The 20 neighbourhoods of the proximity map | `BaitInteractomes/supp_map_nm.py` |
| Supplementary Fig. 5 | Construction, stability and validation of the map | `BaitInteractomes/supp_map_nm.py` |
| Supplementary Fig. 6 | Localizations of poorly characterized proteins | `BaitInteractomes/supp_map_nm.py` |
| Supplementary Fig. 7 | Independent validation: temporal hold-out, HPA, OpenCell, STRING | `BaitInteractomes/supp_validation_figure.py` |
| Supplementary Fig. 8 | Graph-based communities reproduce the map neighbourhoods | `BaitInteractomes/supp_graph_figure.py` |
| Supplementary Fig. 9 | Disease gene sets across all neighbourhoods | `BaitInteractomes/supp_map_nm.py` |
| Supplementary Fig. 10 | Prediction of disease genes from map neighbours | `BaitInteractomes/supp_map_nm.py` |
| Supplementary Fig. 11 | The atlas in the human pan-tissue and pan-cancer proteome (PXD063370) | `TissueProteomePXD063370/supp_tissue_application.py` |
| Supplementary Fig. 12 | Projecting new experiments into the atlas: project hold-out benchmark | `BaitInteractomes/supp_query_benchmark.py` |
| Supplementary Fig. 13 | WT1 query: data quality and robustness | `BaitInteractomes/supp_wt1_figure.py` |
| Supplementary Fig. 14 | WT1 query: weak-component sensitivity and atlas-assisted candidate ranking | `BaitInteractomes/fig_wt1_ranking.py` |

Several figure scripts share panel code: `layered_panels.py`, `integration_panels.py`, `fig5_main.py`, `fig6_main.py`, `fig7_wt1.py`, `fig_hein2025_*.py`, `supp_map_figures.py` and `ed_map_construction.py`.

## Supplementary Tables

All are written by `BaitInteractomes/make_supplementary_tables.py`, to `Results/BaitInteractomes/Manuscript/Supplementary_Tables/`.

| Table | Contents | Built from |
|---|---|---|
| ST1 | Projects and comparisons | atlas release, layer 1 (`make_project_summary.py`, `link_bait_results.py`) |
| ST2 | ProxLabToolkit benchmark | `Results/Benchmark` (benchmark scripts above) |
| ST3 | Calls and bait–protein pairs | atlas release, layer 2 (`integrate_ok_results.py`, `make_bait_binding_table.py`, `NetworkComparison/annotate_binding_proteins.py`) |
| ST4 | Protein map | `proximity_map.py` |
| ST5 | Neighbourhoods, bait clusters, cores, background | `proximity_map.py`, `bait_heatmaps.py`, `compartment_core_binding.py`, `shared_binding_proteins.py` |
| ST6 | New localization predictions | `new_predictions.py`, `table_new_predictions.py`, `select_validation_candidates.py` |
| ST7 | Disease | `disease_neighbourhood_enrichment.py`, `disease_candidate_prediction.py` |
| ST8 | WT1 query | `wt1_query.py`, `wt1_atlas_ranking.py` |

## Not included

The repository leaves out:

- scripts that edit the manuscript documents;
- superseded drafts of figure scripts;
- analyses that were tried but are not in the paper: AlphaFold-Multimer triage, WT1 ChIP-seq co-occupancy, PERISCOPE perturbation screen, spatial tissue proteomics (PXD078037), WT1 variant comparison.

## Citation

If you use this code or the atlas, please cite the paper (reference to be added) and ProxLabToolkit.

## License

MIT; see `LICENSE`.
