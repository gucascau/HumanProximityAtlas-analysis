#!/usr/bin/env python3
"""Bait-vs-control comparisons for PLStream projects that annotate_pl_runs.py could not resolve,
curated by hand from the run names and project descriptions.

Mostly induction / biotin designs, where every run carries the bait construct and the controls
are the uninduced (-dox, DMSO) or unlabelled (-biotin) samples, plus coded bait names (P3F).
Each design lists regexes on the run (experiment) names; controls follow the same rule as
prepare_pl_toolkit.py: ligase-containing controls only, at most MAX_CTRL.
Output: Results/PLStream/ProxLabToolkit_comparisons_extra.tsv (same columns as the main table)
Usage: python3 add_curated_comparisons.py   (then run_toolkit_array.sh on the extra table)
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
import sys as _sys; _sys.path[:0] = [_os.path.join(_CODE, _d) for _d in ('1_reprocessing/public_projects', '1_reprocessing/test_datasets', '2_benchmark', '2_benchmark/comparison_methods', '2_benchmark/rule_variants', '3_atlas/assembly', '3_atlas/network_comparison', '3_atlas/organisation', '4_proximity_map', '5_evaluation', '6_applications/atlas_query', '6_applications/disease', '6_applications/tissue_proteome', '6_applications/wt1', 'figures', 'figures/extended_data', 'figures/main', 'figures/panels', 'figures/supplementary', 'portal', 'tables')]  # code folders, for imports by module name
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prepare_pl_toolkit import MAX_CTRL, R, alias, prepare_inputs  # noqa: E402

# (PXD, name, bait gene, bait run regex, control run regex, why)
DESIGNS = [
    ("PXD023911", "AXL_Dox_Bio", "AXL", r"_Dox_Bio_\d$", r"_IP_(Bio|Dox)_\d$",
     "dox-inducible AXL-BirA*: -dox (+biotin) and -biotin (+dox) controls"),
    ("PXD043305", "NRF3_SCC13_DOX", "NFE2L3", r"SCC13_BioIDHA_DOX\d", r"SCC13_BioIDHA_DMSO\d",
     "dox-inducible NRF3-BioID: uninduced (DMSO) control, same cell line and treatment"),
    ("PXD043305", "NRF3_SCC13_DOX_MG", "NFE2L3", r"SCC13_BioIDHA_DOX_MG\d", r"SCC13_BioIDHA_DMSO_MG\d",
     "dox-inducible NRF3-BioID: uninduced (DMSO) control, same cell line and treatment"),
    ("PXD043305", "NRF3_HaCaT_DOX", "NFE2L3", r"HaCaT_BioIDHA_DOX\d", r"HaCaT_BioIDHA_DMSO\d",
     "dox-inducible NRF3-BioID: uninduced (DMSO) control, same cell line and treatment"),
    ("PXD043305", "NRF3_HaCaT_DOX_MG", "NFE2L3", r"HaCaT_BioIDHA_DOX_MG\d", r"HaCaT_BioIDHA_DMSO_MG\d",
     "dox-inducible NRF3-BioID: uninduced (DMSO) control, same cell line and treatment"),
    ("PXD071781", "BAD_turbo_biotin", "BAD", r"_BAD_turbo_biotin_\d", r"_(turbo_biotin|BAD_turbo)_\d$",
     "BAD-miniTurbo: ligase-only (+biotin) and -biotin controls; BAD without ligase not used"),
    ("PXD022187", "PAX3_FOXO1_NBirA", "PAX3-FOXO1", r"_NBirA_P3F_", r"_BirA_Empty_",
     "PAX3-FOXO1 (P3F) fusion, N-terminal BirA*: BirA* empty-vector control"),
    ("PXD022187", "PAX3_FOXO1_CBirA", "PAX3-FOXO1", r"_CBirA_P3F_", r"_BirA_Empty_",
     "PAX3-FOXO1 (P3F) fusion, C-terminal BirA*: BirA* empty-vector control"),
]

# readable control-condition labels per comparison (the regexes above select the runs)
CONTROL_LABELS = {"AXL_Dox_Bio": "Bio (no dox);Dox (no biotin)", "NRF3_SCC13_DOX": "SCC13_DMSO",
                  "NRF3_SCC13_DOX_MG": "SCC13_DMSO_MG", "NRF3_HaCaT_DOX": "HaCaT_DMSO",
                  "NRF3_HaCaT_DOX_MG": "HaCaT_DMSO_MG", "BAD_turbo_biotin": "turbo_biotin;BAD_turbo (no biotin)",
                  "PAX3_FOXO1_NBirA": "BirA_Empty", "PAX3_FOXO1_CBirA": "BirA_Empty"}


def main():
    rows = []
    for pxd, name, gene, bait_re, ctrl_re, why in DESIGNS:
        runs = [l.split("\t")[1] for l in open(f"{R}/{pxd}/manifest.fp-manifest")]
        bait = sorted(r for r in runs if re.search(bait_re, r))
        ctrl = sorted(r for r in runs if re.search(ctrl_re, r) and r not in bait)[:MAX_CTRL]
        if len(bait) < 2 or len(ctrl) < 2:
            sys.exit(f"{pxd} {name}: {len(bait)} bait / {len(ctrl)} control runs matched")
        prepare_inputs(pxd, runs)
        comp = name + "_vs_controls"
        rows.append(dict(dataset=pxd, name=comp, group1_name=name, group1_cols=",".join(map(alias, bait)),
                         group2_name="Controls", group2_cols=",".join(map(alias, ctrl)), n_bait=len(bait),
                         n_ctrl=len(ctrl), max_na=len(ctrl), bait_gene=gene, controls=CONTROL_LABELS[name],
                         control_choice="curated: " + why, inputs_dir=f"{R}/{pxd}/toolkit/inputs",
                         psm_dir=f"{R}/{pxd}/toolkit/psm", out_dir=f"{R}/{pxd}/toolkit/{comp}"))
        print(f"{pxd} {comp}: {len(bait)} bait vs {len(ctrl)} controls")
    pd.DataFrame(rows).to_csv(f"{R}/ProxLabToolkit_comparisons_extra.tsv", sep="\t", index=False)
    print(f"{len(rows)} curated comparisons")


if __name__ == "__main__":
    main()
