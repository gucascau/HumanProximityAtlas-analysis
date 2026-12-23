"""Atlas-level counts for figure labels, read from the results so that schematic text never goes stale.

atlas_counts() -> dict(comparisons, projects, bait_genes, pairs, map_proteins, map_baits)
  comparisons / projects / bait_genes : integrated/comparisons.tsv (atlas comparisons, incl. WT1)
  pairs                               : integrated/network_support/pair_support.tsv.gz (unique bait-protein pairs)
  map_proteins / map_baits            : integrated/proximity_map/{tsne_coordinates,nmf_bait_weights}.tsv
"""
import functools
import os

import pandas as pd

_CODE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
_ROOT = os.environ.get("HPA_ROOT", _CODE)
IN = f"{_ROOT}/Results/BaitInteractomes/integrated"


@functools.lru_cache(maxsize=1)
def atlas_counts():
    c = pd.read_csv(f"{IN}/comparisons.tsv", sep="\t", usecols=["dataset", "bait_gene"])
    pairs = len(pd.read_csv(f"{IN}/network_support/pair_support.tsv.gz", sep="\t", usecols=["bait_gene"]))
    mp = len(pd.read_csv(f"{IN}/proximity_map/tsne_coordinates.tsv", sep="\t", usecols=[0]))
    mb = len(pd.read_csv(f"{IN}/proximity_map/nmf_bait_weights.tsv", sep="\t", usecols=[0]))
    return dict(comparisons=len(c), projects=c.dataset.nunique(), bait_genes=c.bait_gene.nunique(), pairs=pairs,
                map_proteins=mp, map_baits=mb)


if __name__ == "__main__":
    print(atlas_counts())
