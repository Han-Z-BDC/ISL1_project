"""Step 7.1c (part 2): neighbour graph and UMAP of one day on the SCT B PCA (7.1c_day_sct.R): 30 PCs, 15 neighbours,
seed 1234 (as 7.1). 7.1b builds its clustering graph with the same settings, so this UMAP shows that graph.
Writes ${OUT_DIR}/day_analysis/{day}/sct/sct_umaps.csv.gz (barcode, SCT_B_UMAP1, SCT_B_UMAP2).
Run: python 7.1c_day_umap.py <D15|D22|D40>   (via 7.1c_day_umap.sb)
"""
import importlib.util
import os
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import anndata as ad
import pandas as pd
import scanpy as sc

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("day71", HERE / "7.1_day_merged.py")
d71 = importlib.util.module_from_spec(spec); spec.loader.exec_module(d71)
SEED, N_PCS, N_NEIGHBORS = d71.SEED, d71.N_PCS, d71.N_NEIGHBORS

DAY = sys.argv[1]
SCT = Path(os.environ["OUT_DIR"]) / "day_analysis" / DAY / "sct"


def main():
    pca = pd.read_csv(SCT / "SCT_B_pca.csv.gz", index_col=0)
    a = ad.AnnData(obs=pd.DataFrame(index=pca.index))
    a.obsm["X_pca_SCT_B"] = pca.to_numpy()
    sc.pp.neighbors(a, use_rep="X_pca_SCT_B", n_pcs=N_PCS, n_neighbors=N_NEIGHBORS, random_state=SEED, key_added="SCT_B")
    sc.tl.umap(a, random_state=SEED, neighbors_key="SCT_B")
    pd.DataFrame(a.obsm["X_umap"], index=a.obs_names, columns=["SCT_B_UMAP1", "SCT_B_UMAP2"]).to_csv(SCT / "sct_umaps.csv.gz")
    print(DAY, a.n_obs, "cells; wrote", SCT / "sct_umaps.csv.gz")


if __name__ == "__main__":
    main()
