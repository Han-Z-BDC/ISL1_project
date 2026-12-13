"""Step 7.1o (cells): per-cell beta / EC identity scores of every D22 cell (after 7.1o_ec_beta_model.R).

  scores    scanpy score_genes on the unregressed log1p X (seed 1234, ctrl_size 50): beta score from the 7.1o beta-high
            genes, EC score from the EC-high genes (score_genes.csv; INS left out)
Writes ${OUT_DIR}/day_analysis/ec_beta_D22/cells_all.csv.gz (barcode, sample, genotype, label, beta_score, EC_score;
reruns overwrite).
Run: sbatch ../figures/Figure4/scRNAseq/7.1o_ec_beta.sb
"""
import os
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc

OUT_DIR = Path(os.environ["OUT_DIR"])
DD = OUT_DIR / "day_analysis" / "D22"
OD = OUT_DIR / "day_analysis" / "ec_beta_D22"
SEED = 1234

lab = pd.read_csv(DD / "labels" / "labels.csv", index_col=0, keep_default_na=False)
a = ad.read_h5ad(DD / "D22_merged.h5ad")
a = a[lab.index].copy()
a.obs["label"] = lab.label.to_numpy()
sg = pd.read_csv(OD / "score_genes.csv")
bg, eg = [g for g in sg[sg.set == "beta"].gene if g in a.var_names], [g for g in sg[sg.set == "EC"].gene if g in a.var_names]
sc.tl.score_genes(a, bg, score_name="beta_score", ctrl_size=50, random_state=SEED)
sc.tl.score_genes(a, eg, score_name="EC_score", ctrl_size=50, random_state=SEED)
a.obs[["sample", "genotype", "label", "beta_score", "EC_score"]].to_csv(OD / "cells_all.csv.gz")
print("median scores by label x genotype:\n",
      a.obs.groupby(["label", "genotype"], observed=True)[["beta_score", "EC_score"]].median().round(3).to_string())
print("wrote", OD)
