"""Step 7.4k (part 1): pseudobulks of the D15 progenitor groups for the gene-level competency analysis (after 7.3i).

Request (user, 2026-12-01): "what makes alpha and beta competency at gene level and what makes EC-commitment at gene
level"; plan accepted ("build and run 7.4k"). Groups (DECISIONS.md, progenitor grouping): all-cells CellRank fates,
pseudotime kernel, via 7.3i alpha_bias_cells_pseudotime.csv (D15_D22); alpha-leaning = P(alpha) + P(beta) >= 0.05 and
bias > 0.5, beta-leaning = the same and bias < 0.5, EC-committed = P(alpha) + P(beta) < 0.05.
Pseudobulk = SoupX counts (7.2a merged_counts.h5ad of the alpha_beta_EC subset, X = counts) summed per sample x D15
cluster x group; every combination is written with its cell number (the >= 20 cell filter is in the R part).
Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de/ (reruns overwrite):
  pb_counts.csv.gz (genes x pseudobulks), pb_detected.csv.gz (genes x pseudobulks: cells with >= 1 count, for the
  7.4k expression rule), pb_samples.csv (pb, sample, genotype, rep, cluster, group, cells)
Run: sbatch ../figures/Figure6/scRNAseq/7.4k_competency_de.sb   (TOOLS python)
"""
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

DA = Path(os.environ["OUT_DIR"]) / "day_analysis"
INT = DA / "integration_D15_D22_endocrine_alpha_beta_EC"
OD = INT / "trajectory" / "competency_de"
OD.mkdir(parents=True, exist_ok=True)
S_MIN = 0.05

ab = pd.read_csv(DA / "D15" / "trajectory" / "alpha_bias" / "D15_D22" / "alpha_bias_cells_pseudotime.csv", index_col=0)
ab["group"] = np.select([ab.S < S_MIN, ab.bias > 0.5], ["EC", "alpha"], "beta")
a = ad.read_h5ad(INT / "merged_counts.h5ad")
miss = ab.index.difference(a.obs_names)
assert len(miss) == 0, f"{len(miss)} grouped cells not in merged_counts.h5ad"
a = a[ab.index].copy()
obs = a.obs[["sample", "genotype"]].astype(str).join(ab[["lab", "group"]])
obs["rep"] = obs["sample"].str.extract(r"(rep\d+)$")[0]
obs["pb"] = obs["sample"] + "|" + obs["lab"] + "|" + obs["group"]
X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
assert np.allclose(X.data, np.round(X.data)), "X does not look like counts"
pbs = obs["pb"].unique()
ind = sp.csr_matrix((np.ones(len(obs)), (pd.Categorical(obs["pb"], categories=pbs).codes, np.arange(len(obs)))),
                    shape=(len(pbs), len(obs)))
M = (ind @ X).toarray().T                       # genes x pseudobulks
cnt = pd.DataFrame(M.round().astype(np.int64), index=a.var_names, columns=pbs)
cnt.to_csv(OD / "pb_counts.csv.gz")
D = (ind @ (X > 0).astype(np.float64)).toarray().T   # cells with >= 1 count, genes x pseudobulks
pd.DataFrame(D.round().astype(np.int64), index=a.var_names, columns=pbs).to_csv(OD / "pb_detected.csv.gz")
meta = obs.groupby("pb").agg(sample=("sample", "first"), genotype=("genotype", "first"), rep=("rep", "first"),
                             cluster=("lab", "first"), group=("group", "first"), cells=("pb", "size")).reindex(pbs)
meta.to_csv(OD / "pb_samples.csv")
print(a.n_obs, "cells,", a.n_vars, "genes,", len(pbs), "pseudobulks;", (meta.cells >= 20).sum(), "with >= 20 cells")
print(meta.pivot_table(index=["cluster", "group"], columns="sample", values="cells", fill_value=0).to_string())
