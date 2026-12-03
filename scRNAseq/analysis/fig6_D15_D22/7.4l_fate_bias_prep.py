"""Step 7.4l (part 1): single-cell inputs for the fate-bias test of the D15 progenitors (after 7.3i and 7.4k).

Request (user, 2026-12-03): find regulators of lineage competency by relating expression to fate bias at single-cell
level ("can i do this at single cell level?"; "yes, write the NEBULA script"). Cells: D15 ENP2 + ENP_FEV_high with
P(alpha) + P(beta) >= 0.05 (user, 2026-12-03: "0.05 (as 7.4k)"), fates / bias / pseudotime from 7.3i
alpha_bias_cells_pseudotime.csv (D15_D22; bias = P(alpha) / (P(alpha) + P(beta)), S = P(alpha) + P(beta)).
Counts = SoupX counts (7.2a merged_counts.h5ad of the alpha_beta_EC subset, X = counts), all genes; libsize = the
cell's total count over all genes (NEBULA offset).
Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/fate_bias_nebula/ (reruns
overwrite): counts.mtx.gz (genes x cells), genes.txt, cells.csv (cell, sample, genotype, rep, cluster, P_alpha, P_beta,
P_EC, S, bias, pseudotime, libsize)
EC axis (FATE=ec; user, 2026-12-03: EC regulators also get a KO effect, "B, start with the correlation check", EC
score "Percentile (A)"): all D15 ENP2 + ENP_FEV_high cells (no S cutoff, EC-committed cells included); ec_score = the
percentile of P(EC) over these cells, both genotypes pooled ((rank - 1) / (n - 1), average ranks for ties; 0 = least,
1 = most EC-fated), because P(EC) is crowded near 1 (median 0.89). Writes .../trajectory/fate_ec_nebula/ (same files,
cells.csv + ec_score).
Run: sbatch analysis/scripts/7.4l_fate_bias.sb   (TOOLS python; EC axis: sbatch --export=ALL,FATE=ec ...)
"""
import gzip
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

DA = Path(os.environ["OUT_DIR"]) / "day_analysis"
INT = DA / "integration_D15_D22_endocrine_alpha_beta_EC"
FATE = os.environ.get("FATE", "bias")
assert FATE in ("bias", "ec"), FATE
OD = INT / "trajectory" / ("fate_bias_nebula" if FATE == "bias" else "fate_ec_nebula")
OD.mkdir(parents=True, exist_ok=True)
CLUSTERS = ["ENP2", "ENP_FEV_high"]
S_MIN = 0.05

ab = pd.read_csv(DA / "D15" / "trajectory" / "alpha_bias" / "D15_D22" / "alpha_bias_cells_pseudotime.csv", index_col=0)
ab = ab[(ab["stage"] == "D15") & ab["lab"].isin(CLUSTERS)]
if FATE == "bias":
    ab = ab[ab["S"] >= S_MIN]
a = ad.read_h5ad(INT / "merged_counts.h5ad")
miss = ab.index.difference(a.obs_names)
assert len(miss) == 0, f"{len(miss)} cells not in merged_counts.h5ad"
a = a[ab.index].copy()
X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
assert np.allclose(X.data, np.round(X.data)), "X does not look like counts"

cells = pd.DataFrame({"cell": a.obs_names, "sample": a.obs["sample"].astype(str).values,
                      "genotype": ab["genotype"].astype(str).values, "cluster": ab["lab"].values})
cells["rep"] = cells["sample"].str.extract(r"(rep\d+)$")[0]
for c in ["P_alpha", "P_beta", "P_EC", "S", "bias", "pseudotime"]:
    cells[c] = ab[c].values
if FATE == "ec":
    cells["ec_score"] = (ab["P_EC"].rank(method="average").values - 1) / (len(ab) - 1)
cells["libsize"] = np.asarray(X.sum(axis=1)).ravel()
# EC axis: bias is undefined (NaN) where P(alpha) + P(beta) = 0 (2 cells) and is not used there
assert cells.drop(columns=["bias"] if FATE == "ec" else []).notna().all().all() and (cells["libsize"] > 0).all()
cells.to_csv(OD / "cells.csv", index=False)
with gzip.open(OD / "counts.mtx.gz", "wb") as f:
    scipy.io.mmwrite(f, X.T.tocoo().astype(np.int64))
pd.Series(a.var_names).to_csv(OD / "genes.txt", index=False, header=False)
print(a.n_obs, "cells,", a.n_vars, "genes")
print(cells.groupby(["sample", "cluster"]).size().unstack(fill_value=0).to_string())
print(cells.groupby("genotype")[["S", "bias", "pseudotime"] + (["P_EC", "ec_score"] if FATE == "ec" else [])].describe().T.round(3).to_string())
