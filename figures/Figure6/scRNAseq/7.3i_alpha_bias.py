"""Step 7.3i: alpha vs beta bias of the endocrine progenitors from the CellRank fates (after 7.3d and 7.4d).

  bias       P(alpha) / (P(alpha) + P(beta)) per cell, from the pseudotime-kernel fates of the runs on all cells;
             S = P(alpha) + P(beta) (cells with S < 0.05 are treated as EC-committed downstream)
  D15        7.3d fates; alpha = pre_alpha, beta = pre_beta2, EC = pre_EC; cells ENP1, ENP2, ENP_FEV_high,
             pre_alpha_KO; 2D UMAP of the D15 endocrine subset (7.1d); Slingshot PCs 1-30 (7.3a)  (Figure 5)
  D15_D22    7.4d fates; alpha = SC_alpha, beta = SC_beta, EC = SC_EC1 + SC_EC2; cells: every D15 label (ENP1, ENP2,
             ENP_FEV_high, pre_EC, pre_beta1, pre_beta2, pre_alpha_KO, pre_alpha); scVI 2D UMAP (7.4 prep);
             Slingshot on the scVI latent (7.4a)  (Figure 6)
  pseudotime single value = Slingshot pseudotimes averaged with the curve weights, scaled 0-1
Writes ${OUT_DIR}/day_analysis/D15/trajectory/alpha_bias/{D15,D15_D22}/alpha_bias_cells_pseudotime.csv (per cell:
label, genotype, fates, P_alpha, P_beta, P_EC, S, bias, pseudotime, UMAP; reruns overwrite).
Run: sbatch ../figures/Figure6/scRNAseq/7.3i_alpha_bias.sb   (CELLRANK_ENV python)
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

DA = Path(os.environ["OUT_DIR"]) / "day_analysis"
OUT = DA / "D15" / "trajectory" / "alpha_bias"
INT = DA / "integration_D15_D22_endocrine_alpha_beta_EC"
SETS = {
    "D15": dict(tr=DA / "D15" / "trajectory", alpha="pre_alpha", beta="pre_beta2", ec=["pre_EC"],
                labels=["ENP1", "ENP2", "ENP_FEV_high", "pre_alpha_KO"], prefix="",
                umap=DA / "D15" / "subcluster_endocrine" / "subclusters.csv", sling="slingshot_pc30_cells.csv"),
    "D15_D22": dict(tr=INT / "trajectory", alpha="SC_alpha", beta="SC_beta", ec=["SC_EC1", "SC_EC2"],
                    labels=["ENP1", "ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1", "pre_beta2", "pre_alpha_KO", "pre_alpha"],
                    prefix="D15 ", umap=INT / "umap_scvi.csv", sling="slingshot_scvi_cells.csv"),
}

for name, c in SETS.items():
    od = OUT / name; od.mkdir(parents=True, exist_ok=True)
    um = pd.read_csv(c["umap"], index_col=0)[["UMAP1", "UMAP2"]]
    sl = pd.read_csv(c["tr"] / c["sling"], index_col=0)
    pt = np.nan_to_num(sl.filter(like="pt_").to_numpy()); w = np.nan_to_num(sl.filter(like="w_").to_numpy())
    t = (pt * w).sum(1) / np.maximum(w.sum(1), 1e-12)
    sl["pseudotime"] = t / t.max()
    f = pd.read_csv(c["tr"] / "cellrank_pseudotime_fates.csv", index_col=0, keep_default_na=False)
    f["lab"] = f.label.astype(str).str.replace(c["prefix"], "", regex=False)
    f["P_alpha"], f["P_beta"] = f[c["alpha"]].astype(float), f[c["beta"]].astype(float)
    f["P_EC"] = f[c["ec"]].astype(float).sum(1)
    f["S"] = f.P_alpha + f.P_beta
    f["bias"] = f.P_alpha / f.S.where(f.S > 0)
    f["pseudotime"] = sl.pseudotime.reindex(f.index)
    f = f.join(um)
    e = f[f.lab.isin(c["labels"]) & f.label.str.startswith(c["prefix"])]
    e.to_csv(od / "alpha_bias_cells_pseudotime.csv")
    print(name, len(e), "cells;", e.groupby(["lab", "genotype"]).bias.median().round(3).to_dict())
print("wrote", OUT)
