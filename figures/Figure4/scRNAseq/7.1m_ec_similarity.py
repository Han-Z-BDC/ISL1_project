"""Step 7.1m (pseudobulk): SoupX counts summed per sample x label, D22 and D40 (after 7.1h).

Input of 7.1m_ec_similarity_edger.R (pseudobulk correlation) and of 7.1o (the R steps drop sample x label groups with
< 20 cells).
Writes ${OUT_DIR}/day_analysis/ec_similarity/ (reruns overwrite): pb_counts_{day}.csv.gz, pb_detected_{day}.csv.gz
(cells with SoupX count > 0 per gene and group, for the 7.1o expression filter), pb_samples_{day}.csv
Run: sbatch ../figures/Figure4/scRNAseq/7.1m_ec_similarity.sb D22 D40
"""
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

OUT_DIR = Path(os.environ["OUT_DIR"])
DAYS = sys.argv[1:]
OUT = OUT_DIR / "day_analysis" / "ec_similarity"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for day in DAYS:
        dd = OUT_DIR / "day_analysis" / day
        lab = pd.read_csv(dd / "labels" / "labels.csv", index_col=0)
        a = ad.read_h5ad(dd / f"{day}_merged.h5ad")
        a = a[lab.index].copy()
        grp = (lab["sample"].astype(str) + "|" + lab.label.astype(str)).values
        cats, inv = np.unique(grp, return_inverse=True)
        M = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(cats), len(inv)))
        pb = M @ a.layers["soupx_counts"]
        pb = pb.toarray() if sp.issparse(pb) else np.asarray(pb)
        pd.DataFrame(np.rint(pb).astype(np.int64).T, index=a.var_names, columns=cats).to_csv(
            OUT / f"pb_counts_{day}.csv.gz")
        X = a.layers["soupx_counts"]
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
        det = (M @ (X > 0).astype(np.float64)).toarray()
        pd.DataFrame(np.rint(det).astype(np.int64).T, index=a.var_names, columns=cats).to_csv(
            OUT / f"pb_detected_{day}.csv.gz")
        smp = pd.DataFrame({"pb": cats})
        smp[["sample", "label"]] = smp.pb.str.split("|", n=1, expand=True)
        smp["genotype"] = np.where(smp["sample"].str.upper().str.startswith("KO"), "KO", "ctr")
        smp["cells"] = np.bincount(inv)
        smp.to_csv(OUT / f"pb_samples_{day}.csv", index=False)
        print(day, "pseudobulk:", len(cats), "sample x label groups")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
