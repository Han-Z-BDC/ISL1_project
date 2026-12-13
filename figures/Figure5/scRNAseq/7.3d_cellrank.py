"""Step 7.3d: CellRank 2 fate probabilities and terminal states of the D15 endocrine cells (after 7.3a).

Decision (user, 2026-11-20): besides the run on all cells, a control-only and a KO-only run. In the shared run the
graph links KO cells to control neighbours, so KO fates can borrow control paths (e.g. pre_beta1 -> pre_beta2); the
per-genotype runs use a graph built within the genotype, and their data-driven terminal states show where each
genotype's flow ends. The Slingshot trajectory stays shared (one pseudotime for both genotypes).
  cells      all       the 5,994 cells of the D15 endocrine subset (7.1d), labels = the r0.6 subcluster names
             ctr / KO  one genotype
  graph      30 nearest neighbours on the subset's SCT B PCs 1-30 (as 7.1d and Slingshot), built per run
  kernel     0.8 PseudotimeKernel on Slingshot pseudotime (7.3a, PCs 1-30, fixed ends; one value per cell =
             lineage-weight-averaged pseudotime) + 0.2 ConnectivityKernel
  states     data-driven: GPCCA macrostates (Schur vectors, n chosen by eigengap, 4-12) and predicted terminal states;
                          when the chosen n would split a complex-conjugate eigenvalue pair, the search is retried with
                          the upper bound lowered by one (12 -> 11 -> ...); the bound used is in the macrostates table
             fixed:       all  the Slingshot ends pre_beta2, pre_alpha, pre_delta, pre_EC, ENP_PHOX2A+, plus KO_only
                          ctr  pre_beta2, pre_alpha, pre_delta, pre_EC, ENP_PHOX2A+ (KO_only has 11 control cells)
                          KO   pre_EC, ENP_PHOX2A+, KO_only, pre_alpha_KO (no KO cells in pre_alpha, pre_beta2,
                               pre_delta)
  fates      fate probabilities toward the fixed terminal states for every cell; summary = mean per label x genotype
Writes ${OUT_DIR}/day_analysis/D15/trajectory/ (reruns overwrite); {run} = pseudotime (all cells), pseudotime_ctr,
pseudotime_KO:
  cellrank_{run}_fates.csv          barcode, label, genotype, data-driven macrostate, fate probability per terminal state
  cellrank_{run}_fate_summary.csv   mean fate probability per label x genotype
  cellrank_{run}_macrostates.csv    data-driven macrostates and terminal states (cells per state, by genotype, main
                                    label, search bound)
Run: sbatch ../figures/Figure5/scRNAseq/7.3d_cellrank.sb
"""
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import anndata as ad
import cellrank as cr
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

OUT_DIR, REPO_DIR = Path(os.environ["OUT_DIR"]), Path(os.environ["REPO_DIR"])
DD = OUT_DIR / "day_analysis" / "D15"
SUB, TR = DD / "subcluster_endocrine", DD / "trajectory"
SEED = 1234
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
ENDS = {"all": ["pre_beta2", "pre_alpha", "pre_delta", "pre_EC", "ENP_PHOX2A+", "KO_only"],
        "ctr": ["pre_beta2", "pre_alpha", "pre_delta", "pre_EC", "ENP_PHOX2A+"],
        "KO": ["pre_EC", "ENP_PHOX2A+", "KO_only", "pre_alpha_KO"]}


def load():
    """The D15 endocrine cells: r0.6 names, genotype, SCT B PCs 1-30, Slingshot time."""
    sc_ = pd.read_csv(SUB / "subclusters.csv", index_col=0)
    pca = pd.read_csv(SUB / "SCT_B_pca.csv.gz", index_col=0).reindex(sc_.index)
    nm = pd.read_csv(REPO_DIR / "study_config" / "annotation" / "D15_endocrine_r0.6.tsv", sep="\t", dtype=str,
                     keep_default_na=False)
    a = ad.AnnData(X=sparse.csr_matrix((len(sc_), 1), dtype=np.float32), obs=pd.DataFrame(index=sc_.index))
    a.obs["label"] = pd.Categorical(sc_.sub_r0p6.astype(str).map(dict(zip(nm.subcluster, nm.label))),
                                    categories=list(nm.label))
    assert not a.obs.label.isna().any()
    a.obs["genotype"] = np.where(a.obs_names.str.contains("-KO_"), "KO", "ctr")
    a.obsm["X_pca"] = pca.iloc[:, :30].to_numpy()
    a.obs["slingshot_time"] = slingshot_time(a)
    return a


def slingshot_time(a):
    s = pd.read_csv(TR / "slingshot_pc30_cells.csv", index_col=0).reindex(a.obs_names)
    pt = s.filter(like="pt_").to_numpy(); w = s.filter(like="w_").to_numpy()
    pt = np.nan_to_num(pt); w = np.nan_to_num(w)
    t = (pt * w).sum(1) / np.maximum(w.sum(1), 1e-12)
    return t / t.max()


def macrostates(g):
    """Eigengap search over 4..hi states; lower hi when the chosen n would split a complex-conjugate pair."""
    for hi in range(12, 4, -1):
        try:
            g.compute_macrostates(n_states=[4, hi], cluster_key="label")
            return hi
        except ValueError as e:
            if "complex conjugate" not in str(e):
                raise
            print("  macrostates: upper bound", hi, "splits a complex-conjugate pair; retrying with", hi - 1)
    raise ValueError("no macrostate number between 4 and 5 avoids splitting complex-conjugate eigenvalues")


def run(name, a, kernel, cells):
    g = cr.estimators.GPCCA(kernel)
    g.compute_schur(n_components=20)
    a.obs["macrostate"] = pd.Series(np.nan, index=a.obs_names, dtype=object)
    try:
        hi = macrostates(g)
        g.predict_terminal_states()
        a.obs["macrostate"] = g.macrostates.astype(object).to_numpy()
        ms = a.obs.dropna(subset=["macrostate"])
        mt = ms.groupby("macrostate").agg(cells=("label", "size"),
                                         ctr=("genotype", lambda x: int((x == "ctr").sum())),
                                         KO=("genotype", lambda x: int((x == "KO").sum())),
                                         main_label=("label", lambda x: x.value_counts().index[0]))
        mt["terminal"] = mt.index.isin(g.terminal_states.cat.categories)
        mt["search_max"] = hi
        mt.to_csv(TR / f"cellrank_{name}_macrostates.csv")
        print(name, f"data-driven macrostates ({len(mt)}, search 4-{hi}):\n", mt.to_string())
    except Exception as e:   # keep going to the fixed terminal states
        (TR / f"cellrank_{name}_macrostates.csv").unlink(missing_ok=True)
        print(name, "macrostates failed:", e)
    ends = ENDS[cells]
    term = a.obs.label.astype(str).where(a.obs.label.astype(str).isin(ends))
    g.set_terminal_states(states=term.astype("category"), cluster_key="label")
    g.compute_fate_probabilities(n_jobs=NCPU, use_petsc=False)   # petsc4py in the env lacks Mat.getVecs (CellRank 2.0.7); scipy solver instead
    fp = g.fate_probabilities
    fates = pd.DataFrame(np.asarray(fp), index=a.obs_names, columns=list(fp.names))
    out = pd.concat([a.obs[["label", "genotype", "macrostate"]], fates.round(4)], axis=1)
    out.to_csv(TR / f"cellrank_{name}_fates.csv")
    summ = out.groupby(["label", "genotype"], observed=True)[list(fates.columns)].mean().round(3)
    summ.insert(0, "cells", out.groupby(["label", "genotype"], observed=True).size())
    summ.to_csv(TR / f"cellrank_{name}_fate_summary.csv")
    print(name, "mean fate probability by label x genotype:\n", summ.to_string())


def kernel(a):
    sc.pp.neighbors(a, use_rep="X_pca", n_neighbors=30, random_state=SEED)
    ck = cr.kernels.ConnectivityKernel(a).compute_transition_matrix()
    pk = cr.kernels.PseudotimeKernel(a, time_key="slingshot_time").compute_transition_matrix()
    return 0.8 * pk + 0.2 * ck


def main():
    a = load()
    print(a)
    run("pseudotime", a, kernel(a), "all")
    for gt in ["ctr", "KO"]:
        b = a[(a.obs.genotype == gt).to_numpy()].copy()
        print(f"\n== {gt} only: {b.n_obs} cells; labels:", b.obs.label.value_counts().to_dict())
        run(f"pseudotime_{gt}", b, kernel(b), gt)
    print("wrote", TR)


if __name__ == "__main__":
    main()
