"""Step 7.4d: CellRank 2 fate probabilities and terminal states of the D15 + D22 endocrine integration (after 7.4a).

  graph      30 nearest neighbours on the scVI latent (exact, sklearn), built per run
  kernel     0.8 PseudotimeKernel on Slingshot pseudotime (7.4a; one value per cell = lineage-weight-averaged
             pseudotime, scaled to 0-1) + 0.2 ConnectivityKernel
  states     data-driven: GPCCA macrostates (Schur vectors, n chosen by eigengap, 4-12) and predicted terminal states;
             when the chosen n would split a complex-conjugate eigenvalue pair, the search is retried with the upper
             bound lowered by one (12 -> 11 -> ...); the bound used is in the macrostates table (search_max)
             fixed: the clusters that end the 7.4a Slingshot lineages (SC_beta, SC_alpha, SC_EC1, SC_EC2); per
             genotype the ends with >= 50 cells of that genotype, and for KO also D15 pre_alpha_KO
             (ctr: SC_beta, SC_alpha, SC_EC1, SC_EC2; KO: SC_EC1, SC_EC2, D15 pre_alpha_KO)
  cells      all cells (shared graph), and a control-only and a KO-only run (graph rebuilt within the genotype;
             pseudotime = the shared Slingshot pseudotime)
  fates      fate probabilities toward the fixed terminal states; summary = mean per label x genotype
Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/ (reruns overwrite); {run} =
pseudotime (all cells), pseudotime_ctr, pseudotime_KO:
  cellrank_{run}_fates.csv          barcode, label, stage, genotype, data-driven macrostate, fate probability per
                                    terminal state
  cellrank_{run}_fate_summary.csv   mean fate probability per label x genotype
  cellrank_{run}_macrostates.csv    data-driven macrostates and terminal states (cells per state, by genotype)
Run: sbatch ../figures/Figure6/scRNAseq/7.4d_cellrank.sb   (CELLRANK_ENV python)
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

OUT_DIR = Path(os.environ["OUT_DIR"])
TR = OUT_DIR / "day_analysis" / "integration_D15_D22_endocrine_alpha_beta_EC" / "trajectory"
MIN_END = 50                                  # per-genotype fixed ends: >= 50 cells of that genotype
GENO_EXTRA = {"KO": ["D15 pre_alpha_KO"]}     # where KO alpha-side cells stop
SEED, NCPU = 1234, int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))


def load():
    """Cells, labels, genotype and scVI latent of 7.4 prep; Slingshot time."""
    ce = pd.read_csv(TR / "cells.csv", index_col=0)
    lat = pd.read_csv(TR / "scvi_latent.csv.gz", index_col=0).reindex(ce.index)
    a = ad.AnnData(X=sparse.csr_matrix((len(ce), 1), dtype=np.float32), obs=pd.DataFrame(index=ce.index))
    d15 = sorted(l for l in ce.label.unique() if l.startswith("D15 "))
    d22 = [l for l in ["SC_alpha", "SC_beta", "SC_delta", "GHRL+", "ENP", "SC_EC1", "SC_EC2"] if l in set(ce.label)]
    cats = d15 + d22 + sorted(set(ce.label) - set(d15) - set(d22))
    a.obs["label"] = pd.Categorical(ce.label.to_numpy(), categories=cats)
    a.obs["stage"] = ce.stage.to_numpy(); a.obs["genotype"] = ce.genotype.to_numpy()
    a.obsm["X_scvi"] = lat.to_numpy()
    a.obs["slingshot_time"] = slingshot_time(a)
    return a


def slingshot_ends():
    ln = pd.read_csv(TR / "slingshot_scvi_lineages.csv")
    return list(dict.fromkeys(c.split(" -> ")[-1] for c in ln.clusters))


def slingshot_time(a):
    s = pd.read_csv(TR / "slingshot_scvi_cells.csv", index_col=0).reindex(a.obs_names)
    pt = np.nan_to_num(s.filter(like="pt_").to_numpy()); w = np.nan_to_num(s.filter(like="w_").to_numpy())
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


def run(name, a, ends):
    # scanpy 1.11.5 + scipy 1.17.1 (CELLRANK_ENV): the default pynndescent neighbours fail above a few thousand cells
    # (csr_array has no getnnz), so exact neighbours with sklearn
    sc.pp.neighbors(a, use_rep="X_scvi", n_neighbors=30, random_state=SEED, transformer="sklearn")
    ck = cr.kernels.ConnectivityKernel(a).compute_transition_matrix()
    pk = cr.kernels.PseudotimeKernel(a, time_key="slingshot_time").compute_transition_matrix()
    g = cr.estimators.GPCCA(0.8 * pk + 0.2 * ck)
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
    lab = a.obs.label.astype(str)
    g.set_terminal_states(states=lab.where(lab.isin(ends)).astype("category"), cluster_key="label")
    g.compute_fate_probabilities(n_jobs=NCPU, use_petsc=False)   # petsc4py in the env lacks Mat.getVecs (CellRank 2.0.7)
    fp = g.fate_probabilities
    fates = pd.DataFrame(np.asarray(fp), index=a.obs_names, columns=list(fp.names))
    out = pd.concat([a.obs[["label", "stage", "genotype", "macrostate"]], fates.round(4)], axis=1)
    out.to_csv(TR / f"cellrank_{name}_fates.csv")
    summ = out.groupby(["label", "genotype"], observed=True)[list(fates.columns)].mean().round(3)
    summ.insert(0, "cells", out.groupby(["label", "genotype"], observed=True).size())
    summ.to_csv(TR / f"cellrank_{name}_fate_summary.csv")
    print(name, "mean fate probability by label x genotype:\n", summ.to_string())


def main():
    a = load()
    ends = slingshot_ends()
    print("terminal states (Slingshot lineage ends):", ends)
    run("pseudotime", a, ends)
    for gt in ["ctr", "KO"]:
        b = a[(a.obs.genotype == gt).to_numpy()].copy()
        n = b.obs.label.astype(str).value_counts()
        e = [x for x in ends if n.get(x, 0) >= MIN_END] + [x for x in GENO_EXTRA.get(gt, []) if n.get(x, 0) >= MIN_END]
        print(f"\n== {gt} only: {b.n_obs} cells; fixed ends: {e}")
        run(f"pseudotime_{gt}", b, list(dict.fromkeys(e)))
    print("wrote", TR)


if __name__ == "__main__":
    main()
