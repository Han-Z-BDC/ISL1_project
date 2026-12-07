"""Step 7.4k (part 3): flag non-competency genes in the 7.4k DE tables (user, 2026-12-01: "filter those genes and make
the heatmap").
  line_wide        KO-line-wide genes: the D15 trajectory flag (7.3h gene_patterns_k10.csv, line_wide, 396 genes) or the
                   D15 + D22 flag (7.4i gene_patterns_k10.csv of the alpha_beta_EC subset, 24 genes)
  hepatic_ambient  genes of the D15 hepatic-like progenitors (label PP-hepatic): mean log1p (unregressed, D15_merged.h5ad
                   X) in PP-hepatic minus mean in the D15 endocrine cells (labels ENP, pre_alpha) >= 1, detected in >= 30%
                   of PP-hepatic cells and in >= 3 x the endocrine fraction (control samples carry more hepatic cells,
                   so these genes read as "lower in KO")
Each de_<contrast>.csv gets the two flags and program_filtered. Filtering applies to the KO vs control contrasts only
(de_KO_vs_ctr_* and de_pooled_KO_vs_ctr_*: program_filtered = "-" for flagged genes): within a genotype both groups come from the same samples, so
line-wide and ambient differences cancel, and the hepatic rule also catches progenitor genes (THRB, VIM, HES1, CCND1);
in the other contrasts program_filtered = program and the flags are columns only. hepatic_ambient.csv lists the hepatic
genes. Written in place (reruns overwrite).
Run: in ../figures/Figure6/scRNAseq/7.4k_competency_de.sb after the edgeR part (TOOLS python)
"""
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

DA = Path(os.environ["OUT_DIR"]) / "day_analysis"
OD = DA / "integration_D15_D22_endocrine_alpha_beta_EC" / "trajectory" / "competency_de"

lw = set()
for f in [DA / "D15" / "trajectory" / "pseudobulk" / "gene_patterns" / "gene_patterns_k10.csv",
          DA / "integration_D15_D22_endocrine_alpha_beta_EC" / "trajectory" / "gene_patterns_k10.csv"]:
    g = pd.read_csv(f, keep_default_na=False)
    lw |= set(g.loc[g.line_wide.astype(str) == "True", "gene"])
print("line-wide genes:", len(lw))

lab = pd.read_csv(DA / "D15" / "labels" / "labels.csv", index_col=0)
a = ad.read_h5ad(DA / "D15" / "D15_merged.h5ad", backed="r")
lab = lab.reindex(a.obs_names)
hep = np.where(lab.label.to_numpy() == "PP-hepatic")[0]
endo = np.where(lab.label.isin(["ENP", "pre_alpha"]).to_numpy())[0]
print("PP-hepatic cells:", len(hep), "| endocrine cells:", len(endo))


def stats(idx):
    X = a.X[np.sort(idx)]
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    return np.asarray(X.mean(0)).ravel(), np.asarray((X > 0).mean(0)).ravel()


mh, ph = stats(hep)
me, pe = stats(endo)
amb = pd.DataFrame({"gene": a.var_names, "mean_hepatic": mh, "mean_endocrine": me, "pct_hepatic": ph, "pct_endocrine": pe})
amb = amb[(amb.mean_hepatic - amb.mean_endocrine >= 1) & (amb.pct_hepatic >= 0.3) & (amb.pct_hepatic >= 3 * amb.pct_endocrine)]
amb = amb.sort_values("mean_hepatic", ascending=False, kind="stable")
amb.round(4).to_csv(OD / "hepatic_ambient.csv", index=False)
print("hepatic ambient genes:", len(amb), "| top:", " ".join(amb.gene.head(25)))
hs = set(amb.gene)

for f in sorted(OD.glob("de_*.csv")):
    d = pd.read_csv(f, keep_default_na=False)
    d["line_wide"] = d.gene.isin(lw)
    d["hepatic_ambient"] = d.gene.isin(hs)
    flt = "KO_vs_ctr" in f.stem   # de_KO_vs_ctr_* and de_pooled_KO_vs_ctr_*
    d["program_filtered"] = np.where(flt & (d.line_wide | d.hepatic_ambient), "-", d.program)
    d.to_csv(f, index=False)
    n0 = (d.program != "-").sum(); n1 = (d.program_filtered != "-").sum()
    print(f"{f.stem}: program {n0} -> {n1} after filtering (up {(d.program_filtered == 'up').sum()}, "
          f"down {(d.program_filtered == 'down').sum()})")
