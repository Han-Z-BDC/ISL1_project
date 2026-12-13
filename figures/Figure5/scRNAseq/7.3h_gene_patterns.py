"""Step 7.3h: k-means clustering of the D15 KO vs control trajectory genes by their expression along the beta, alpha
and EC lineages in control and KO (after 7.3l and 7.3m).

  genes     the 7.3l pseudobulk calls with curves on the three lineages (curve test on any lineage, or past-the-stop
            missing / kept on in KO; KO-state-only genes are not clustered) plus the 7.3m tradeSeq calls (genes called
            only by tradeSeq tagged "tS only"); sources = those calls; line-wide = pseudobulk curve call on all three
            lineages in the same direction
  curves    per lineage (Slingshot 7.3a PCs 1-30; beta = lineage ending in pre_beta2, alpha = pre_alpha, EC = pre_EC):
            cells with curve weight >= W_MIN, NBIN equal-width pseudotime bins over the lineage; per genotype and bin
            the curve-weighted mean log1p expression (7.1d X), then a 3-bin moving average within the lineage. A bin
            with < MIN_CELLS cells of a genotype is "not reached" (empty for every gene: KO cells never reach the late
            beta and alpha bins); those columns are left out of the clustering, not filled in.
  features  the kept bins of the 6 curves (beta ctr | beta KO | alpha ctr | alpha KO | EC ctr | EC KO), z-scored per
            gene across all of them together, so differences between lineages and between genotypes count, not the
            gene's overall level
  clusters  k-means, k = 10 (n_init 50, seed 1234); clusters numbered by where the curves peak; per-gene silhouette
Writes ${OUT_DIR}/day_analysis/D15/trajectory/pseudobulk/gene_patterns/ (reruns overwrite):
  gene_pattern_curves.csv        gene, lineage, genotype, bin, pseudotime, cells, mean, smoothed
  gene_patterns_k10.csv          gene, cluster, silhouette, level_max, line_wide, sources
  gene_pattern_clusters_k10.csv  cluster: genes, mean silhouette, line-wide genes, top sources, top genes
  gene_patterns_heatmap_k10.png, gene_patterns_curves_k10.png
Run: sbatch ../figures/Figure5/scRNAseq/7.3h_gene_patterns.sb   (CELLRANK_ENV python)
"""
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_samples

OUT_DIR = Path(os.environ["OUT_DIR"])
DD = OUT_DIR / "day_analysis" / "D15"
SUB, TR = DD / "subcluster_endocrine", DD / "trajectory"
OUTD = TR / "pseudobulk" / "gene_patterns"
LINEAGES = {"beta": "pre_beta2", "alpha": "pre_alpha", "EC": "pre_EC"}
GENOS = ["ctr", "KO"]
W_MIN, NBIN, MIN_CELLS = 0.5, 10, 15
K, SEED = 10, 1234
COL = {("ctr", "beta"): "#2166ac", ("KO", "beta"): "#92c5de", ("ctr", "alpha"): "#b2182b",
       ("KO", "alpha"): "#f4a582", ("ctr", "EC"): "#1b7837", ("KO", "EC"): "#a6dba0"}


def gene_sources():
    g = pd.read_csv(TR / "pseudobulk" / "pb_genes.csv", keep_default_na=False)
    g = g[g.in_curves.astype(str) == "True"]
    src = {}
    for r in g.itertuples():
        tags = [f"pb curve {t}" for t in r.curve.split("; ") if t] + [f"pb past stop {t}" for t in r.after_stop.split("; ") if t]
        tags += [f"pb KO state {t}" for t in r.ko_state.split("; ") if t]
        src[r.gene] = set(tags)
    # (user, 2026-11-21) also the 7.3m tradeSeq calls (shared-range FDR < 0.05, effect >= 0.5); genes called only by
    # tradeSeq get the tag "tS only"
    t = pd.read_csv(TR / "tradeseq_full" / "tradeseq_condition_wide.csv", keep_default_na=False, low_memory=False)
    t = t[t.tradeseq_lineages != ""]
    n_new = 0
    for r in t.itertuples():
        tags = {f"tS {l}: {getattr(r, 'direction_' + l)}" for l in r.tradeseq_lineages.split(",")}
        if r.gene not in src:
            tags.add("tS only"); n_new += 1
        src.setdefault(r.gene, set()).update(tags)
    print(f"tradeSeq calls: {len(t)}; added as tradeSeq-only genes: {n_new}")
    c = pd.read_csv(TR / "pseudobulk" / "pb_curve.csv")
    c = c[c.call.astype(str) == "True"]
    d = c.groupby("gene").agg(n=("lineage", "nunique"), dirs=("direction", lambda x: set(x)))
    line_wide = set(d.index[(d.n == 3) & d.dirs.apply(lambda x: len(x) == 1 and list(x)[0] in ("higher in KO", "lower in KO"))])
    print(f"pseudobulk gene set: {len(src)} genes; line-wide (curve call on all three lineages, same direction): {len(line_wide)}")
    return src, line_wide


def main():
    OUTD.mkdir(parents=True, exist_ok=True)
    src, line_wide = gene_sources()
    a = ad.read_h5ad(SUB / "D15_endocrine.h5ad")
    cells = pd.read_csv(SUB / "subclusters.csv", index_col=0).index
    a = a[cells].copy()
    genes = [g for g in a.var_names if g in src]
    print(f"genes in any category: {len(src)}; in the expression matrix: {len(genes)}")
    tags = pd.Series({g: "; ".join(sorted(src[g])) for g in genes})
    cat_counts = pd.Series([t for g in genes for t in src[g]]).value_counts()
    print(cat_counts.to_string())
    X = a[:, genes].X
    X = X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X)
    geno = a.obs.genotype.astype(str).to_numpy()
    sl = pd.read_csv(TR / "slingshot_pc30_cells.csv", index_col=0).reindex(a.obs_names)
    ln = pd.read_csv(TR / "slingshot_pc30_lineages.csv")
    end = {r.lineage: r.clusters.split(" -> ")[-1] for r in ln.itertuples()}

    # ---- curves
    rows, feats, fnames, keepcol = [], [], [], []
    for lin, fate in LINEAGES.items():
        L = [k for k, v in end.items() if v == fate][0]
        pt, w = sl[f"pt_{L}"].to_numpy(), sl[f"w_{L}"].fillna(0).to_numpy()
        on = (w >= W_MIN) & ~np.isnan(pt)
        edges = np.linspace(np.nanmin(pt[on]), np.nanmax(pt[on]), NBIN + 1)
        b = np.clip(np.digitize(pt, edges) - 1, 0, NBIN - 1)
        for g in GENOS:
            M = np.full((len(genes), NBIN), np.nan); n = np.zeros(NBIN, int)
            for i in range(NBIN):
                m = on & (geno == g) & (b == i)
                n[i] = m.sum()
                if n[i] >= MIN_CELLS:
                    ww = w[m]
                    M[:, i] = np.asarray(X[m].T @ ww).ravel() / ww.sum()
            S = pd.DataFrame(M.T).rolling(3, center=True, min_periods=1).mean().to_numpy().T
            S[:, n < MIN_CELLS] = np.nan
            for i in range(NBIN):
                rows.append(pd.DataFrame({"gene": genes, "lineage": lin, "genotype": g, "bin": i + 1,
                                          "pseudotime": round((edges[i] + edges[i + 1]) / 2, 1), "cells": int(n[i]),
                                          "mean": np.round(M[:, i], 4), "smoothed": np.round(S[:, i], 4)}))
            feats.append(S); fnames += [f"{lin}|{g}|{i + 1}" for i in range(NBIN)]
            keepcol += list(n >= MIN_CELLS)
            print(f"{lin} {g}: cells per bin {n.tolist()}")
    pd.concat(rows).to_csv(OUTD / "gene_pattern_curves.csv", index=False)
    F = np.hstack(feats); keepcol = np.array(keepcol)
    print("bins not reached (left out):", [f for f, k in zip(fnames, keepcol) if not k])
    Fk = F[:, keepcol]
    level = np.nanmax(Fk, axis=1)
    Z = (Fk - Fk.mean(1, keepdims=True)) / (Fk.std(1, keepdims=True) + 1e-9)
    ok = (level > 0) & np.isfinite(Z).all(1)
    print("genes with a usable profile:", int(ok.sum()), "of", len(genes))
    Z, gk = Z[ok], np.array(genes)[ok]

    # ---- k-means, k = 10
    k, sfx = K, f"_k{K}"
    lab_ = KMeans(n_clusters=k, n_init=50, random_state=SEED).fit(Z).labels_
    # order clusters by where the control curves peak (beta, alpha, EC order of columns)
    order = pd.Series(np.argmax(Z, axis=1)).groupby(lab_).median().sort_values().index
    remap = {old: i + 1 for i, old in enumerate(order)}
    cl = np.array([remap[x] for x in lab_])
    sil = silhouette_samples(Z, cl)

    gp = pd.DataFrame({"gene": gk, "cluster": cl, "silhouette": sil.round(3), "level_max": level[ok].round(3),
                       "line_wide": np.isin(gk, list(line_wide)), "sources": tags.reindex(gk).to_numpy()})
    gp = gp.sort_values(["cluster", "silhouette"], ascending=[True, False], kind="stable")
    gp.to_csv(OUTD / f"gene_patterns{sfx}.csv", index=False)
    crow = []
    for c, d in gp.groupby("cluster"):
        r = {"cluster": c, "genes": len(d), "mean_silhouette": round(d.silhouette.mean(), 3),
             "line_wide": int(d.line_wide.sum())}
        st = pd.Series([t for s in d.sources for t in s.split("; ")]).value_counts()
        r["top_sources"] = "; ".join(f"{t} {v}" for t, v in st.head(6).items())
        r["top_genes"] = ", ".join(d.sort_values("level_max", ascending=False).gene.head(20))
        crow.append(r)
    ct = pd.DataFrame(crow); ct.to_csv(OUTD / f"gene_pattern_clusters{sfx}.csv", index=False)
    print(ct.drop(columns=["top_sources"]).to_string(index=False))
    for r in crow:
        print(f"\ncluster {r['cluster']} ({r['genes']}): {r['top_sources']}\n  {r['top_genes']}")

    # ---- figures
    Zfull = np.full((len(gk), len(fnames)), np.nan)
    Zfull[:, keepcol] = Z
    o = np.lexsort((-sil, cl))
    fig, ax = plt.subplots(figsize=(14, 11))
    im = ax.imshow(np.ma.masked_invalid(Zfull[o]), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5,
                   interpolation="nearest")
    im.cmap.set_bad("#d9d9d9")
    for j in range(1, 6):
        ax.axvline(j * NBIN - 0.5, c="k", lw=1.2 if j % 2 == 0 else 0.5)
    ax.set_xticks([NBIN * j + NBIN / 2 - 0.5 for j in range(6)])
    ax.set_xticklabels([f"{lin} {g}" for lin in LINEAGES for g in GENOS])
    bounds = np.cumsum(np.bincount(cl[o])[1:])
    for y in bounds[:-1]:
        ax.axhline(y - 0.5, c="k", lw=0.6)
    ax.set_yticks(bounds - np.bincount(cl[o])[1:] / 2); ax.set_yticklabels([f"C{c}" for c in range(1, k + 1)])
    ax.set_title(f"{len(gk)} trajectory genes, k-means k = {k} (z-score per gene across the 6 curves; grey = KO not "
                 "reached; pseudotime left to right within each curve)", fontsize=10)
    plt.colorbar(im, ax=ax, fraction=0.02); fig.tight_layout()
    fig.savefig(OUTD / f"gene_patterns_heatmap{sfx}.png", dpi=90); plt.close(fig)
    nc = 4; nr = int(np.ceil(k / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(5 * nc, 3.6 * nr), squeeze=False)
    x = np.arange(NBIN)
    for c in range(1, k + 1):
        ax = axs.flat[c - 1]; m = cl == c
        for j, (lin, g) in enumerate([(lin, g) for lin in LINEAGES for g in GENOS]):
            y = np.nanmean(Zfull[m, j * NBIN:(j + 1) * NBIN], axis=0)
            ax.plot(x + (0 if lin == "beta" else NBIN + 1 if lin == "alpha" else 2 * NBIN + 2), y, c=COL[(g, lin)],
                    lw=2, ls="-" if g == "ctr" else "--", label=f"{lin} {g}")
        ax.axhline(0, c="#ccc", lw=0.6)
        ax.set_title(f"C{c}: {m.sum()} genes (line-wide {int(gp[gp.cluster == c].line_wide.sum())})", fontsize=10)
        ax.set_xticks([NBIN / 2, 1.5 * NBIN + 1, 2.5 * NBIN + 2]); ax.set_xticklabels(["beta", "alpha", "EC"])
    axs.flat[0].legend(fontsize=7, ncol=2)
    for ax in list(axs.flat)[k:]:
        ax.axis("off")
    fig.suptitle("Mean z-scored curves per cluster (solid = control, dashed = KO)", fontsize=12)
    fig.tight_layout(); fig.savefig(OUTD / f"gene_patterns_curves{sfx}.png", dpi=85); plt.close(fig)
    print("\nwrote", OUTD, f"gene_patterns{sfx}.csv, gene_pattern_clusters{sfx}.csv, heatmap, curves")


if __name__ == "__main__":
    main()
