"""Step 7.4j: statistics for the D15 progenitor groups of the D15 + D22 trajectory (after 7.3i).

Request (user, 2026-12-01): "can we make those conclusions with statistics (since we have replicates)" -- (1) along the
trajectory beta potential increases, alpha potential decreases and EC-locking becomes more significant; (2) in the KO
EC-locking is stronger, and alpha-leaning cells accumulate in middle progenitors; "run all three tests".
Groups (DECISIONS.md, progenitor grouping): all-cells CellRank fates, pseudotime kernel (7.4d, via 7.3i
alpha_bias_cells_pseudotime.csv); alpha-leaning = P(alpha) + P(beta) >= 0.05 and bias > 0.5; beta-leaning = the same
and bias < 0.5; EC-committed = P(alpha) + P(beta) < 0.05. Replicates = the two D15 samples per genotype.
Units: D15 clusters; pseudotime bins of the weight-averaged Slingshot pseudotime (0-1): 0-0.4, 0.4-0.5, 0.5-0.6,
  0.6-0.7, 0.7-1.
Tests
  1 trend      within each sample (cells as units: the trend is within one sample), logistic regression of each group
               (alpha-leaning, beta-leaning, EC-committed; yes / no) on the step along (a) the shared trunk clusters
               ENP1 -> ENP2 -> ENP_FEV_high -> pre_EC (steps 0-3) and (b) the pseudotime bins 0-0.4 ... 0.6-0.7 (0-3;
               the 0.7-1 bin mixes the alpha and beta branches and is left out); odds ratio per step, Wald p. Also one
               model per genotype with the sample as a covariate.
  2 genotype   per cluster / bin with both genotypes: KO vs control on the replicate counts (the 4 samples are the
               units), quasi-binomial GLM (binomial, dispersion max(1, Pearson chi2 / df), t test on df_resid = 2;
               not tested when no sample or every sample has the outcome); outcomes:
               EC-committed, beta-leaning, alpha-leaning; odds ratio KO / control; BH within outcome x unit type.
               0.5 added to every count of a unit when any count is 0.
  4 alpha share  (user, 2026-12-02: "Yes, add it"; the histogram and panel D differ because panel D divides by all
               cells and KO late-trunk cells are mostly EC-committed): outcome "alpha of alpha + beta" = alpha-leaning
               among the alpha- + beta-leaning cells (EC-committed cells left out), in the trend (1) and genotype (2)
               tests; a sample with no alpha- or beta-leaning cell in a unit is not tested.
  3 alpha potential  as 2, outcome = cells with P(alpha) >= 0.1 (and >= 0.05): are there more cells with alpha
               potential in the KO, or only more alpha-leaning cells (lost beta)?
Writes ${OUT_DIR}/day_analysis/D15/trajectory/alpha_bias/D15_D22/ (reruns overwrite):
  group_tests_trend.tsv, group_tests_genotype.tsv
Run: sbatch ../figures/Figure6/scRNAseq/7.4j_progenitor_group_tests.sb   (CELLRANK_ENV python: statsmodels)
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

DA = Path(os.environ["OUT_DIR"]) / "day_analysis"
AB = DA / "D15" / "trajectory" / "alpha_bias" / "D15_D22"
INT = DA / "integration_D15_D22_endocrine_alpha_beta_EC" / "trajectory"
S_MIN = 0.05
TRUNK = ["ENP1", "ENP2", "ENP_FEV_high", "pre_EC"]
BR = [0, 0.4, 0.5, 0.6, 0.7, 1]
BL = ["0-0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", "0.7-1"]
GROUPS = ["alpha-leaning", "beta-leaning", "EC-committed"]
SHARE = "alpha of alpha + beta"   # alpha-leaning among the alpha- + beta-leaning cells

d = pd.read_csv(AB / "alpha_bias_cells_pseudotime.csv", index_col=0)
c = pd.read_csv(INT / "cells.csv", index_col=0, usecols=["barcode", "sample"])
d = d.join(c)
assert d["sample"].notna().all() and d.pseudotime.notna().all()
d["grp"] = np.select([d.S < S_MIN, d.bias > 0.5], ["EC-committed", "alpha-leaning"], "beta-leaning")
d["tbin"] = pd.cut(d.pseudotime, BR, labels=BL, include_lowest=True).astype(str)
d["Pa10"] = d.P_alpha >= 0.1
d["Pa05"] = d.P_alpha >= 0.05
print(d.groupby(["genotype", "grp"]).size().unstack(), "\n")


def logit_trend(y, x, cov=None):
    X = pd.DataFrame({"step": x})
    if cov is not None:
        X = X.join(pd.get_dummies(cov, drop_first=True, dtype=float))
    X = sm.add_constant(X.astype(float))
    try:
        f = sm.Logit(y.astype(float), X).fit(disp=0)
        return np.exp(f.params["step"]), f.pvalues["step"]
    except Exception:   # perfect separation or a constant outcome
        return np.nan, np.nan


# ---- 1 trend
rows = []
for axis, sub, step in [("trunk clusters", d[d.lab.isin(TRUNK)], lambda x: x.lab.map({l: i for i, l in enumerate(TRUNK)})),
                        ("pseudotime bins 0-0.7", d[d.tbin != "0.7-1"], lambda x: x.tbin.map({b: i for i, b in enumerate(BL[:4])}))]:
    for g in GROUPS + [SHARE]:
        sg = sub[sub.grp != "EC-committed"] if g == SHARE else sub
        g = "alpha-leaning" if g == SHARE else g
        gl = SHARE if sg is not sub else g
        for geno, x in sg.groupby("genotype"):
            pct = x.groupby(step(x)).apply(lambda z: round(100 * (z.grp == g).mean(), 1), include_groups=False).tolist()
            orr, p = logit_trend((x.grp == g), step(x), x["sample"])
            rows.append(dict(axis=axis, group=gl, genotype=geno, sample="both (sample covariate)", OR_per_step=orr, p=p,
                             pct_by_step=pct, cells=len(x)))
            for smp, z in x.groupby("sample"):
                orr, p = logit_trend((z.grp == g), step(z))
                rows.append(dict(axis=axis, group=gl, genotype=geno, sample=smp, OR_per_step=orr, p=p,
                                 pct_by_step=z.groupby(step(z)).apply(lambda q: round(100 * (q.grp == g).mean(), 1),
                                                                      include_groups=False).tolist(), cells=len(z)))
tr = pd.DataFrame(rows)
tr.to_csv(AB / "group_tests_trend.tsv", sep="\t", index=False)


# ---- 2 + 3 genotype, replicate-level quasi-binomial
def qb(k, n, ko):
    """k successes of n per sample, ko = 1 for KO samples; returns OR KO / control, t-test p (df_resid).
    Dispersion = max(1, Pearson chi2 / df_resid): with 2 residual df the estimate can fall below 1 and would make the
    test more liberal than a plain binomial one. Not tested (NaN) when no sample, or every sample, has the outcome."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    if (n == 0).any() or k.sum() == 0 or (k == n).all():
        return np.nan, np.nan
    if (k == 0).any() or (k == n).any():
        k, n = k + 0.5, n + 1.0
    X = sm.add_constant(np.asarray(ko, float))
    f = sm.GLM(np.column_stack([k, n - k]), X, family=sm.families.Binomial()).fit()
    phi = max(1.0, f.pearson_chi2 / f.df_resid)
    b, se = f.params[1], f.bse[1] * np.sqrt(phi)
    df = max(int(f.df_resid), 1)
    return np.exp(b), 2 * stats.t.sf(abs(b / se), df)


OUT = {"EC-committed": lambda x: x.grp == "EC-committed", "beta-leaning": lambda x: x.grp == "beta-leaning",
       "alpha-leaning": lambda x: x.grp == "alpha-leaning", "P(alpha) >= 0.1": lambda x: x.Pa10,
       "P(alpha) >= 0.05": lambda x: x.Pa05, SHARE: lambda x: x.grp == "alpha-leaning"}
SUB = {SHARE: lambda x: x.grp != "EC-committed"}   # cells the outcome is counted among (default: all)
rows = []
for utype, col in [("cluster", "lab"), ("pseudotime bin", "tbin")]:
    for u, x in d.groupby(col):
        if x.genotype.nunique() < 2:
            continue
        cnt = x.groupby(["genotype", "sample"]).size()
        if (cnt.groupby(level=0).size() < 2).any():
            continue
        for o, fn in OUT.items():
            xs = x[SUB[o](x)] if o in SUB else x
            s = xs.assign(y=fn(xs)).groupby(["genotype", "sample"]).y.agg(["sum", "size"])
            s = s.reindex(cnt.index, fill_value=0).reset_index()
            orr, p = qb(s["sum"], s["size"], (s.genotype == "KO").astype(int))
            pc = s.assign(pct=100 * s["sum"] / s["size"])
            rows.append(dict(unit_type=utype, unit=u, outcome=o, OR_KO_vs_ctr=orr, p=p,
                             ctr_pct=pc[pc.genotype == "ctr"].pct.round(1).tolist(),
                             KO_pct=pc[pc.genotype == "KO"].pct.round(1).tolist(),
                             ctr_cells=pc[pc.genotype == "ctr"]["size"].tolist(), KO_cells=pc[pc.genotype == "KO"]["size"].tolist()))
ge = pd.DataFrame(rows)
ge["padj"] = np.nan
for _, idx in ge.groupby(["unit_type", "outcome"]).groups.items():
    ge.loc[idx, "padj"] = multipletests(ge.loc[idx, "p"].fillna(1), method="fdr_bh")[1]
order = {u: i for i, u in enumerate(["ENP1", "ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1", "pre_alpha_KO"] + BL)}
ge = ge.sort_values(["outcome", "unit_type", "unit"], key=lambda v: v.map(order) if v.name == "unit" else v, kind="stable")
ge.to_csv(AB / "group_tests_genotype.tsv", sep="\t", index=False)

pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 40)
print("== 1 trend (OR per step; both = sample covariate)")
print(tr[tr["sample"].str.startswith("both")].round({"OR_per_step": 2, "p": 6}).to_string(index=False))
print("\nper sample p (all):", tr[~tr["sample"].str.startswith("both")].groupby(["axis", "group", "genotype"]).p.max().round(6).to_string())
print("\n== 2 + 3 genotype (replicate-level quasi-binomial)")
print(ge.round({"OR_KO_vs_ctr": 2, "p": 4, "padj": 4}).to_string(index=False))
