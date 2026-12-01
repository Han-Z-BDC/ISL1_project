"""Status report of the D15 + D22 (scVI, alpha_beta_EC subset) alpha / beta potential work, built on the Mac.

Request (user, 2026-12-01): "before we make any decision, can you give me a report of what we already have in html"
-- the inputs for the third figure (alpha / beta potential of the progenitors on the D15 + D22 scVI integration):
integration (7.2), trajectory (7.4a Slingshot, 7.4c scVelo, 7.4d CellRank), gene patterns (7.4g-i), alpha bias
(7.3i), the competency plan (7.4f, not run) and the open decisions. Nothing is recomputed except plots of existing
tables (UMAP by label with the Slingshot curves, pseudotime, fate bars).

Inputs copied from Alpine (out_all/day_analysis) into results/trajectory/D15_D22_status/, keeping the folder layout:
  ssh ... 'cd .../out_all/day_analysis; tar czf - integration_D15_D22_endocrine_alpha_beta_EC/{umap_overview.png,
    d15_to_d22_scvi.csv,metrics_*.csv,composition.csv} integration_.../trajectory/{cells.csv,slingshot_scvi_*.csv,
    cellrank_pseudotime*_fate_summary.csv,cellrank_*fates.png,scvelo_*.png,gene_patterns_*_k10.*,...}
    D15/trajectory/alpha_bias/D15_D22' | tar xzf -
Writes results/trajectory/D15_D22_status/index.html (images embedded, self-contained) and fig_*.png (reruns overwrite).
Run from scRNAseq/: ~/anaconda3/envs/schicar/bin/python analysis/scripts/build_d15_d22_status_report.py  (base anaconda matplotlib fails to import)
"""
import base64
import html
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SC = Path(__file__).resolve().parents[2]
R = SC / "results" / "trajectory" / "D15_D22_status"
I = R / "integration_D15_D22_endocrine_alpha_beta_EC"
T = I / "trajectory"
AB = R / "D15" / "trajectory" / "alpha_bias" / "D15_D22"
pal = pd.read_csv(SC / "study_config" / "annotation" / "label_colours.tsv", sep="\t")
PAL = dict(zip(pal["label"], pal["colour"]))
ORDER = ["D15 ENP1", "D15 ENP2", "D15 ENP_FEV_high", "D15 pre_EC", "D15 pre_beta1", "D15 pre_beta2", "D15 pre_alpha_KO",
         "D15 pre_alpha", "SC_beta", "SC_alpha", "SC_EC1", "SC_EC2"]
col = lambda l: PAL.get(l.replace("D15 ", ""), "#999999")
GT = [("ctr", "Control"), ("KO", "ISL1 KO")]


def table(df, fmt=None, idx=False):
    fmt = fmt or {}
    d = df.reset_index() if idx else df
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in d.columns)
    rows = []
    for _, r in d.iterrows():
        tds = []
        for c, v in r.items():
            if isinstance(v, (float, np.floating)):
                f = fmt.get(c, "{:.3g}")
                tds.append(f"<td class=n>{'' if pd.isna(v) else f.format(v)}</td>")
            elif isinstance(v, (int, np.integer)):
                tds.append(f"<td class=n>{v:,}</td>")
            else:
                tds.append(f"<td>{html.escape(str(v))}</td>")
        rows.append("<tr>" + "".join(tds) + "</tr>")
    return f"<div class=tw><table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table></div>"


def img(p, cap, w="100%"):
    # embedded (base64) so index.html is one self-contained file
    b64 = base64.b64encode(Path(p).read_bytes()).decode()
    return f"<figure><img src='data:image/png;base64,{b64}' style='max-width:{w}'><figcaption>{cap}</figcaption></figure>"


# ---- data
cells = pd.read_csv(T / "cells.csv", index_col=0)
sl = pd.read_csv(T / "slingshot_scvi_cells.csv", index_col=0)
curves = pd.read_csv(T / "slingshot_scvi_curves_2d.csv")
lin = pd.read_csv(T / "slingshot_scvi_lineages.csv")
LNAME = {"Lineage1": "beta", "Lineage2": "alpha", "Lineage3": "EC2", "Lineage4": "EC1"}
LCOL = {"Lineage1": "#d95f02", "Lineage2": "#1f78b4", "Lineage3": "#7570b3", "Lineage4": "#e7298a"}
w = sl[[c for c in sl.columns if c.startswith("w_")]].fillna(0).to_numpy()
p = sl[[c for c in sl.columns if c.startswith("pt_")]].fillna(0).to_numpy()
sl["pt"] = (w * p).sum(1) / np.maximum(w.sum(1), 1e-9)
sl["pt"] = (sl["pt"] - sl["pt"].min()) / (sl["pt"].max() - sl["pt"].min())
cells = cells.join(sl[["pt"]])
rng = np.random.default_rng(1234)
cells = cells.iloc[rng.permutation(len(cells))]

# ---- fig 1: scVI UMAP by label, control | KO, Slingshot curves
fig, axs = plt.subplots(1, 2, figsize=(11, 5.2))
for ax, (g, gl) in zip(axs, GT):
    oth = cells[cells.genotype != g]
    ax.scatter(oth.UMAP1, oth.UMAP2, s=1, c="#e6e6e6", lw=0, rasterized=True)
    x = cells[cells.genotype == g]
    ax.scatter(x.UMAP1, x.UMAP2, s=1.5, c=[col(l) for l in x.label], lw=0, rasterized=True)
    for ln, cv in curves.groupby("lineage"):
        ax.plot(cv.UMAP1, cv.UMAP2, c="black", lw=2.2)
        ax.plot(cv.UMAP1, cv.UMAP2, c=LCOL[ln], lw=1.4)
        e = cv.iloc[-1]; ax.text(e.UMAP1, e.UMAP2, " " + LNAME[ln], fontsize=8, weight="bold", color=LCOL[ln])
    ax.set_title(f"{gl} ({len(x):,} cells)", fontsize=10, loc="left"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal", adjustable="datalim")
h = [plt.Line2D([], [], marker="o", ls="", ms=5, color=col(l), label=l) for l in ORDER]
fig.legend(handles=h, loc="center right", fontsize=7, frameon=False)
fig.subplots_adjust(right=0.83, wspace=0.05)
fig.savefig(R / "fig_umap_labels.png", dpi=130); plt.close(fig)

# ---- fig 2: pseudotime (weight-averaged Slingshot, 0-1)
fig, axs = plt.subplots(1, 2, figsize=(11, 5))
for ax, (g, gl) in zip(axs, GT):
    x = cells[cells.genotype == g]
    ax.scatter(cells.UMAP1, cells.UMAP2, s=1, c="#eeeeee", lw=0, rasterized=True)
    sc = ax.scatter(x.UMAP1, x.UMAP2, s=1.5, c=x.pt, cmap="viridis", vmin=0, vmax=1, lw=0, rasterized=True)
    ax.set_title(gl, fontsize=10, loc="left"); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal", adjustable="datalim")
fig.colorbar(sc, ax=axs, shrink=0.6, label="Slingshot pseudotime (weight-averaged, 0-1)")
fig.savefig(R / "fig_umap_pseudotime.png", dpi=130); plt.close(fig)

# ---- fig 3: mean CellRank fates per D15 label (pseudotime kernel): all-cells run (ctr, KO), control-only, KO-only runs
fa = pd.read_csv(T / "cellrank_pseudotime_fate_summary.csv")
fc = pd.read_csv(T / "cellrank_pseudotime_ctr_fate_summary.csv")
fk = pd.read_csv(T / "cellrank_pseudotime_KO_fate_summary.csv")
D15L = [l for l in ORDER if l.startswith("D15 ")]
ENDS = ["SC_beta", "SC_alpha", "SC_EC2", "SC_EC1", "D15 pre_alpha_KO"]
ECOL = {"SC_beta": PAL["SC_beta"], "SC_alpha": PAL["SC_alpha"], "SC_EC2": PAL["SC_EC2"], "SC_EC1": PAL["SC_EC1"],
        "D15 pre_alpha_KO": PAL["pre_alpha_KO"]}
panels = [("All cells, control", fa[fa.genotype == "ctr"]), ("All cells, KO", fa[fa.genotype == "KO"]),
          ("Control-only run", fc), ("KO-only run", fk)]
fig, axs = plt.subplots(1, 4, figsize=(15, 3.8))
for ax, (t, d) in zip(axs, panels):
    d = d.set_index("label").reindex(D15L)   # same rows in every panel; labels without cells stay empty
    left = np.zeros(len(d))
    for e in ENDS:
        if e in d.columns:
            v = d[e].fillna(0).to_numpy(); ax.barh(range(len(d)), v, left=left, color=ECOL[e]); left += v
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([f"{l.replace('D15 ', '')} ({'-' if pd.isna(n) else int(n)})" for l, n in zip(d.index, d.cells)], fontsize=7)
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_title(t, fontsize=9, loc="left"); ax.tick_params(labelsize=7)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=ECOL[e]) for e in ENDS], labels=[e.replace("D15 ", "D15 ") for e in ENDS],
           loc="lower center", ncol=5, fontsize=8, frameon=False)
fig.subplots_adjust(bottom=0.22, wspace=0.55, left=0.07, right=0.99)
fig.savefig(R / "fig_fates_bars.png", dpi=130); plt.close(fig)

# ---- tables
comp = pd.read_csv(I / "composition.csv")
comp["label"] = pd.Categorical(comp["label"], ORDER, ordered=True)
comp = comp.sort_values("label")[["stage", "label", "ctr", "KO"]].rename(columns={"ctr": "control"})
mix = pd.read_csv(I / "metrics_stage_mixing.csv")
lk = pd.read_csv(I / "metrics_label_kept.csv")
d2 = pd.read_csv(I / "d15_to_d22_scvi.csv")
tests = pd.read_csv(T / "slingshot_scvi_tests.csv").fillna("")
tests["lineage"] = tests["lineage"].astype(str).replace({"1": "1 beta", "2": "2 alpha", "3": "3 EC2", "4": "4 EC1"})
lin["lineage"] = lin["lineage"].map(lambda l: f"{l} ({LNAME[l]})")
ck = pd.read_csv(AB / "check1.csv")
ck = ck[ck.kernel == "pseudotime"][["subcluster", "genotype", "cells", "S < 0.05", "P_alpha median", "P_beta median",
                                   "P_EC median", "bias median"]]
cor = pd.read_csv(AB / "correlations.csv")
gp = pd.read_csv(T / "gene_patterns_k10.csv", keep_default_na=False)
gpn = gp.groupby("cluster").size().rename("genes").reset_index()
GPD = {1: "late beta rise at D22, KO flat (TTR, CALB2, SLC30A8, ACVR1C, PDX1)",
       2: "late alpha rise, KO lags (GCG, ISL1, ARX, ETV1, PAX6, HHEX, MAF)",
       3: "mid rise, KO higher and still rising at the stop (FEV, LMX1A, MNX1, NKX6-1)",
       4: "mid-path peak turned off late on beta / alpha (NKX2-2, INSM1, FOXP2, SSTR2)",
       5: "up in KO at the alpha stop (GAST, AMBP, GAL, XBP1, CUX2, NR0B1)",
       6: "early, lower in KO from the start",
       7: "early progenitor genes falling (SOX4, DLK1, NEUROG3, PAX4)",
       8: "high early in KO only (TBX5, SOX11, GATA3)",
       9: "rise toward every end in both genotypes (CHGA, CRYBA2, SCG3, ASCL1)",
       10: "rise toward EC2 at D22, KO = control (TPH1, PCSK1, HIF1A, NEUROD4, TWIST1)"}
gpn["pattern (DECISIONS.md, 7.4i)"] = gpn["cluster"].map(GPD)

# ---- html
CSS = """
:root{--bg:#fff;--fg:#1d1d1f;--mut:#6e6e73;--line:#e3e3e6;--card:#f6f6f8;--acc:#b2182b;--ok:#1a7f37;--warn:#9a6700}
@media (prefers-color-scheme:dark){:root{--bg:#161618;--fg:#ececf0;--mut:#a0a0a8;--line:#333338;--card:#1f1f23}}
body{background:var(--bg);color:var(--fg);font:14px/1.5 -apple-system,Helvetica,Arial,sans-serif;margin:0}
main{max-width:1100px;margin:0 auto;padding:24px 16px 80px}
h1{font-size:24px;margin:0 0 4px} h2{font-size:18px;margin:36px 0 8px;border-bottom:1px solid var(--line);padding-bottom:4px}
h3{font-size:15px;margin:20px 0 6px} .sub{color:var(--mut)} p,li{max-width:900px}
.tw{overflow-x:auto;margin:8px 0} table{border-collapse:collapse;font-size:12.5px}
th,td{border-bottom:1px solid var(--line);padding:3px 8px;text-align:left;vertical-align:top} td.n{text-align:right;font-variant-numeric:tabular-nums}
th{color:var(--mut);font-weight:600} figure{margin:10px 0} figure img{width:100%;border:1px solid var(--line);border-radius:6px;background:#fff}
figcaption{color:var(--mut);font-size:12.5px;margin-top:4px}
.card{background:var(--card);border-radius:8px;padding:12px 16px;margin:12px 0} .tag{font-size:11px;font-weight:700;padding:1px 6px;border-radius:4px;margin-right:6px}
.done{background:#dafbe1;color:#1a7f37} .open{background:#fff8c5;color:#9a6700} .no{background:#ffebe9;color:#cf222e}
nav a{margin-right:12px;color:var(--acc);text-decoration:none;font-size:13px} .g2{display:grid;grid-template-columns:1fr 1fr;gap:12px}
@media (max-width:700px){.g2{grid-template-columns:1fr}}
"""
S = []
S.append("<h1>D15 + D22 alpha / beta potential: what we have</h1>")
S.append("<p class=sub>Status report for the third figure (alpha / beta potential of the endocrine progenitors, D15 + D22 scVI "
         "integration, alpha_beta_EC subset). Built 2026-12-01 from the existing outputs on Alpine; nothing rerun. "
         "Sources: scRNAseq/DECISIONS.md (steps 7.2, 7.3i, 7.4, competency question).</p>")
S.append("<nav><a href='#sum'>Summary</a><a href='#int'>Integration</a><a href='#traj'>Trajectory</a><a href='#fate'>Fates</a>"
         "<a href='#vel'>Velocity</a><a href='#bias'>Alpha bias</a><a href='#gp'>Gene patterns</a><a href='#comp'>Competency plan</a>"
         "<a href='#open'>Open decisions</a></nav>")
S.append("<h2 id=sum>Summary</h2><div class=card><ul>"
         "<li><span class='tag done'>done</span>scVI integration of D15 endocrine + D22 alpha / beta / EC cells (retrained on the "
         "alpha_beta_EC subset; accepted 2026-11-20).</li>"
         "<li><span class='tag done'>done</span>Slingshot on the scVI latent: 4 lineages (beta, alpha, EC2, EC1) from D15 ENP1; "
         "KO progression differs on every lineage.</li>"
         "<li><span class='tag done'>done</span>CellRank 2 fates (pseudotime kernel = main; all cells, control-only, KO-only runs).</li>"
         "<li><span class='tag done'>done</span>Per-cell alpha bias P(α) / (P(α) + P(β)) of the D15 progenitors (7.3i): continuous, "
         "follows pseudotime; the KO shift toward alpha is lost beta potential.</li>"
         "<li><span class='tag done'>done</span>Gene patterns along the lineages (7.4g-i, k = 10).</li>"
         "<li><span class='tag no'>problem</span>Velocity runs backwards (latent time highest in D15 ENP1), so velocity-based fates are "
         "only a check.</li>"
         "<li><span class='tag no'>problem</span>The D22 EC ends take most of the fate probability; many KO cells have P(α) + P(β) &lt; 0.05.</li>"
         "<li><span class='tag no'>problem</span>No KO cells reach D22 alpha / beta (2 and 1 cells): KO alpha / beta potential can only "
         "be read from D15 cells.</li>"
         "<li><span class='tag open'>open</span>tradeSeq on D15 + D22 (7.4e) cancelled at ~45% (chunks not combined).</li>"
         "<li><span class='tag open'>open</span>Competency analysis (7.4f): draft plan only, not run; progenitor grouping undecided.</li>"
         "</ul></div>")

S.append("<h2 id=int>1. Integration (7.2, scVI)</h2>")
S.append("<p>D15 endocrine subset + D22 endocrine cells; delta, KO_only, ENP_PHOX2A+ (D15) and SC_delta, ENP, GHRL+ (D22) left "
         "out and the integration retrained on the kept cells (user, 2026-11-19). scVI on the counts of 3,000 variable genes, batch = "
         "stage, S − G2M covariate; genotype not corrected. scVI chosen for less over-correction (user, 2026-11-19).</p>")
S.append("<div class=g2><div><h3>Cells per label</h3>" + table(comp) + "</div><div><h3>Nearest D22 label of the D15 cells (scVI, %)</h3>"
         + table(d2, {c: "{:.0f}" for c in d2.columns}) + "<h3>Integration metrics (30 nearest neighbours, %)</h3>"
         "<p class=sub>Stage mixing (other-stage neighbours)</p>" + table(mix, {c: "{:.1f}" for c in mix.columns})
         + "<p class=sub>Same-label neighbours</p>" + table(lk, {c: "{:.1f}" for c in lk.columns}) + "</div></div>")
S.append(img(R / "fig_umap_labels.png", "scVI UMAP of the alpha_beta_EC subset, control | ISL1 KO (the other genotype grey), "
             "coloured by label; Slingshot curves (7.4a) drawn on the UMAP (fitted on the scVI latent)."))
S.append(img(I / "umap_overview.png", "7.2d overview (uncorrected, Harmony, RPCA, scVI) by stage / genotype / label."))

S.append("<h2 id=traj>2. Trajectory (7.4a Slingshot on the scVI latent)</h2>")
S.append("<p>Start D15 ENP1, ends fixed to the D22 labels. One shared trajectory for control and KO (user, 2026-11-20). The beta "
         "lineage passes D15 pre_EC before pre_beta1 (in this scVI 82% of pre_beta1 cells sit next to SC_EC2); accepted by the "
         "user (2026-11-20).</p>")
S.append(table(lin))
S.append("<h3>condiments tests (KO vs control)</h3>" + table(tests, {"statistic": "{:.3f}", "p.value": "{:.2g}"}))
S.append(img(R / "fig_umap_pseudotime.png", "Slingshot pseudotime averaged over the lineages with the curve weights, scaled 0-1 "
             "(the single value used by the CellRank pseudotime kernel and in 7.3i)."))

S.append("<h2 id=fate>3. CellRank fates (7.4d, pseudotime kernel)</h2>")
S.append("<p>Kernel 0.8 Slingshot pseudotime + 0.2 connectivity; fixed terminal states = the Slingshot ends with ≥ 50 cells of the "
         "genotype. Runs: all cells (ends SC_beta, SC_alpha, SC_EC1, SC_EC2), control only (same ends), KO only (ends SC_EC1, "
         "SC_EC2, D15 pre_alpha_KO; no alpha / beta end has KO cells). Mean fate probability per D15 label:</p>")
S.append(img(R / "fig_fates_bars.png", "Mean fate probabilities per D15 label (number of cells). All-cells run: ENP_FEV_high beta "
             "fate 0.10 control vs 0.03 KO, alpha early unchanged. Control-only run: more alpha / beta mass (ENP_FEV_high beta 0.20; "
             "ENP1 alpha 0.34 vs beta 0.13). KO-only run: no alpha / beta ends (no KO cells reach them)."))
S.append("<div class=g2><div><h3>All cells</h3>" + table(fa) + "</div><div><h3>Control-only run</h3>" + table(fc)
         + "<h3>KO-only run</h3>" + table(fk) + "</div></div>")
S.append("<div class=g2>" + img(T / "cellrank_pseudotime_fates.png", "CellRank fate probabilities, all cells (pseudotime kernel).")
         + img(T / "cellrank_pseudotime_ctr_fates.png", "Control-only run.") + "</div>")
S.append(img(T / "cellrank_pseudotime_KO_fates.png", "KO-only run (ends SC_EC1, SC_EC2, D15 pre_alpha_KO).", "70%"))

S.append("<h2 id=vel>4. RNA velocity (7.4c scVelo)</h2>")
S.append("<p><b>Velocity runs backwards</b> on these data, as on D15 alone: latent time is highest in D15 ENP1 (median 0.84) and "
         "the velocity kernel's only data-driven terminal state is ENP1 (all, control and KO runs). Spearman of latent time with "
         "Slingshot pseudotime is mixed (control beta 0.35, KO beta −0.70, control EC2 −0.53). Not followed up; fates are read from "
         "the pseudotime kernel.</p>")
S.append("<div class=g2>" + img(T / "scvelo_latent_time.png", "scVelo latent time.") + img(T / "scvelo_stream_2d.png", "Velocity stream on the scVI UMAP.") + "</div>")

S.append("<h2 id=bias>5. Alpha vs beta bias of the progenitors (7.3i)</h2>")
S.append("<p>Per cell bias = P(α) / (P(α) + P(β)) from the all-cells run (pseudotime kernel); S = P(α) + P(β). Cells: D15 ENP1, "
         "ENP2, ENP_FEV_high, pre_alpha_KO, pre_EC. α = SC_alpha, β = SC_beta, EC = SC_EC1 + SC_EC2. Values are comparable within "
         "this dataset, not with the D15-only run (different end states).</p>")
S.append(table(ck, {"P_alpha median": "{:.3f}", "P_beta median": "{:.3f}", "P_EC median": "{:.3f}", "bias median": "{:.2f}"}))
S.append("<h3>Spearman correlation of the bias with P(EC) and with pseudotime</h3>" + table(cor, {c: "{:.2f}" for c in cor.columns}))
S.append("<div class=card><b>Reading (DECISIONS.md, 2026-11-21):</b> no clear alpha / beta separation, one broad peak per "
         "subcluster; the bias follows position along the trunk (control −0.60 with pseudotime); within ENP_FEV_high unrelated to the "
         "EC fate. KO lacks the strongly beta-leaning ENP_FEV_high cells: P(β) about halved, P(α) unchanged, so the KO shift toward "
         "alpha is lost beta potential. A small alpha-leaning group sits at the earliest ENP1 tip in both genotypes. The EC ends take "
         "most of the probability (P(EC) median 0.78-0.98); S &lt; 0.05 in ENP_FEV_high control 65 / KO 408 and pre_EC control 106 / "
         "KO 581 of 712 cells.</div>")
S.append("<div class=g2>" + img(AB / "umap_pseudotime.png", "Bias on the scVI UMAP (pseudotime kernel).")
         + img(AB / "hist_pseudotime.png", "Distribution per subcluster x genotype.") + "</div>")
S.append("<div class=g2>" + img(AB / "vs_pt_pseudotime.png", "Bias vs pseudotime.") + img(AB / "vs_ec_pseudotime.png", "Bias vs P(EC).") + "</div>")
S.append("<p class=sub>The current figures plot/D15/trajectory/alpha_bias_{umap,hist}.pdf use the D15-only fates (7.3d), not these.</p>")

S.append("<h2 id=gp>6. Gene patterns along the lineages (7.4g-i)</h2>")
S.append("<p>Cells on a lineage need curve weight ≥ 0.5 and a label on its path; KO vs control tests stay within a stage (D15 or "
         "D22). KO never reaches the D22 beta / alpha branches, so beta / alpha are tested at D15 only; EC1 / EC2 at D22 with many KO "
         "cells. 7.4g: beta stop window lost 1 gene (ACVR1C), gained 105, 38 switched on after the stop and missing in KO (LMO2, "
         "SLC17A6, ALDH1A1, ...); alpha stop lost 93 (ARX, TLE4, RGS4, THRB, NPY, ...), gained 445, 539 on after the stop and "
         "missing in KO (GCG, CRH, UCN3, PAX3, PAX5, ...). Working classification: k = 10 (user, 2026-11-21).</p>")
S.append(table(gpn))
S.append("<div class=g2>" + img(T / "gene_patterns_heatmap_k10.png", "k = 10 heatmap.") + img(T / "gene_patterns_curves_k10.png", "k = 10 curves.") + "</div>")

S.append("<h2 id=comp>7. Competency question (7.4f, plan only, not run)</h2>")
S.append("<div class=card><b>Experimental findings (user, 2026-11-20):</b> alpha competency lasts until ~D18 and is then lost; beta "
         "competency lasts until ~D26. In the ISL1 KO, alpha-competent cells turn on NKX6-1 (not in control alpha-competent cells) "
         "but keep alpha competency until D18. ISL1 overexpression, even in KO cells, rescues alpha and beta and reduces EC, so D15 "
         "pre_EC cells are probably still competent (EC kept as an end state).</div>")
S.append("<p><b>Goal:</b> define alpha- and beta-competent progenitors on the D15 + D22 trajectory and say why their competency "
         "differs. D15 is inside both windows; D22 is after the alpha window, so D22 progenitors should be beta-competent only. "
         "D22 progenitors (\"ENP\", 135 cells, 128 control) stay out of the integration and enter by expression only.</p>")
S.append("<h3>Draft steps (analysis/scripts/7.4f_competency.py, marked do-not-run)</h3><ol>"
         "<li><b>Groups</b> among D15 ENP1, ENP2, ENP_FEV_high per genotype from fates only (both kernels must agree): alpha-biased "
         "bias ≥ 2/3, beta-biased ≤ 1/3, with P(α) + P(β) ≥ 0.2; else mixed / EC-directed. Never from markers.</li>"
         "<li><b>Checks:</b> NKX6-1 on in KO alpha-biased cells, off in control; D22 ENP beta-like.</li>"
         "<li><b>Where / when:</b> D15 state, cell cycle, latent time, Slingshot time per group.</li>"
         "<li><b>Why:</b> per-sample pseudobulk edgeR: alpha vs beta (control, KO), KO vs control within each group; alpha / beta "
         "programs; core alpha genes = also alpha-up in KO.</li>"
         "<li><b>Time:</b> D22 ENP scored on the programs + classifier (descriptive: stage = batch).</li>"
         "<li><b>Later:</b> TF activity (decoupler + CollecTRI, not installed), cross with ISL1 CUT&amp;RUN and the bulk KO.</li></ol>"
         "<p class=sub>Not written yet: 7.4f_pseudobulk_edger.R and 7.4f_competency.sb.</p>")

S.append("<h2 id=open>8. Open decisions</h2><div class=card><ol>"
         "<li><b>How to define alpha- vs beta-leaning progenitors.</b> The draft's fixed cut-offs meet a continuous bias that tracks "
         "pseudotime. Proposed options (2026-12-01): A rank the bias within pseudotime bins in control (top / bottom third); "
         "B fixed cut-offs as drafted; C no groups, test genes against the continuous bias with pseudotime as a covariate.</li>"
         "<li><b>Kernel:</b> pseudotime only (velocity backwards) instead of \"both kernels agree\".</li>"
         "<li><b>Include D15 pre_EC</b> (competent per the rescue experiment; has a bias in D15 + D22).</li>"
         "<li><b>KO cells:</b> own fates (squeezed by the EC ends) or placed by a classifier trained on control groups.</li>"
         "<li><b>Which fate run</b>: all-cells run (current 7.3i) or the control-only run (ENP1 alpha-leaning, larger α / β mass) for "
         "control grouping.</li>"
         "<li>edgeR contrasts and thresholds; the D22 ENP comparison.</li>"
         "<li>Not decided earlier: D15 + D22 tradeSeq rerun (7.4e); whether to look into the backward velocity.</li></ol></div>")

page = ("<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>"
        f"<title>D15 + D22 alpha / beta potential</title><style>{CSS}</style></head><body><main>{''.join(S)}</main></body></html>")
(R / "index.html").write_text(page)
print("wrote", R / "index.html")
