# scRNA-seq: decisions and results

Decisions made by Han for this analysis, with the reason for each, and the current results. Steps refer to scripts in
`pipeline/scripts/` (single-cell-pipeline steps 1.0-1.3), `analysis/<folder>/` (study steps up to the per-day labels) and
`figures/Figure{4,5,6}/scRNAseq/` (figure steps; see each figure README). All paths come from `study_config/config.sh`; `day_analysis/` = `${OUT_DIR}/day_analysis` on scratch.

## Data

12 samples from 10x GEM-X On-Chip Multiplexing: D40 (differentiation 34), D15 and D22 (differentiation 37), each day
ctr rep1 / rep2 and ISL1 KO rep1 / rep2 from one OCM reaction. Replicates are wells of one differentiation, not
separate differentiations, and are **not paired across genotypes** (user). Sample names and order:
`study_config/samples.tsv`, `study_config/rename_manifest.csv`.

## Per-sample QC (steps 1.0-1.3), same rules for all 12 samples

| Step | Rule | Why |
|---|---|---|
| 1.0 nuclear fraction | keep cells with nuclear fraction >= 0.10 (intronic / (intronic + exonic) reads, Cell Ranger BAM `RE` tag) | removes cytoplasmic fragments without a nucleus (NF ~0.04, little MALAT1 and MT, high ribo); a %ribo cutoff and removing clusters were rejected |
| 1.1 QC | 4 MAD (counts, genes) + at least 2,000 genes + %MT <= 10 | the deeper second sequencing batch adds a low-gene peak (~1,000-1,800 genes) in D15 / D22 controls that MAD alone keeps; 3 MAD was rejected (still uneven, cuts clean D40 cells); genes, not counts, because depth differs by day; no upper cutoff |
| 1.2 SoupX | autoEstCont with the pipeline's automatic tfidfMin fallback; never a fixed rho, never one genotype only | D40 KO_1 / KO_2 fell back to tfidfMin 0.8 with 2-3 estimates (rho 1-2%, like controls): reported as a caveat |
| 1.3 doublets | remove scDblFinder calls only; Scrublet not run | Scrublet's automatic threshold fails on these channels (unimodal simulated scores) |
| no cluster removal | filtering is per cell only | whole-cluster removal was rejected |

Cells kept after 1.3: 46,477 (per-sample table from `analysis/01_preprocessing/1.4_qc_cell_accounting.py`). All
differential tests use SoupX counts.

## Per-day processing (steps 7.1, 7.1c, 7.1b)

- Each day on its own: its 4 samples merged, **no batch correction** (one OCM reaction per day; sample is confounded
  with genotype; replicates mix well).
- 7.1: damaged cells removed at the merge, after doublet removal: **nuclear fraction > 0.6** (high-NF edge streaks,
  mostly controls). Kept: D15 16,741, D22 15,874, D40 12,641. Cell-cycle scores (Seurat `cc.genes`) on log1p.
- **Normalization for the graph: SCT B** (chosen after comparing log1p, SCT, SCT + %MT regression and SCT B):
  SCTransform v2 (glmGamPoi) on the merged day as one sample, S - G2M regressed, 3,000 variable features with the
  mitochondrial (MT-) genes removed (they acted as one %MT signal that drove PC1 in D15), topped up from the
  next-ranked genes. 30 PCs, 15 neighbours, UMAP, seed 1234.
- Gene plots, markers and DE use unregressed log1p values (or SoupX counts for pseudobulks).
- 7.1b: Leiden (igraph, 2 iterations, seed 1234) at resolutions 0.2-1.2 on the SCT B graph. Resolution and annotation
  are decided day by day; 7.1g splits a cluster by Leiden restricted to its cells on the same graph; 7.1h writes the
  per-cell labels from the rules in `study_config/annotation/{day}_annotation.tsv`.

## Labels

**D22** (overview resolution 0.2): 0 **SC_alpha**, 1 **SC_beta**, 3 **SC_EC1**, 4 **SC_EC2**; cluster 2 (805 cells,
mostly control) split by 7.1g at sub-resolution 0.2 (user: "subcluster and assign pancreatic progenitor, fibroblast,
acinar and hepatic like D40"): **hepatic** (groups 0 and 1, 566 cells; AFP, FGB, HNF4A, CDX2, RBP4, APOA2),
**pancreatic progenitor** (182; ONECUT1, KRT19, SOX9, PDX1), **fibroblast** (57; COL3A1, DCN); no acinar group
(PTF1A, CPA1, CPA2, CTRB2 in <= 2% of every group). Override: r1.0 cluster 1 (346 cells, 92% control) split at
sub-resolution 0.1: **SC_delta** (143 cells, all control; SST 97%, HHEX; partly SST / INS co-expressing) and an
endocrine precursor stem, split again at 0.3: **GHRL+** (68; GHRL 96%, ARX 72%) and **ENP** (135; NEUROG3 24%, GHRL
30%). Named GHRL+ after the marker only. Not labelled separately: the NEUROG3+ cells on the KO side (inside SC_EC1 /
SC_EC2) and the small SST + GCG + INS polyhormonal end of the delta arm. Caveat: ambient INS is strong on D22 (INS
log1p > 1 in 60-100% of cells in the KO clusters); GCG shows the same low-level background in KO cells.

**D40** (overview resolution 0.2): 0 **proliferating** (MKI67 / TOP2A 75%, CHGA+ with INS / GCG), 1 **SC_EC2**, 2
**SC_EC1**, 3 **SC_beta**, 4 **SC_alpha**. EC names follow D22 by shared top-50 markers (D40 cluster 1 shares 19 with
D22 SC_EC2: TPH1, LMX1A, AFF3, HDAC9, SYT13; cluster 2 shares 12 with D22 SC_EC1: PLCL1, RUNX1T1, PRKCH, PDE4B).
Cluster 5 = **neural** (516 cells, 92% control; neural progenitors, immature neurons, radial-glia-like; off-target).
Cluster 6 split at sub-resolution 0.2: **acinar** (35; PTF1A, CPA2, CTRB2, PRSS1), **hepatic** (68; AFP, FGB,
HNF4A, also CDX2 / CDH17), **pancreatic progenitor** (104; ONECUT1, SOX9, HNF1B, KRT19), **fibroblast** (78;
COL3A1, PDGFRA, COL1A1). r0.4 cluster 9 (166 cells, 96 control / 70 KO) = **SC_delta_GHRL** (user: GHRL+ and
SC_delta merged into one label; colour = D22 SC_delta). Its control part is SST / ARX / ISL1-like, its KO part
EC-like (TPH1, SLC18A1, TAC1). No NEUROG3+ progenitors at D40.

**D15 whole day** (overview resolution 0.2, base rules only): 0 **ENP** (5,178), 1 **pre_alpha** (620, control
only), 2 **PP-hepatic** (3,844; AFP / APOB / CDX2 high, PDX1 / NKX6-1 low; named by the user, who does not expect that
many hepatic cells), 3 **PP2** (2,374), 4 **PP1** (3,806), 5 **PP-ENP** (486), 6 **fibroblast** (433).

**D15 endocrine compartment** (7.1d): r0.2 clusters 0, 1 and 5 minus 290 non-endocrine carry-over cells (FN1, VIM,
AFP, FGB, low counts, cycling; `study_config/annotation/D15_endocrine_excluded_cells.txt`): **5,994 cells**,
re-processed on their own (SCT B refit on these cells, same settings; 30 PCs, 15 neighbours, 2D and 3D UMAP, Leiden
0.2-1.2). Names at r0.6 (user; `D15_endocrine_r0.6.tsv`): 0 **pre_beta2**, 1 **ENP2**, 2 **ENP1**, 3
**ENP_PHOX2A+**, 4 **ENP_FEV_high**, 5 **pre_alpha**, 6 **pre_delta**, 7 **pre_EC**, 8 **pre_beta1**, 9
**pre_alpha_KO**, 10 **KO_only**. pre_beta1 has no beta gene that separates it well from pre_EC (shares NKX6-1,
MNX1, LMX1A, FEV, INS; lower ISL1 and HADH); ENP2 has no classic endocrine marker (TNFRSF11B and PIEZO2 are the
clearest, 50% vs 21% and 53% vs 32% of the next subtype, mostly ENP_FEV_high).

## Composition KO vs control (step 7.1l; Figures 4, 5)

Per day and label, the share of each sample's cells; 2 control vs 2 KO samples. Main test **propeller** (arcsine
square-root proportions, limma ~ genotype, eBayes robust, BH FDR per day; written out with limma, as
speckle::propeller); check: quasi-binomial GLM per label. Effect log2((KO + 0.1%) / (control + 0.1%)). Run as
`D15 D22 D40 D15_endocrine`; `day_analysis/composition_genotype/`.

- D22: every label FDR < 0.05; lower in KO SC_alpha (27.5% -> 0.02%), SC_beta (35.1% -> 0.01%), SC_delta (2.1% -> 0),
  ENP (1.9% -> 0.08%), pancreatic progenitor (2.4% -> 0.25%), hepatic (5.3% -> 2.2%), fibroblast (0.6% -> 0.17%),
  GHRL+ (0.68% -> 0.25%, FDR 0.012); higher in KO SC_EC1 (10.0% -> 37.8%), SC_EC2 (14.4% -> 59.3%).
- D40: all lower in KO except SC_EC1 (7.6% -> 35.6%) and SC_EC2 (5.3% -> 62.0%); SC_delta_GHRL 1.61% -> 1.02%
  (FDR 0.19, ns).
- D15 endocrine: lower in KO pre_alpha (18.3% -> 0%), pre_beta2 (12.1% -> 0%), pre_delta (4.0% -> 0%), pre_beta1
  (13.0% -> 3.4%); higher pre_EC (7.8% -> 23.8%), ENP_FEV_high (19.4% -> 29.1%), ENP_PHOX2A+ (7.0% -> 11.5%), ENP2
  (12.0% -> 14.5%, FDR 0.04); pre_alpha_KO and KO_only are named for their genotype (circular test); ENP1 ns; all
  others FDR < 1e-4.
- D15 whole day: KO higher ENP (24.6% -> 38.9%, FDR 0.002); lower pre_alpha (FDR 1e-4), PP1 (0.008), PP2 (0.02).
- propeller FDRs are very small because limma borrows variance across labels; the GLM is more conservative (D22 FDR
  0.002-0.08). Non-endocrine decreases in KO are partly compositional (EC labels take ~95% of KO cells).

## Figure 4: D22 + D40 EC cells

Scripts: `figures/Figure4/scRNAseq/`.

**KO vs control EC similarity (7.1m)**, per day (`day_analysis/ec_similarity/`):
- Pseudobulk correlation (sample x label, >= 20 cells, TMM logCPM, the day's 3,000 SCT B variable genes,
  gene-centred): KO EC1 vs control EC1 r 0.80-0.82 (D22) / 0.77-0.79 (D40), replicates of one genotype 0.84-0.98, KO
  EC1 vs control EC2 0.58-0.63; KO EC2 vs control EC2 0.90-0.91 / 0.84-0.86. Each KO EC type is closest to the same
  control EC type. The D22 heatmap leaves out GHRL+ (one control pseudobulk; display only).
- Pseudobulk DE (edgeR QL, 2 vs 2, FDR < 0.05, |log2FC| >= 0.5): KO vs control D22 EC1 1,152 / EC2 858, D40 EC1 982 /
  EC2 1,065; references on the same design: EC2 vs EC1 control 4,227 (D22) / 1,772 (D40); EC1 vs beta (control)
  4,605 / 3,858. EC identity genes not or barely changed (TPH1, FEV, LMX1A, SLC18A1, DDC, CHGA); ISL1 RNA higher in
  KO EC (+0.8 to +2.3; the KO allele is still transcribed).
- kNN genotype mixing within EC1 / EC2 (30 SCT B PCs, K = 30, genotype-balanced subsamples, 20 seeds; 1 = mixed): D22
  0.68-0.69, D40 0.52-0.53; replicates 0.96-1.01; EC1 vs EC2 0.07-0.16.
- Reading: KO EC cells keep their EC1 / EC2 identity but are not identical to control EC (about 1,000 DE genes;
  partial mixing).

**D22 KO EC vs control EC vs control beta (7.1o)**. Question (user): KO EC contain INS-expressing cells
(experimentally, D22 KO INS+ cells are SLC18A1+, i.e. EC-derived); how far are KO EC from control EC and control beta,
and do some KO EC carry beta identity? KO EC INS is spread over the whole population, with no separate INS-high
group, so no INS cut-off (user: "KO EC in general has more INS and it's spread"); a two-layer design (user):
- Layer 1 (`7.1o_ec_beta_model.R`): edgeR QL on the 7.1m pseudobulks of control EC1, EC2, beta and KO EC1, EC2 (>= 20
  cells), ~ 0 + group + replicate within genotype; 19,389 genes; call FDR < 0.05, |log2FC| >= 0.5. KO EC1 vs ctr EC1
  313 up / 682 down, EC2 261 / 509; KO EC1 vs ctr beta 2,339 / 2,808, EC2 3,369 / 3,611; ctr beta vs ctr EC1 2,482 /
  2,309, EC2 3,649 / 3,239. Shift of KO EC toward beta along the control beta-EC axis (|log2FC| >= 1, INS out; 0 =
  like control EC, 1 = like beta): EC1 0.19, EC2 0.09. Quadrants of the KO calls: EC-high down in KO 263 / 105,
  beta-high up in KO 59 / 60, beta-high down in KO 142 / 193 (partly beta ambient RNA in control samples), EC-high up
  56 / 50: the small EC1 shift is mostly loss of EC genes, not gain of beta genes.
- Layer 2 (`7.1o_ec_beta_cells.py`): scanpy score_genes with 100 beta-high and 100 EC-high genes (control beta vs both
  control EC types, INS out); beta index = beta - EC score. KO EC above the 99th percentile of the control cells of
  the EC type: EC1 0 of 3,416, EC2 0 of 5,374; KO EC beta score maximum -0.054 / -0.056 vs control EC 0.129 / 0.059
  and control beta median 0.103; the beta score does not rise with INS (Spearman beta index vs INS 0.04 / 0.11).
- Reading: at D22 KO EC are EC cells as far from beta as control EC; INS in KO EC comes without the rest of the beta
  program, and the data show no KO EC subset with partial beta identity. A snapshot of state; potential (e.g. the
  ISL1 overexpression rescue) is not tested by it.
- Identity heatmap (main figure; user: heatmap in the main figure, quadrant plot in the supplement): beta INS, PDX1,
  MAFA, IAPP, G6PC2, GCK, HADH, PCSK1, ERO1B, ABCC8, SLC30A8, GJD2; EC TPH1, SLC18A1, DDC, FEV, LMX1A, TAC1, ADRA2A;
  scaled group means next to log2FC KO EC vs control EC (* = called). Left out: ISL1 (KO allele), MAFB / NKX2-2 /
  NEUROD1 / PAX6 / CHGA (pan-endocrine), ADCYAP1 (higher in EC) and NKX6-1 (higher in these SC-EC than in beta: TMM
  log2CPM 7.39 / 7.20 vs 6.58). Only SLC30A8 and ADRA2A (EC1) are higher in KO EC; MAFA, HADH, ERO1B lower; the other
  beta and EC identity genes and INS are not changed. Grid 80 x 155 pt, gene names and legends 8 pt, other text
  10 pt; cairo_pdf for the beta symbol.
- Quadrant plot (supplement): every axis gene coloured by quadrant; labelled PDX1, G6PC2, IAPP, PCSK1, MAFA, ERO1B,
  SLC30A8, GJD2, TTR, INS (INS a labelled point only, not an axis gene), TPH1, SLC18A1, FEV, LMX1A, DDC; panels 120 x
  120 pt. The coloured groups are dominated by non-identity genes; the message is the near-flat fitted shift.
- Beta / EC scores of all D22 cells on the SCT B UMAP (same gene sets), control | KO, beta score blue, EC score green.
  All-cell medians (control -> KO): beta score SC_EC1 -0.169 -> -0.169, SC_EC2 -0.177 -> -0.175, control SC_beta
  0.107; KO EC show no beta-score region.
- Outputs `day_analysis/ec_beta_D22/`; figures (`fig_ec_beta.R`, `plot/D22D40/ec_beta/`): ec_beta_identity_heatmap,
  ec_beta_umap_{beta,EC}_score (+ PNG cores), ec_beta_de_counts, ec_beta_quadrant, ec_beta_scores, ec_beta_vs_INS,
  ec_beta_corr.

## Figure 5: D15 trajectory

Question (user): where the KO stops on the way to alpha / beta and which genes switch on right after (candidates for
ISL1-controlled steps).

- **7.3a Slingshot** in PCA space (SCT B PCs 1-30; never on a UMAP, curves only drawn on it), start ENP1, ends fixed to
  pre_beta2, pre_alpha, pre_delta, pre_EC, ENP_PHOX2A+ (user: the free-ended tree put pre_delta after pre_beta2).
  Lineages: ENP1 -> ENP2 -> ENP_FEV_high -> pre_beta1 -> pre_beta2 | -> pre_alpha_KO -> pre_alpha | -> pre_beta1 ->
  pre_EC | -> ENP_PHOX2A+ | -> KO_only; ENP1 -> ENP2 -> pre_delta. **One shared trajectory for control and KO** (user:
  separate trajectories would give pseudotimes that cannot be compared). condiments: KO progression differs on every
  lineage (strongest alpha, beta, delta), and KO splits between lineages differently (p < 1e-58).
- **7.3b / 7.3c velocity**: velocyto per sample, scVelo dynamical model. Velocity runs backwards on D15 (latent time
  highest in ENP1), so it is not used for direction.
- **7.3d CellRank 2** (own env `CELLRANK_ENV`): kernels 0.8 pseudotime + 0.2 connectivity (main) and 0.8 velocity +
  0.2 connectivity; fixed terminal states for fates; runs on all cells, control only and KO only (per-genotype runs
  rebuild the 30-neighbour graph within the genotype and fix the ends the genotype has). The velocity kernel's only
  data-driven terminal state is ENP1, so fates and end states are read from the pseudotime kernel. KO beta fate is
  2-3x lower at ENP_FEV_high and pre_beta1 and goes to pre_EC (and PHOX2A+); KO pre_beta1 is not an end (-> pre_EC
  0.70). Drivers (Pearson r with a fate probability in ENP1, ENP2, ENP_FEV_high; Fisher z, BH): control program
  pre_alpha 212 genes, pre_beta2 62, pre_EC 222 (both kernels).
- **7.3f / 7.3g KO vs control along the lineages** (inputs to 7.3l and 7.3h): 7.3f compares KO and control at the KO
  stop window (label and pseudotime matching) and the genes control turns on after the stop; 7.3g cuts the beta, alpha
  and EC lineages into 8 equal-count windows (curve weight >= 0.5, >= 30 cells per genotype) and tests KO vs control
  per window (log2FC 0.5, Wilcoxon FDR < 0.05, both KO replicates beyond both control replicates). **KO-line-wide
  genes**: 42 genes called in >= 15 of the 22 tested windows from ENP1 on (TSPYL5, CTSF, RBM46, GRIN3A, SMC2, SLC7A2,
  FGB, AFP, H19, ...): line differences, flagged downstream.
- **7.3j driver table**: alpha / beta / EC drivers from the control-only CellRank runs (r >= 0.2, FDR < 0.05):
  alpha 212 both + 442 one kernel, beta 62 + 359, EC 222 + 271; annotation columns for 7.3l.
- **7.3l replicate pseudobulk KO vs control, all genes** (user: a simple but comprehensive test). Summed SoupX counts
  per replicate x position, edgeR QL (filterByExpr, TMM, ~ 0 + group, robust), samples with < 10 cells dropped; call
  = FDR < 0.05 and |log2FC| >= 0.5.
  1. Curve: per lineage (beta, alpha, EC) the 8 windows of 7.3g with all four replicates; joint test of KO - control
     in every window, plus any single window (user: the joint test dilutes narrow differences). Called: 2,125 genes
     (beta 884 + 111 window only, alpha 1,091 + 288, EC 1,269 + 155); mostly level differences.
  2. Past the stop (beta, alpha): missing in KO beta 210 / alpha 979; kept on in KO beta 92 / alpha 655 (NKX6-1,
     NEUROG3, FEV, LMX1A, MNX1 kept on in KO on alpha; INS, ISL1, ARX, GCG, SST missing in KO).
  3. KO states vs the nearest control state: KO_only vs ctr ENP_FEV_high 962 up / 600 down; pre_alpha_KO vs ctr
     pre_alpha 1,395 / 1,629; ENP_PHOX2A+ 59 / 55.
- **7.3m full tradeSeq** (user): 22,824 genes (detected in >= 10 of the 5,243 cells on the beta / alpha / EC
  lineages), three lineages, 115 chunks of 200 genes, one core each, serial fit. conditionTest per lineage, l2fc = 0,
  over the **shared range** (knots up to the KO 95th percentile of pseudotime: beta knots 1-3, alpha 1-4, EC 1-4);
  Wald eigenvalue threshold 1e-4. Effect = max |log2((KO + 1) / (ctr + 1))| of the smoothed curves over the
  **well-populated KO range** (from the later of the two genotypes' 5th percentile to the KO 95th percentile; user:
  measuring from the curve start, where few cells sit, gave spurious early peaks). Call = shared FDR < 0.05 and effect
  >= 0.5: **402 genes**, 342 also 7.3l curve calls. ISL1 / PDX1 / FEV on all three lineages, ARX alpha + EC, ETV1 and
  MNX1 alpha; LMO2 and NKX6-1 not called (their difference lies past the stop). Beta lineage: 184 genes (96 lower in
  KO: ISL1, PBX3, ETS2, PAX6, NPAS3, TSHZ2, PDX1, FOXO1, INS; 88 higher: ESRRG, FEV, ZNF608).
  The association and earlyDE tests (`tradeseq_association.csv`, `tradeseq_earlyDE.csv`) keep tradeSeq's default
  eigenvalue threshold and are not reproducible between runs for genes near it; no call or figure uses them. The
  condition test (threshold 1e-4) is reproducible.
- **7.3h gene patterns** (user: unbiased clustering only, binned curves). Genes = **3,118 KO vs control trajectory
  genes** (`GENESET=pseudobulk`, run after 7.3m): the 7.3l calls (curve, single window, past the stop, KO states)
  plus 29 genes called only by tradeSeq ("tS only"; e.g. MAFB, JAZF1); line-wide genes stay in, flagged (396).
  Curves: 10 equal-width pseudotime bins per lineage (beta, alpha, EC; curve weight >= 0.5), curve-weighted mean
  log1p, 3-bin moving average; bins with < 15 cells of a genotype left out. Features z-scored per gene across the 6
  curves; k-means. Silhouette is low at every k (0.17 at k = 10): the patterns are a continuum and the clusters are
  summaries; k = 10 agreement across seeds 0.94. **Classification: k = 10** (user). Clusters (genes; TFs, Lambert
  2018):
  - C1 352 late rise toward beta, KO flat and lower (ISL1, PDX1, FOXO1, PBX3, LMO2, TBX3; TENM2, CALB2, ACVR1C)
  - C2 177 high at the curve start in control, KO lower from the start, many line-wide (SOX2, HMGA2, TFAP2B; H19)
  - C3 347 rise on all three lineages, KO follows control (MAFB, IRX2, GLIS3; CHGA, INS, TTR, SCG3)
  - C4 369 late alpha rise, KO starts but stops (ARX, ETV1, PAX6, HHEX, MAF, ESRRG; GCG, SCG5, GNAS, SLC30A8)
  - C5 239 dip then late rise on alpha, KO no recovery (MEIS1, MEIS3, NPAS3, TCF4; CPE, RGS4)
  - C6 410 early progenitor genes falling in both genotypes (NEUROG3, SOX4, RFX6, PAX4, HES1; DCC, CDKN1C, TOX)
  - C7 253 transient mid-path peak that control turns off late, KO keeps it at the stop (FEV, CUX2; SCG2, NEGR1)
  - C8 469 rise to the EC end in both genotypes, mid-path peak on beta / alpha kept in KO (LMX1A, MNX1, NKX6-1,
    NEUROD4, TWIST1, NR0B1; CRYBA2)
  - C9 313 transient mid-path peak in both, a little higher in KO (INSM1, NKX2-2; TUBB3, CDKAL1)
  - C10 189 higher in KO on every lineage, strong EC rise in KO (LHX1, ZEB1, MYC, OTX2; DUSP4, BHMT, NTM, LDHA)
  Outputs `day_analysis/D15/trajectory/pseudobulk/gene_patterns/` (`gene_patterns_k10.csv`, `gene_pattern_curves.csv`).
- ISL1 binding of the clusters, binding mode and candidate TFs: `figures/Figure5/integration/README.md`.
- Which findings depend on CellRank: the ISL1-dependent gene lists (7.3m, 7.3l, the 7.3h clusters, 7.3g windows) use
  Slingshot and expression only; CellRank gives the fates, end states, driver flags and the alpha / beta bias.
- Human TF list: Lambert et al. 2018 (`study_config/annotation/TF_names_v_1.01.txt`, 1,639 genes). LMO2 is not in it
  (LIM-only).

Figures (`figures/Figure5/scRNAseq/`; every pseudotime is Slingshot's, PCs 1-30):
- `fig_d15_trajectory.R` -> `plot/D15/trajectory/`: `slingshot_umap.pdf` / `slingshot_umap_all.pdf`,
  `lineage_tree.pdf` (background cells #d0d0d0, outlined nodes, area = cells), `ko_stop_density.pdf`,
  `ko_stop_celltypes.pdf` (cells per pseudotime bin, 20 bins, stacked by subcluster, control / KO rows; dashed stop
  line at the 95th percentile of that genotype's pseudotime: KO on beta / alpha / delta, control on EC / KO_only),
  `cellrank_fates_umap.pdf` (pseudotime kernel, all-cell run; per panel the Slingshot path to that end state, nodes
  per genotype at the median UMAP position with area = that genotype's cells, a dashed empty circle for a subcluster
  with < 20 cells of the genotype), alpha-bias panels (7.3i D15) and PNG cores (6 cm at 600 dpi, panel only). Point
  size 1.1.
- `fig_d15_gene_patterns.R`: `gene_patterns_heatmap.pdf` (3,118 genes in C1-C10, ordered within a cluster by the
  column of their maximum z; bins with < 15 cells in both genotypes dropped; dark grey = no KO cells, light grey =
  < 15 cells; colour limits +-2.5; heatmap area 2.5 x 3.5 in) and `gene_patterns_curves.pdf` (mean z per cluster,
  control solid / KO dashed, lineage colours of pre_beta2 / pre_alpha / pre_EC, red dashed KO stop).
- `fig_d15_gene_curves.R GENE ...`: one gene along the three lineages, binned as 7.3h, same style; with the feature
  plots of `figures/shared_plotting_scripts/fig_feature_dot.R D15_endocrine` (FEATURE_ONLY=1). Genes must be exported with
  `fig_export_genes.py D15`.

## Figure 6: D15 + D22 alpha / beta competence

**Integration (7.2, subset alpha_beta_EC).** D15 endocrine cells and D22 endocrine cells limited to the alpha, beta
and EC lineages (user: drop D15 pre_delta, KO_only, ENP_PHOX2A+ and D22 SC_delta, ENP, GHRL+;
`study_config/annotation/integration_subset_alpha_beta_EC.txt`), integration trained on these cells only: SCT B on the
merged cells (S - G2M regressed, MT- genes out of the 3,000 variable genes); batch = stage only, genotype not
corrected; Harmony, RPCA and scVI computed (7.2a-d); **scVI** used (user: less over-correction, keeps most of the D15
structure). No clustering; scVI latent = trajectory space, scVI UMAP = the UMAP.

**Trajectory (7.4).** Slingshot on the scVI latent, start D15 ENP1, ends fixed to D22 labels: 4 lineages, all through
ENP2 -> ENP_FEV_high: 1 -> pre_EC -> pre_beta1 -> pre_beta2 -> SC_beta; 2 -> pre_alpha_KO -> pre_alpha -> SC_alpha;
3 -> pre_EC -> SC_EC2; 4 -> SC_EC1 (accepted by the user). Velocity (7.3b D22, 7.4c) again runs backwards, so
CellRank (7.4d) fates and terminal states come from the pseudotime kernel (SC_beta, SC_alpha, SC_EC1, SC_EC2 terminal);
runs on all cells, control only, KO only. Beta fate at D15 ENP_FEV_high control 0.10 vs KO 0.03; alpha fate early
unchanged; KO early cells head to EC1 / EC2. 7.4c and the per-genotype graphs of 7.4d use exact neighbours
(`transformer="sklearn"`; the default pynndescent path fails with scipy 1.17).

**Alpha / beta bias and progenitor groups (7.3i, 7.4j).** Experimental data (user): ISL1 overexpression, even in KO
cells, rescues alpha and beta cells and reduces EC, so D15 pre_EC cells are probably still competent progenitors; EC
stays an end state (cells do fall into EC without the manipulation). Fates from the **all-cells** CellRank run,
pseudotime kernel (7.4d), one fate set for control and KO. Per cell bias = P(alpha) / (P(alpha) + P(beta)), S =
P(alpha) + P(beta), alpha = SC_alpha, beta = SC_beta, EC = SC_EC1 + SC_EC2.
- Groups (user, fixed cut-offs, then compared along pseudotime): **alpha-leaning** = S >= 0.05 and bias > 0.5;
  **beta-leaning** = S >= 0.05 and bias < 0.5; **EC-committed** = S < 0.05 (P(EC) > 0.95; user: "those cells are
  already not competent for canonical islet endocrine cells"). KO cells by the same rule; no expression classifier.
- Cells: every D15 label in the subset (ENP1, ENP2, ENP_FEV_high, pre_EC, pre_alpha_KO, pre_beta1, pre_beta2,
  pre_alpha). Control 1,075 alpha-leaning / 1,377 beta-leaning / 219 EC-committed; KO 954 / 469 / 1,054 (5,148 D15
  cells).
- No clear alpha / beta separation (one broad peak per subcluster); the bias follows position along the trunk
  (Spearman with pseudotime, control -0.60). KO lacks the strongly beta-leaning ENP_FEV_high cells: P(beta) about
  halved, P(alpha) unchanged. Median bias control -> KO: ENP2 0.51 -> 0.58, ENP_FEV_high 0.23 -> 0.41, pre_EC 0.21 ->
  0.46. Caveat: the fates come from the pseudotime kernel, so the bias is not fully independent of pseudotime.
- Tests (7.4j; `group_tests_{trend,genotype}.tsv`): trend along the trunk ENP1 -> ENP2 -> ENP_FEV_high -> pre_EC
  (logistic regression within each sample): in control alpha-leaning falls (OR 0.11 per step), beta-leaning rises
  (2.2) and EC-committed rises (6.4), p < 1e-6 in each control sample; in KO beta does not rise (OR 0.77). KO vs
  control on the replicate counts (quasi-binomial, 2 vs 2, dispersion >= 1, BH per outcome): EC-committed higher in
  ENP_FEV_high (FDR 0.046), pre_EC (0.061), pre_beta1 (0.061) and pseudotime 0.5-0.7 (0.026); beta-leaning lower in
  ENP_FEV_high, pre_EC, pre_beta1 (FDR 0.033) and pseudotime 0.5-0.7 (0.009). **Alpha-leaning among alpha + beta-leaning**
  (user: "Yes, add it"; the fourth panel): control vs KO ENP1 / ENP2 / ENP_FEV_high / pre_EC 99 / 54 / 13 / 8% vs 96 /
  73 / 40 / 62%; KO vs control ENP_FEV_high OR 4.4 (FDR 0.083), pre_EC 19 (FDR 0.083); pseudotime 0.5-0.6 OR 5.2 and
  0.6-0.7 OR 8.7 (FDR 0.017 each). With 2 replicates per genotype only the large shifts reach FDR < 0.05.
- Colours: Control green #1b7837, ISL1 KO purple #762a83 (user) in the progenitor panels, the alpha-bias histogram and
  the genotype UMAP.

**KO vs control along the D15 + D22 lineages (7.4g-i)**, as 7.3f-h, used for the KO-line-wide flag: a cell is on a
lineage only with curve weight >= 0.5 and a label on the lineage's path; every KO vs control test within one stage;
line-wide = called in >= 2/3 of the 35 window tests (24 genes, the same ones as D15). 7.4i k = 10 gene patterns.

**Competency DE (7.4k, edgeR).** Pseudobulk edgeR QL per sample x cluster x group, ENP2 + ENP_FEV_high only (user:
"Yes, ENP2 + FEV_high"; EC contrasts on ENP_FEV_high alone); design ~ 0 + cell + ctr_rep2 + KO_rep2 (cell =
genotype_cluster_group; replicates not paired across genotypes, so KO vs control contrasts are unpaired). Group
contrasts = the **mean of the per-cluster differences** (user), each cluster weighted equally; program gene = FDR <
0.05, |log2FC| >= 0.5 and the same sign in every cluster.
- Contrasts: alpha vs beta per genotype; EC vs beta per genotype and **EC_vs_beta_both** (mean of the two, program =
  same sign in every genotype x cluster term); EC_KO_specific (interaction); **alpha_beta_KO_specific** = (KO alpha -
  KO beta) - (ctr alpha - ctr beta), user: "add the interaction contrast"; KO vs control within each group.
- **Expression rule** (user, option A: "genes with very low expression should not be key regulators of competency"): a
  called gene counts only if expressed in the group where it is higher: mean logCPM >= 3.5 over that side's
  pseudobulks and detected in >= 10% of that side's cells (user: "go for logCPM>3.5 and 10% detected"; edgeR's
  average logCPM is not used, since it penalises on / off genes such as ARX). Interaction contrasts: expressed in any
  of the four groups.
- Flags (filtered out of the KO vs control programs only): KO-line-wide genes and hepatic ambient genes (from D15
  PP-hepatic vs endocrine).
- Program genes (pseudobulks with >= 20 cells, ENP2 + ENP_FEV_high; after the expression rule, before the flags; up / down =
  higher in the first / second group): alpha vs beta control 102 / 117, KO 147 / 58; EC vs beta control 22 / 22, KO 97 /
  187, both genotypes 98 / 144; EC_KO_specific 0; KO vs control within alpha-leaning 172 / 149, beta-leaning 51 / 96,
  EC-committed 10 / 43 (`competency_de/summary_enp.csv`). ARX tops the alpha side in both genotypes.
- alpha_beta_KO_specific: 91 genes FDR < 0.05, 57 program genes (42 up / 15 down); 30 are control alpha / beta program
  genes whose difference shrinks in KO, mostly beta-side (ABCC8, PAX6, TENM2, MED17). ARX, LMO4, ETS1, NKX6-1, MNX1,
  THRB and PHOX2A: no significant interaction.

**Regulators** (user: "focus on TFs and transcriptional regulators such as LMO4"; "include cofactors like LMO4 too,
and known epigenetic modifiers"): `study_config/annotation/regulators.tsv` (`build_regulator_list.py`) = Lambert 2018
TFs + EpiFactors v2.0 genes with a core chromatin function (histone modification write / read / erase, chromatin
remodeling, Polycomb, histone chaperone, DNA modification, scaffold) + AnimalTFDB 4 cofactors except the "Others"
family and non-transcriptional families + LMO3, LMO4 (missing from AnimalTFDB 4) and ERBB4 (nuclear 4ICD) by hand
(user, option B); one class per gene, TF > epigenetic > cofactor: 2,346 genes (1,639 TF, 437 epigenetic, 270
cofactor). ENP2 + ENP_FEV_high program regulators: 50.

**Fate-bias test at the single-cell level (7.4l, NEBULA)** (user: "can i do this at single cell level?"): genes whose
expression tracks the alpha / beta bias within ENP2 + ENP_FEV_high, cells with S >= 0.05 (as 7.4k). NEBULA NB mixed
model on SoupX counts per genotype (~ bias + pseudotime + cluster, offset library size, random intercept per sample)
and with genotype x bias for the KO change; per-replicate partial Spearman (pseudotime + cluster removed) must agree in
sign in both replicates. Thresholds as 7.4k (10% detected, FDR < 0.05, |log2FC| >= 0.5 over the bias range; log2FC =
NEBULA logFC / ln 2 = change from bias 0 to 1). nebula 1.5.9 in its own R library `NEBULA_LIB`, run on amem. 870
control / 873 KO cells; control 258 alpha / 244 beta genes, KO 483 / 379, interaction 372; the 7.4k ENP program genes
are confirmed (none opposite).

**Regulator heatmap** (`fig_d15_d22_regulator_heatmap.R` -> `plot/D15_D22/competency/regulator_heatmap_enp.pdf`,
`regulator_programs_enp.csv`; user: "use nebula to define KO effect, maximum 28 genes"). Program and colours from
edgeR (7.4k), KO effect from NEBULA (7.4l). **KO-effect rule** ("Rule 1"): changed only if the NEBULA KO x bias
interaction FDR < 0.05 (Flipped = NEBULA calls the gene on the other side in either genotype; else Lost / Gained by
the interaction sign); Kept = NEBULA-called on the program's side in either genotype. Rows: 28 alpha / beta
regulators (no EC): the 22 that edgeR calls and NEBULA supports (or calls changed), 5 NEBULA-only regulators called in
both genotypes (IRX2, FOXP2, RORA, NKX2-2, ZBTB7C; XBP1 left out by the user, Y-linked TBL1Y left out) and SIM1
(NEBULA only, Flipped).
- Alpha: Kept ARX, LMO4, ASCL1, TLE1, ETS1, IRX2, FOXP2, RORA, JADE1; Flipped PHOX2A; Lost KLF13, GADD45A; Gained
  FOXA1.
- Beta: Kept TLE3, ZBTB7C, POU2F2, TSHZ1, ZNF503, KLF7, MSL3, NKX6-1, NFKB1, NKX2-2, MNX1, PDX1; Flipped PAX6, SIM1;
  Gained HES6.
- Layout: rows grouped by program (label on the left), then KO effect, a KO-effect label right of each gene name;
  within a KO effect ordered by the NEBULA control log2FC (KO for ARX, not tested in control). KO-effect colours Kept
  #9e9e9e, Flipped #e08214, Lost #4393c3, Gained #d6604d. Table: all edgeR program regulators plus the NEBULA-only
  heatmap genes, with the NEBULA columns, ko_effect and in_heatmap.

Figures (`figures/Figure6/scRNAseq/`): `fig_d15_d22_umap.R` (scVI UMAP by label, stage, genotype, D15 / D22 labels),
`fig_d15_d22_trajectory.R` (lineage tree, progenitor groups on the UMAP, per cluster and per pseudotime bin, fate
UMAPs, alpha-bias UMAP and histograms), `fig_d15_d22_regulator_heatmap.R`.

## Figure conventions

- Colours: `study_config/annotation/label_colours.tsv`. D15 endocrine labels use hues not used by D22 (CIEDE2000
  distance >= 21 to SC_alpha / SC_beta / SC_EC1 / SC_EC2 on the integrated UMAP): ENP1 #9a9a00, ENP2 #1b7837,
  ENP_FEV_high #e7298a, ENP_PHOX2A+ #6e6e6e, pre_EC #3c3cff, pre_beta1 #e0b000, pre_beta2 #965a00, pre_alpha #00b3c4,
  pre_alpha_KO #3cb44b, pre_delta #00695c, KO_only #000000. Control / KO green / purple only where stated (Figure 6);
  elsewhere blue / red.
- UMAPs and feature plots: 6 cm square panels, control | KO with the other genotype in light grey; feature plots grey
  (0) to red, one scale per gene capped at the 99th percentile of expressing cells; PNG cores (panel only, 6 cm at
  600 dpi) next to the PDFs. D15 endocrine point size 1.1 (D22 / D40 0.6).
- Dot plots: control and KO side by side per gene, x = group with < 20 cells. Markers: D22 GCG ARX INS G6PC2 NKX6-1 SST
  GHRL NEUROG3 SLC18A1 TPH1 FEV AFP SOX9 COL3A1; D40 GCG ARX INS G6PC2 NKX6-1 SST GHRL SLC18A1 TPH1 FEV AFP SOX9 PRSS1
  COL3A1 SOX2; D15 endocrine NEUROG3 NEUROD1 SOX4 DLK1 TNFRSF11B PIEZO2 FEV PHOX2A LMX1A ADRA2A NKX6-1 MNX1 PDX1 INS
  ISL1 HADH NPTX2 FXYD2 ARX GCG SST HHEX.

## Open items

- Step 1.4 does not yet count the NF > 0.6 cells removed at the per-day merge.
- Caveats for the Methods: D40 KO SoupX fallback; scDblFinder run-to-run variation; the 2,000-gene rule; the NF
  rules; the strong ctr / KO separation on D22 and lower cycling in D22 / D40 KO; 2 replicates per genotype (wells of
  one differentiation).
- Output `HZ_Diff34_D40_scRNA` (October run only): decide whether to keep.
