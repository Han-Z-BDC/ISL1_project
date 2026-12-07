# ISL1 CUT&RUN x D15 scRNA-seq trajectory genes (Figure 5)

**Question.** How many genes of each D15 trajectory gene cluster (scRNAseq 7.3h: 3,118 KO vs control genes, k = 10,
C1-C10) carry an ISL1 site, per CUT&RUN stage (D15, D18, D22) and at any stage, through the TSS or through an ABC
enhancer; what the ISL1 signal at these sites looks like; and which TFs among the direct targets lead the clusters.

## Inputs

All paths are in `config.sh`.

| Data | Source | Used |
|---|---|---|
| ISL1 CUT&RUN, control line, D15 / D18 / D22, 3 libraries per day | `CUTnRUN/` and `figures/Figure5/CUTnRUN/` (on scratch) | step 13 site -> gene links (`abc_targets/links.tsv`), step 08 per-day mean bigWigs, step 04 MACS3 narrowPeaks (summits) |
| D15 trajectory genes | `scRNAseq` 7.3h (`pseudobulk/gene_patterns/gene_patterns_k10.csv`) and 7.3l (`pseudobulk/pb_curve.csv`) | cluster per gene; the background = the other genes tested along the D15 lineages |
| ABC predictions | diff-multiome ABC run, `/pl/active/ZhuLab_BDC/Han_analysis/diff_multiome_2026/out/abc/results` | groups ENP2, ENP3, early_SC_alpha (as CUT&RUN step 13) |
| Genes | 10x GRCh38 2020-A `genes.gtf` | TSSs |
| TF list | Lambert et al. 2018 (`scRNAseq/study_config/annotation/TF_names_v_1.01.txt`) | TFs among the targets |

## Definitions

- **Bound.** A CUT&RUN step 13 link: a merged ISL1 site (pooled macs3_ge2 consensus of D15 / D18 / D22) within
  +/- 1 kb of any TSS of the gene, or overlapping an ABC element (ABC >= 0.02) linked to it in ENP2, ENP3 or
  early_SC_alpha. Per stage: a linked site called on that day; any stage: any linked site.
- **Binding mode** per gene and stage, from the sites called that day: TSS = a site within +/- 1 kb of a TSS
  (step 13 source TSS or TSS+ABC); enhancer = a site linked only through an ABC element. Categories TSS only,
  TSS + enhancer, enhancer only, and all.
- **Direct target.** A C1-C10 gene bound at any stage (no KO expression criterion beyond being a trajectory gene).
- **Background.** The 11,374 other genes tested along the D15 lineages (7.3l), expressed but not called. 20 genes
  without a GTF gene TSS (mitochondrial, renamed duplicates) are dropped.

## Steps

Run on Alpine from this folder with `sbatch`; outputs in `results/12_trajectory_binding/` (not in git).

| Script | What | Output |
|---|---|---|
| `scripts/12_trajectory_binding.sb` (acpu, 4 CPUs, 15 GB; `12_trajectory_binding.R`, `isl1_summits.R`) | `prep`: binding per gene and stage, Fisher test per cluster vs background; deepTools computeMatrix on the bigWigs (TSS +/- 3 kb and the heatmap sites); `plot`: signal heatmap and profiles; `mode`: binding mode per stage; `within`: each cluster vs the other nine | `genes.tsv`, `binding_by_cluster.tsv`, `tss_signal.tsv`, `target_signal.tsv`, `genes_mode.tsv`, `binding_mode.tsv`, `within_clusters.tsv`, `within_chisq.tsv`, `isl1_binding_by_cluster.pdf`, `isl1_tss_heatmap.pdf`, `isl1_tss_profile.pdf`, `isl1_binding_mode.pdf` |
| `scripts/12_target_tf_enrich.sb` (acpu, 2 CPUs, 8 GB; `12_target_tf_enrich.R`, then `12_tf_summary.R`) | TFs among the direct targets of each cluster; candidate-TF summary and network | `target_TFs.csv`, `target_TF_counts.csv`, `isl1_target_TF_summary.pdf`, `isl1_target_TF_network.pdf` |
| `scripts/12_abc_bedpe_TFs.sh` (acpu, cpu-testing) | ABC enhancer -> gene links of the 15 candidate TFs, for the genome-browser panels | `abc_bedpe_TFs/{ENP2,ENP3,early_SC_alpha,all_groups}_TF_links.bedpe.gz` |

Order: CUT&RUN steps 04, 08 and 13 and scRNAseq 7.3h (GENESET=pseudobulk) / 7.3l first; then
`12_trajectory_binding.sb`, then `12_target_tf_enrich.sb` and `12_abc_bedpe_TFs.sh`.

Figure 5 uses `isl1_binding_mode.pdf`, `isl1_target_TF_network.pdf` and the ABC links of the TFs (browser tracks);
the supplement uses `isl1_tss_heatmap.pdf`.

## Methods

- **Cluster vs background.** Fisher's exact test per cluster and stage on bound / not bound, BH over all cluster x
  stage tests (separately for TSS-bound).
- **Binding mode.** Fisher's exact test per cluster, stage and category against the background (category vs not, all
  genes), BH within a category over cluster x stage. Adjusted check: logistic regression per stage and category,
  category ~ cluster (background = reference) + log2(1 + ABC elements of the gene) + mean logCPM along the D15
  lineages (7.3l); ABC elements = distinct non-self-promoter elements linked to the gene (ABC >= 0.02) in any of the
  three groups. Figure `isl1_binding_mode.pdf`: stacked bars (TSS only / TSS + enhancer / enhancer only) per stage with
  the total bound and its Fisher stars, background dashed; stage panels 1.32 x 1.58 in, page 5.1 x 2.8 in.
- **Within the trajectory genes.** Universe = the 3,118 C1-C10 genes; per stage (target = a TSS or ABC-enhancer site
  called that day) each cluster vs the other nine: 2 x 2 Fisher's exact test, two-sided, BH over 10 clusters x 3
  stages; per stage a 10 x 2 chi-square on the target fraction. `within_clusters.tsv` colours the network nodes.
- **Signal heatmap.** The 2,357 direct targets of C1-C10, each at its strongest ISL1 site (peak score) of the kind
  that makes it a target: a site within +/- 1 kb of a TSS for the 1,349 TSS-bound genes, a site in a linked ABC
  element for the 1,008 enhancer-only genes; each row centred on that site's strongest MACS3 summit (max -log10 p
  among the libraries of the days the site was called on, the CUT&RUN step 06 rule; `isl1_summits.R`); +/- 3 kb in
  50 bp bins of the per-day mean bigWigs (background-normalised CPM). TSS-bound rows first in each cluster, marked by
  a bar on the left (dark = TSS, light = enhancer only) with the counts next to it; rows sorted within each part by
  the mean signal over +/- 500 bp and the three days; colour cap = 99th percentile of the rows. Sized to sit next to
  the scRNAseq gene-pattern heatmap (panel 3.5 in tall, cluster heights in proportion to their targets, each day 0.41
  in wide). The bigWigs are copied to node-local disk before computeMatrix (parallel reads from /scratch stalled).
- **Candidate TFs** (user, 2026-11-25). TFs (Lambert 2018) among the direct targets of each cluster
  (`target_TFs.csv`: cluster, bound / TSS-bound per stage, sites). TFs chosen by the user from a table ranked by
  binding (bound at D15 or at >= 2 stages first), then the best-lineage FDR of the 7.3l pseudobulk KO test:

  | Column | TFs |
  |---|---|
  | C1 | SIM1, PDX1, PBX3, FOXO1, TBX3 |
  | C4 | PAX6, ETV1, ARX, HHEX, CREB3L2 |
  | C7 + C8 | FEV, ASCL2 (C7), LMX1A, MNX1, HEY2 (C8) |

  ISL1 itself is left out (user: many of its binding sites come from the ISL1 cDNA). Network
  `isl1_target_TF_network.pdf` (194 x 72 pt): top-down tree ISL1 -> cluster -> TF, C7 and C8 as separate nodes; TF
  names Arial 8 pt at 45 degrees, node labels Arial bold 5 pt (cairo_pdf; the Arial files are in
  `~/.local/share/fonts` on Alpine). Legend: node colour = within-cluster result (red enriched at any stage, blue
  depleted, grey n.s.); TF dot filled = TSS site at any stage, open = enhancer only.
- **ABC links of the TFs.** Links whose gene is one of the 15 TFs, from each group's
  `EnhancerPredictionsFull_threshold0.02_self_promoter.bedpe.gz`; each gene's own promoter element (containing its
  TSS) dropped.

## Results

| Bound (TSS or enhancer) | any stage | D15 | D18 | D22 |
|---|---|---|---|---|
| background | 77% | 33% | 65% | 72% |
| C1 | 80% | **42%** | **72%** | 75% |
| C4 | 78% | **44%** | 70% | 72% |
| C10 | **63%** (lower) | 25% | **53%** (lower) | **58%** (lower) |
| C2, C3, C5-C9 | 73-79% | 30-37% | 60-69% | 64-72% (C8 64%, lower) |

- About three quarters of all expressed genes are linked to an ISL1 site, so every cluster's bound fraction is high
  and the clusters differ modestly from the background.
- More bound than the background: C1 (beta, ISL1-dependent: ISL1, PDX1, FOXO1, PBX3, LMO2) at D15 (OR 1.50, FDR
  0.002) and D18 (OR 1.38, FDR 0.04); C4 (alpha: ARX, ETV1, PAX6, HHEX) at D15 (OR 1.64, FDR 2e-4). Less bound: C10
  (higher in KO, EC rise in KO) at any stage, D18 and D22 (OR 0.50-0.61); C8 at D22 (OR 0.68).
- **Binding mode.** Enhancer only is the category where clusters exceed the background (background 19% / 27% / 24% at
  D15 / D18 / D22). C4 is the clearest: 33% at D15 (OR 2.1, adjusted 1.7, FDR 6e-4), 40% at D18; C1 28% at D15 (OR
  1.7, adjusted 1.5, FDR 0.03); their higher total binding at D15 holds after the adjustment (all bound: C1 adjusted
  OR 1.4, C4 1.5). At D18 / D22 most clusters have more enhancer-only genes in the Fisher test, but after the
  adjustment only C6, C7 and C9 keep it at one or two stages (more ABC elements raise the chance of an enhancer-only
  site, OR 2.3-2.7 per doubling). TSS only is lower than the background in most clusters (C6, C8, C10 at every stage);
  C10 is less bound in every category. So the ISL1-dependent beta (C1) and alpha (C4) clusters are bound early (D15)
  and mainly through distal enhancers; no cluster is enriched for TSS binding.
- **Within the trajectory genes:**

  | Stage | Chi-square p | All C1-C10 bound | Enriched (FDR) | Depleted (FDR) |
  |---|---|---|---|---|
  | D15 | 2.7e-6 | 35% | C1 42% (OR 1.40, 0.02), C4 44% (OR 1.55, 0.003) | C8 30% (OR 0.76, 0.046), C10 25% (OR 0.60, 0.02) |
  | D18 | 5.2e-4 | 66% | C1 72% (OR 1.37, 0.046) | C10 53% (OR 0.56, 0.003) |
  | D22 | 1.1e-3 | 68% | C1 75% (OR 1.45, 0.02) | C10 58% (OR 0.62, 0.02) |

- **TSS signal.** TSS-bound alone is lower than the background in most clusters (OR 0.4-0.8; background 53% at any
  stage) and the mean TSS signal is highest in the background (many broadly expressed genes with strong promoter
  signal). ISL1 TSS signal rises from D15 / D18 to D22 in every group.
- **Direct targets and TFs per cluster** (TFs excluding ISL1 in the network header): C1 280 targets / 16 TFs, C2 132 /
  11, C3 269 / 16, C4 288 / 19, C5 182 / 14, C6 307 / 30, C7 185 / 8, C8 350 / 20, C9 246 / 9, C10 118 / 11. FEV, MNX1
  and HEY2 are first bound at D18; all five C7 + C8 TFs are enhancer-bound. Every candidate TF has 1-10 ABC enhancer
  links per group (CREB3L2 and FOXO1 the fewest; LMX1A, MNX1, FEV, ARX, SIM1 the most).
