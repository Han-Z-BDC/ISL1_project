# ISL1 CUT&RUN x D15 scRNA-seq trajectory genes (Figure 5)

Joins the D15 trajectory gene clusters (scRNAseq 7.3h: KO vs control genes, k = 10, C1-C10) with ISL1 CUT&RUN binding:
per CUT&RUN stage (D15, D18, D22) and at any stage, through the TSS or through an ABC enhancer; the ISL1 signal at
these sites; and the TFs among the direct targets.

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
- **Background.** The other genes tested along the D15 lineages (7.3l), expressed but not called. Genes without a GTF
  gene TSS (mitochondrial, renamed duplicates) are dropped.

## Steps

Run on Alpine from this folder with `sbatch`; outputs in `results/12_trajectory_binding/` (not in git).

| Script | What | Output |
|---|---|---|
| `scripts/12_trajectory_binding.sb` (acpu, 4 CPUs, 15 GB; `12_trajectory_binding.R`, `isl1_summits.R`) | `prep`: binding per gene and stage, Fisher test per cluster vs background; deepTools computeMatrix on the bigWigs (TSS +/- 3 kb and the heatmap sites); `plot`: signal heatmap and profiles; `mode`: binding mode per stage; `within`: each cluster vs the other nine | `genes.tsv`, `binding_by_cluster.tsv`, `tss_signal.tsv`, `target_signal.tsv`, `genes_mode.tsv`, `binding_mode.tsv`, `within_clusters.tsv`, `within_chisq.tsv`, `isl1_binding_by_cluster.pdf`, `isl1_tss_heatmap.pdf`, `isl1_tss_profile.pdf`, `isl1_binding_mode.pdf` |
| `scripts/12_target_tf_enrich.sb` (acpu, 2 CPUs, 8 GB; `12_target_tf_enrich.R`, then `12_tf_summary.R`) | TFs among the direct targets of each cluster; candidate-TF summary and network | `target_TFs.csv`, `target_TF_counts.csv`, `isl1_target_TF_summary.pdf`, `isl1_target_TF_network.pdf` |
| `scripts/12_abc_bedpe_TFs.sh` (acpu, cpu-testing) | ABC enhancer -> gene links of the 15 candidate TFs, for the genome-browser panels | `abc_bedpe_TFs/{ENP2,ENP3,early_SC_alpha,all_groups}_TF_links.bedpe.gz` |

Order: CUT&RUN steps 04, 08 and 13 and scRNAseq 7.3h / 7.3l first; then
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
- **Within the trajectory genes.** Universe = the C1-C10 genes; per stage (target = a TSS or ABC-enhancer site
  called that day) each cluster vs the other nine: 2 x 2 Fisher's exact test, two-sided, BH over 10 clusters x 3
  stages; per stage a 10 x 2 chi-square on the target fraction. `within_clusters.tsv` colours the network nodes.
- **Signal heatmap.** The direct targets of C1-C10, each at its strongest ISL1 site (peak score) of the kind that
  makes it a target: a site within +/- 1 kb of a TSS for TSS-bound genes, a site in a linked ABC element for
  enhancer-only genes; each row centred on that site's strongest MACS3 summit (max -log10 p among the libraries of
  the days the site was called on; `isl1_summits.R`); +/- 3 kb in
  50 bp bins of the per-day mean bigWigs (background-normalised CPM). TSS-bound rows first in each cluster, marked by
  a bar on the left (dark = TSS, light = enhancer only) with the counts next to it; rows sorted within each part by
  the mean signal over +/- 500 bp and the three days; colour cap = 99th percentile of the rows. Sized to sit next to
  the scRNAseq gene-pattern heatmap (panel 3.5 in tall, cluster heights in proportion to their targets, each day 0.41
  in wide). The bigWigs are copied to node-local disk before computeMatrix.
- **Candidate TFs.** TFs (Lambert 2018) among the direct targets of each cluster (`target_TFs.csv`: cluster, bound /
  TSS-bound per stage, sites). Candidates selected from this table ranked by binding (bound at D15 or at >= 2 stages
  first), then the best-lineage FDR of the 7.3l pseudobulk KO test:

  | Column | TFs |
  |---|---|
  | C1 | SIM1, PDX1, PBX3, FOXO1, TBX3 |
  | C4 | PAX6, ETV1, ARX, HHEX, CREB3L2 |
  | C7 + C8 | FEV, ASCL2 (C7), LMX1A, MNX1, HEY2 (C8) |

  ISL1 itself is left out (many of its binding sites come from the ISL1 cDNA). Network
  `isl1_target_TF_network.pdf` (194 x 72 pt): top-down tree ISL1 -> cluster -> TF, C7 and C8 as separate nodes; TF
  names Arial 8 pt at 45 degrees, node labels Arial bold 5 pt (cairo_pdf; the Arial files are in
  `~/.local/share/fonts` on Alpine). Legend: node colour = within-cluster result (red enriched at any stage, blue
  depleted, grey n.s.); TF dot filled = TSS site at any stage, open = enhancer only.
- **ABC links of the TFs.** Links whose gene is one of the 15 TFs, from each group's
  `EnhancerPredictionsFull_threshold0.02_self_promoter.bedpe.gz`; each gene's own promoter element (containing its
  TSS) dropped.
