# Figure 5: D15 trajectory and ISL1 binding

Where ISL1 KO cells stop on the way to alpha and beta at D15, which genes change along the lineages, and which of
them ISL1 binds. Three sources, one subfolder each:

| Folder | What | Details |
|---|---|---|
| `scRNAseq/` | D15 endocrine trajectory: Slingshot, velocity, CellRank, KO vs control along the lineages, tradeSeq, gene pattern clusters, panel scripts | `scRNAseq/DECISIONS.md`, section "Figure 5" |
| `CUTnRUN/` | ISL1 CUT&RUN analyses: IGV session for the browser panels, HOMER peak annotation, peak classes, ISL1 target genes (TSS and ABC links) | `CUTnRUN/README.md` |
| `integration/` | ISL1 binding of the D15 trajectory gene clusters, binding mode, candidate TFs, ABC links of the TFs | `integration/README.md` |
| `../shared_plotting_scripts/` | UMAPs, composition, feature and dot plots of the D15 endocrine cells (shared with Figure 4) | |

## Run order

1. `scRNAseq/`, after the scRNA-seq per-day steps (7.1-7.1h, 7.1d D15 endocrine subclusters, 7.1l): the steps below.
2. `CUTnRUN/`, after the CUT&RUN processing in the top-level `CUTnRUN/` folder (steps 01-08c): 08d, 10a, 10c, 13, 14.
3. `integration/` step 12, after 1 and 2.

## Steps (`scRNAseq/`)

Jobs run on Alpine from the top-level `scRNAseq/` folder (the run directory of every scRNA-seq script; paths and
environments from `scRNAseq/study_config/config.sh`). Outputs on scratch under
`out_all/day_analysis/D15/trajectory/`.

| Step | Script | What |
|---|---|---|
| env | `7.3_install_trajectory_r.sb`, `7.3_install_cellrank.sb` | R trajectory packages; CellRank environment (`CELLRANK_ENV`) |
| 7.3a | `7.3a_slingshot.sb` | Slingshot on the D15 endocrine cells (SCT B PCs 1-30, start ENP1, fixed ends), one trajectory for control and KO |
| 7.3b | `7.3b_velocyto.sb D15` | velocyto per sample |
| 7.3c | `7.3c_scvelo.sb` | scVelo dynamical model |
| 7.3d | `7.3d_cellrank.sb` | CellRank 2 fates and drivers (all cells, control only, KO only) |
| 7.3f | `7.3f_lost_in_ko.sb` | KO vs control at the KO stop |
| 7.3g | `7.3g_ko_along_lineages.sb` | KO vs control in 8 windows per lineage; KO-line-wide genes |
| 7.3h | `7.3h_gene_patterns.sb 10` | k-means gene pattern clusters (rerun with `GENESET=pseudobulk` after 7.3m) |
| 7.3j | `python 7.3j_driver_table.py` | driver table from the control-only CellRank runs |
| 7.3l | `7.3l_pseudobulk.sb` | replicate pseudobulk KO vs control, all genes (edgeR) |
| 7.3m | `bash 7.3m_tradeseq_submit.sh` | full tradeSeq (prep, fit array, combine), then 7.3h on the 3,118 trajectory genes |

7.3i (alpha / beta bias, in `figures/Figure6/scRNAseq/`) also feeds the D15 alpha-bias panels.

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/scRNAseq
sbatch ../figures/Figure5/scRNAseq/7.3a_slingshot.sb
sbatch ../figures/Figure5/scRNAseq/7.3b_velocyto.sb D15
sbatch ../figures/Figure5/scRNAseq/7.3c_scvelo.sb
sbatch ../figures/Figure5/scRNAseq/7.3d_cellrank.sb
sbatch ../figures/Figure5/scRNAseq/7.3f_lost_in_ko.sb
sbatch ../figures/Figure5/scRNAseq/7.3g_ko_along_lineages.sb
sbatch ../figures/Figure5/scRNAseq/7.3h_gene_patterns.sb 10
python ../figures/Figure5/scRNAseq/7.3j_driver_table.py
sbatch ../figures/Figure5/scRNAseq/7.3l_pseudobulk.sb
bash ../figures/Figure5/scRNAseq/7.3m_tradeseq_submit.sh
```

(each step after the previous one finishes)

## Panels

scRNA-seq panel scripts run from `scRNAseq/` on the outputs copied to `scRNAseq/reports/` and write to
`scRNAseq/plot/D15/` (both git-ignored). Every pseudotime is Slingshot's (PCs 1-30).

| Panels | Script | Output (`plot/D15/`) |
|---|---|---|
| D15 UMAPs (all cells; endocrine cells by subcluster), control and KO | `PLOT_DIR=plot/D15 Rscript ../figures/shared_plotting_scripts/fig_umap_labels.R D15 D15_endocrine` | `umap_D15.pdf`, `umap_D15_genotype.pdf`, `umap_D15_endocrine.pdf`, `umap_D15_endocrine_genotype.pdf`, `umap_core/` |
| D15 composition | `DAYS=D15_endocrine PLOT_DIR=plot/D15 Rscript ../figures/shared_plotting_scripts/fig_composition.R` | `composition_D15_endocrine.pdf`, `composition_log2ratio_D15_endocrine.pdf`, `composition_stacked_D15_endocrine.pdf` |
| Feature plots and dot plot | `PLOT_DIR=plot/D15 Rscript ../figures/shared_plotting_scripts/fig_feature_dot.R D15_endocrine <genes>` | `feature_D15_endocrine/`, `dotplot_D15_endocrine.pdf` |
| Slingshot trajectory, lineage tree, KO stop, CellRank fates, alpha bias | `Rscript ../figures/Figure5/scRNAseq/fig_d15_trajectory.R` | `trajectory/` (`slingshot_umap*.pdf`, `lineage_tree.pdf`, `ko_stop_density.pdf`, `ko_stop_celltypes.pdf`, `cellrank_fates_umap.pdf`, `cellrank_fate_heatmap.pdf`, `cellrank_end_states.pdf`, `alpha_bias_umap.pdf`, `alpha_bias_hist.pdf`, `png/`) |
| Gene pattern clusters C1-C10 | `Rscript ../figures/Figure5/scRNAseq/fig_d15_gene_patterns.R` | `trajectory/gene_patterns_heatmap.pdf`, `trajectory/gene_patterns_curves.pdf` |
| Single genes along the lineages | `Rscript ../figures/Figure5/scRNAseq/fig_d15_gene_curves.R <genes>` (genes exported first with `scRNAseq/analysis/01_preprocessing/fig_export_genes.py D15`) | `trajectory/genes/{gene}_curve.pdf` |
| ISL1 binding of the clusters, binding mode, candidate TFs, signal heatmap | `integration/` step 12 | see `integration/README.md` |
| Genome-browser tracks | IGV session of `CUTnRUN/` step 08d, ABC links of `integration/` (`12_abc_bedpe_TFs.sh`) | `CUTnRUN/results/tracks/igv_session.xml` (top-level `CUTnRUN/`) |
| CUT&RUN peak classes | `CUTnRUN/` step 14 | `peak_annotation/peak_annotation.pdf` (CUT&RUN scratch results) |
