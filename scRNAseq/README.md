# ISL1 scRNA-seq (10x OCM)

Single-cell RNA-seq for the ISL1 stem-cell islet differentiation project, run on the 10x GEM-X **On-Chip
Multiplexing (OCM)** platform: 4 samples per chip channel, each tagged with an OCM barcode (OB1-OB4) and demultiplexed
by Cell Ranger. Figures 4 (D22 + D40), 5 (D15, with ISL1 CUT&RUN) and 6 (D15 + D22 competence) and their supplements
come from this folder. Decisions, methods and results: `DECISIONS.md`.

## Data

Admera Health projects 260924-0015 (delivery 7535-0002) and 261016-0008 (7535-0003, second sequencing batch); raw
data in `/pl/active/ZhuLab_BDC/raw_data/ISL1_scRNAseq/` (only the `*_scRNA_*` files are used here).

| Channel | Differentiation | OCM samples |
|---|---|---|
| `HZ_Diff37_D15_scRNA` | 37 | Diff37_D15 ctr_1, KO_1, ctr_2, KO_2 |
| `HZ_Diff37_D22_scRNA` | 37 | Diff37_D22 ctr_1, KO_1, ctr_2, KO_2 |
| `HZ_Diff34_D40_scRNA` | 34 | OB1 Diff34_D40_ctr_1, OB2 KO_1, OB3 ctr_2, OB4 KO_2 (order confirmed from the data: OB2 / OB4 show the ISL1 KO signature) |

Sample names and order: `study_config/samples.tsv`, `study_config/rename_manifest.csv`.

## Setup

- `study_config/config.sh`: all paths (raw data, reference, Cell Ranger, output folders, conda environments).
- `configs/<channel>.multi.csv`: one `cellranger multi` config per OCM channel (`[samples]` maps OCM barcodes to
  sample names); `HZ_Diff34_D40_scRNA_combined.multi.csv` combines both D40 sequencing runs.
- Reference `refdata-cellranger-arc-GRCh38-2020-A-2.0.0` (as the diff-multiome data, so genes match); Cell Ranger
  9.0.1 (OCM needs >= 9.0).
- `pipeline/`: the lab `single-cell-pipeline`, vendored (steps 1.0-1.3 are used).
- `study_config/annotation/`: cluster annotation rules (`{D15,D22,D40}_annotation.tsv`, `D15_endocrine_r0.6.tsv`,
  `D15_endocrine_excluded_cells.txt`), the D15 + D22 integration subset, label colours, the TF / regulator lists.

## Analysis layout

Every job runs from `scRNAseq/` on Alpine (`sbatch analysis/<folder>/<script>.sb`); the figure scripts (`fig_*.R`)
run on the Mac (or Alpine) on outputs copied to `reports/` (git-ignored) and write to `plot/` (git-ignored).
Script names keep their step numbers.

| Folder | Steps | Used for |
|---|---|---|
| `analysis/00_cellranger/` | 00a Admera download, 00 md5 check, 01 `cellranger multi`, 02 copy to PetaLibrary | all |
| `pipeline/scripts/` | 1.0 nuclear fraction, 1.1 QC, 1.2 SoupX, 1.3 scDblFinder | all |
| `analysis/01_preprocessing/` | 1.4 cell accounting; 7.1 per-day merge; 7.1c SCT B; 7.1b clustering; 7.1g cluster splits; 7.1h labels; 7.1d D15 endocrine subclustering; 7.1l composition tests; `fig_export_genes.py` | all |
| `../figures/shared_plotting_scripts/` | `fig_umap_labels.R`, `fig_composition.R`, `fig_feature_dot.R` | UMAPs, composition lollipops, feature and dot plots of Figures 4-6 |
| `../figures/Figure4/scRNAseq/` | 7.1m KO vs control EC similarity; 7.1o KO EC vs control EC vs control beta; `fig_ec_similarity.R`, `fig_ec_beta.R` | Figure 4 |
| `../figures/Figure5/scRNAseq/` | 7.3a Slingshot; 7.3b velocyto; 7.3c scVelo; 7.3d CellRank; 7.3f / 7.3g KO vs control along the lineages; 7.3j driver table; 7.3l replicate pseudobulk; 7.3m tradeSeq; 7.3h gene patterns; `fig_d15_trajectory.R`, `fig_d15_gene_patterns.R`, `fig_d15_gene_curves.R` | Figure 5 (with `figures/Figure5/integration/` step 12 and `figures/Figure5/CUTnRUN/`) |
| `../figures/Figure6/scRNAseq/` | 7.2a-d integration; 7.4 Slingshot / scVelo / CellRank; 7.3i alpha / beta bias; 7.4j group tests; 7.4g-i KO vs control along the lineages; 7.4k competency DE; 7.4l NEBULA fate-bias test; regulator list; `fig_d15_d22_umap.R`, `fig_d15_d22_trajectory.R`, `fig_d15_d22_regulator_heatmap.R` | Figure 6 |

## Run order

1. Cell Ranger: `sbatch analysis/00_cellranger/01_cellranger_multi.sb` (outputs on scratch,
   `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/cellranger/<channel>/outs/per_sample_outs/<sample>/`).
2. Per-sample QC: the vendored pipeline 1.0-1.3 (see `pipeline/README.md`); `analysis/01_preprocessing/1.4_qc_cell_accounting.sb`.
3. Per day (D15, D22, D40): `7.1_day_merged.sb <day>` -> `7.1c_day_sct.sb` (SCT B) -> `7.1c_day_sct_compare.sb`
   (UMAPs) -> `7.1b_day_cluster.sb <day>` -> `7.1g_split_cluster.sb` (the splits named in the annotation files) ->
   `7.1h_day_labels.sb <day>`; D15 endocrine: `7.1d_subcluster.sb`; then `7.1l_composition_test.sb D15 D22 D40
   D15_endocrine` and `fig_export_genes.py <day> <genes>`.
4. Figure 4: `sbatch ../figures/Figure4/scRNAseq/7.1m_ec_similarity.sb D22 D40` -> `7.1o_ec_beta.sb`.
5. Figure 5 (environments: `7.3_install_trajectory_r.sb`, `7.3_install_cellrank.sb`): `7.3a_slingshot.sb` ->
   `7.3b_velocyto.sb D15` -> `7.3c_scvelo.sb` -> `7.3d_cellrank.sb` -> `7.3f_lost_in_ko.sb` ->
   `7.3g_ko_along_lineages.sb` -> `7.3h_gene_patterns.sb 10` -> `python 7.3j_driver_table.py` ->
   `7.3l_pseudobulk.sb` -> `bash ../figures/Figure5/scRNAseq/7.3m_tradeseq_submit.sh` (tradeSeq, then the 7.3h re-clustering of
   the pseudobulk genes, `GENESET=pseudobulk`); then `figures/Figure5/integration/` step 12.
6. Figure 6: `bash ../figures/Figure6/scRNAseq/7.2_integrate_submit.sh alpha_beta_EC` -> `bash
   ../figures/Figure6/scRNAseq/7.4_submit.sh alpha_beta_EC` (7.4 prep, Slingshot; velocyto D22, scVelo, CellRank) ->
   `7.3i_alpha_bias.sb` -> `7.4j_progenitor_group_tests.sb`; `7.4g_lost_in_ko.sb` -> `7.4h_ko_along_lineages.sb` ->
   `7.4i_gene_patterns.sb`; `python build_regulator_list.py`; `7.4k_competency_de.sb`; `7.4l_install_nebula.sb`,
   `7.4l_fate_bias.sb`. 7.3i also feeds the D15 alpha-bias panels of `fig_d15_trajectory.R`.
7. Figures: the `fig_*.R` scripts (usage line in each header).

Job names start with `isl1_` (D15 + D22 jobs `isl1_int_`). Outputs: `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/`
(`day_analysis/<day>/`, `day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/`).
