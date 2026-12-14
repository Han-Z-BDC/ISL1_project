# ISL1 scRNA-seq (10x OCM)

Single-cell RNA-seq for the ISL1 stem-cell islet differentiation project, run on the 10x GEM-X **On-Chip
Multiplexing (OCM)** platform: 4 samples per chip channel, each tagged with an OCM barcode (OB1-OB4) and demultiplexed
by Cell Ranger. This folder goes from the raw reads to the per-day cell labels (and the GEO
processed files); the analyses and panels of Figures 4 (D22 + D40), 5 (D15) and 6 (D15 + D22) are in
`figures/Figure4/scRNAseq/`, `figures/Figure5/scRNAseq/`, `figures/Figure6/scRNAseq/` and
`figures/shared_plotting_scripts/`; they run from this folder. Decisions, methods and results: `DECISIONS.md`.

## Data

Raw reads: the 14 FASTQs (R1, R2) of the scRNA-seq submission in GEO GSE359115, under the names Cell Ranger uses.
Download them into one folder, `FASTQ_DIR` in `study_config/config.sh`; step 00 checks them against
`study_config/fastq_md5.txt`.

| Channel | Differentiation | OCM samples |
|---|---|---|
| `HZ_Diff37_D15_scRNA` | 37 | Diff37_D15 ctr_1, KO_1, ctr_2, KO_2 |
| `HZ_Diff37_D22_scRNA` | 37 | Diff37_D22 ctr_1, KO_1, ctr_2, KO_2 |
| `HZ_Diff34_D40_scRNA` | 34 | OB1 Diff34_D40_ctr_1, OB2 KO_1, OB3 ctr_2, OB4 KO_2 (order confirmed from the data: OB2 / OB4 show the ISL1 KO signature) |

Sample names and order: `study_config/samples.tsv`, `study_config/rename_manifest.csv`.

## Setup

- `study_config/config.sh`: all paths (raw data, reference, Cell Ranger, output folders, conda environments).
- `configs/<channel>.multi.csv`: one `cellranger multi` config per OCM channel (`[samples]` maps OCM barcodes to
  sample names; FASTQ folder and reference filled in from `config.sh`); `HZ_Diff34_D40_scRNA_combined` = the D40
  library over both of its sequencing runs.
- Reference `refdata-cellranger-arc-GRCh38-2020-A-2.0.0` (as the diff-multiome data, so genes match); Cell Ranger
  9.0.1 (OCM needs >= 9.0).
- `pipeline/`: the lab `single-cell-pipeline`, vendored (steps 1.0-1.3 are used).
- `study_config/annotation/`: cluster annotation rules (`{D15,D22,D40}_annotation.tsv`, `D15_endocrine_r0.6.tsv`,
  `D15_endocrine_excluded_cells.txt`), the D15 + D22 integration subset, label colours. Third-party gene lists (human
  TFs, EpiFactors, AnimalTFDB 4 cofactors): `bash study_config/annotation/download_lists.sh` (AnimalTFDB by hand, see
  the script), then `python ../figures/Figure6/scRNAseq/build_regulator_list.py` for `regulators.tsv`.

## Analysis layout

Every job runs from `scRNAseq/` on Alpine (`sbatch analysis/<folder>/<script>.sb`, and `sbatch
../figures/<Figure>/scRNAseq/<script>.sb` for the figure steps); the panel scripts (`fig_*.R`) run on outputs
copied to `reports/` (git-ignored) and write to `plot/` (git-ignored).
Script names keep their step numbers.

| Folder | Steps | Used for |
|---|---|---|
| `analysis/00_cellranger/` | 00 FASTQ md5 check, 01 `cellranger multi` | all |
| `pipeline/scripts/` | 1.0 nuclear fraction, 1.1 QC, 1.2 SoupX, 1.3 scDblFinder | all |
| `analysis/01_preprocessing/` | 1.4 cell accounting; 7.1 per-day merge; 7.1c SCT B and UMAP; 7.1b clustering; 7.1g cluster splits; 7.1h labels; 7.1d D15 endocrine subclustering; 7.1l composition tests; `fig_export_genes.py` | all |
| `analysis/02_geo/` | 02 GEO processed files in `GEO_DIR` (`study_config/config.sh`): per-sample filtered MEX and raw h5 of Cell Ranger, per-day cell labels (7.1h); md5 sums in `GEO_MD5` | GEO |

## Run order

1. FASTQs and Cell Ranger: `sbatch analysis/00_cellranger/00_md5_check.sb`, then `sbatch analysis/00_cellranger/01_cellranger_multi.sb` (outputs on scratch,
   `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/cellranger/<channel>/outs/per_sample_outs/<sample>/`).
2. Per-sample QC: the vendored pipeline 1.0-1.3 (see `pipeline/README.md`); `analysis/01_preprocessing/1.4_qc_cell_accounting.sb`.
3. Per day (D15, D22, D40): `7.1_day_merged.sb <day>` -> `7.1c_day_sct.sb` (SCT B) -> `7.1c_day_umap.sb`
   (UMAP) -> `7.1b_day_cluster.sb <day>` -> `7.1g_split_cluster.sb` (the splits named in the annotation files) ->
   `7.1h_day_labels.sb <day>`; D15 endocrine: `7.1d_subcluster.sb`; then `7.1l_composition_test.sb D15 D22 D40
   D15_endocrine` and `fig_export_genes.py <day> <genes>`.
4. GEO processed files: `sbatch analysis/02_geo/02_geo_processed.sb` (after 7.1h).
5. Figures: the steps and panel scripts of each figure, run from this folder: `figures/Figure4/README.md`,
   `figures/Figure5/README.md`, `figures/Figure6/README.md`, `figures/shared_plotting_scripts/README.md`.

Reproducibility: the signs of the SCT B principal components (7.1c) vary between runs, and the neighbour graph and
UMAP built on them can differ between CPU types (AVX-512 vs AVX2), so a rerun can give a differently arranged UMAP
and slightly different clusters. The published cell labels are in the GEO files `{D15,D22,D40}_cell_labels.csv`.

Job names start with `isl1_` (D15 + D22 jobs `isl1_int_`). Outputs: `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/`
(`day_analysis/<day>/`, `day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/`).
