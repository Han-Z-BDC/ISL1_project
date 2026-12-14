# ISL1_project

Code for the ISL1 stem-cell islet differentiation study: single-cell RNA-seq of control and ISL1 KO cells and ISL1
CUT&RUN over differentiation, and a pooled CRISPR knockout screen of SC-islet cell fate, as used in Figures 1 and 4-6
and their Extended Data figures. This repository holds code, configs and small tables; sequencing data and processed
files are in GEO (GSE359115).

Two kinds of folders: one per data type, from the raw reads to the processed files deposited in GEO, and
`figures/`, one folder per figure with the analyses and panel scripts behind it (Extended Data figures with their
main figure; inside a figure, one subfolder per data source).

## Data types (raw reads -> GEO processed files)

| Folder | Assay | Built on |
|---|---|---|
| `scRNAseq/` | scRNA-seq, 10x GEM-X On-Chip Multiplexing: D15, D22 (differentiation 37) and D40 (differentiation 34), control vs ISL1 KO, 2 replicates each: md5 check of the GEO FASTQs, Cell Ranger, per-sample QC, per-day clustering and cell labels | `single-cell-pipeline` (vendored in `scRNAseq/pipeline/`) |
| `CUTnRUN/` | ISL1 CUT&RUN, control line, D15 / D18 / D22, 3 libraries per day: alignment, peaks, consensus peaks, tracks | `cutnrun-pipeline` (vendored in `CUTnRUN/pipeline/`) |
| `CRISPR_screen/` | Pooled CRISPR KO screen (Brunello), FACS-sorted SC-alpha / SC-beta / SC-EC / SC-delta vs unsorted: UMI-deduplicated sgRNA counts | |

## Figures (`figures/`)

| Folder | What |
|---|---|
| `figures/Figure1/` | CRISPR screen statistics (MAGeCK RRA and MLE) and the Figure 1 / Extended Data Figure 1 panels |
| `figures/Figure4/scRNAseq/` | D22 + D40 EC cells: KO vs control EC similarity, KO EC vs control EC vs control beta |
| `figures/Figure5/scRNAseq/` | D15 trajectory: Slingshot, velocity, CellRank, KO vs control along the lineages, tradeSeq, gene pattern clusters |
| `figures/Figure5/CUTnRUN/` | ISL1 CUT&RUN analyses: IGV session, HOMER peak annotation, peak classes, ISL1 target genes (TSS and ABC links) |
| `figures/Figure5/integration/` | ISL1 binding of the D15 trajectory gene clusters, binding mode, candidate TFs |
| `figures/Figure6/scRNAseq/` | D15 + D22 integration, trajectories, alpha / beta bias, competency DE, regulator heatmap |
| `figures/shared_plotting_scripts/` | scRNA-seq UMAPs, composition, feature and dot plots used by Figures 4 and 5 |

Each data-type folder and each figure has its own README with its steps and outputs. The scRNA-seq scripts in
`figures/` run from `scRNAseq/` (they read its `study_config/` and `reports/` and write its `plot/`).

## Running the code

The analyses were run on the University of Colorado Alpine cluster (Slurm). Every path (raw data, reference genome,
output folders, software environments) is set in one config file per folder, and the job scripts read it:

| Config | Used by |
|---|---|
| `scRNAseq/study_config/config.sh` | `scRNAseq/` and the scRNA-seq scripts in `figures/` |
| `CUTnRUN/study_config/config.sh` | `CUTnRUN/` and `figures/Figure5/CUTnRUN/` |
| `CRISPR_screen/study_config/config.sh` | `CRISPR_screen/` and `figures/Figure1/` |
| `figures/Figure5/integration/config.sh` | `figures/Figure5/integration/` |

To run elsewhere, edit these configs, and the `source .../config.sh` line and `#SBATCH` header (account, partition,
log path) at the top of each `.sb` job script. The cluster paths in the configs and job scripts (`/pl/active/...`,
`/scratch/alpine/...`, `/projects/...`) are those of the original runs. Raw reads and the processed files that the
analyses start from (Cell Ranger outputs, CUT&RUN consensus peaks and tracks, sgRNA counts) can be downloaded from
GEO (GSE359115); scRNA-seq starts from the GEO FASTQs (checked against `scRNAseq/study_config/fastq_md5.txt`).
Third-party gene lists used by the scRNA-seq analyses are not stored here; they are fetched by
`scRNAseq/study_config/annotation/download_lists.sh`. Software versions are given in the Methods of the paper and in the folder READMEs.

## License

MIT (see `LICENSE`).
