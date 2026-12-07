# ISL1_project

Code for the ISL1 stem-cell islet differentiation study: single-cell RNA-seq of control and ISL1 KO cells and ISL1
CUT&RUN over differentiation, and a pooled CRISPR knockout screen of SC-islet cell fate, as used in Figures 1 and 4-6
and their supplements. Data and large outputs stay on Alpine
storage (scratch / `/pl/active`); this repo holds code, configs and small tables.

Two kinds of folders: one per data type, from the raw reads to the processed files deposited in GEO, and
`figures/`, one folder per figure with the analyses and panel scripts behind it (Extended Data figures with their
main figure; inside a figure, one subfolder per data source).

## Data types (raw reads -> GEO processed files)

| Folder | Assay | Built on |
|---|---|---|
| `scRNAseq/` | scRNA-seq, 10x GEM-X On-Chip Multiplexing: D15, D22 (differentiation 37) and D40 (differentiation 34), control vs ISL1 KO, 2 replicates each: Cell Ranger, per-sample QC, per-day clustering and cell labels | `single-cell-pipeline` (vendored in `scRNAseq/pipeline/`) |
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

Each data-type folder and each figure has its own README with its steps and outputs; `scRNAseq/DECISIONS.md`
records the scRNA-seq decisions and results. The scRNA-seq scripts in `figures/` run from `scRNAseq/` (they read
its `study_config/` and `reports/` and write its `plot/`).

## Working in this repo

Scripts are edited in the Alpine copy (`/pl/active/ZhuLab_BDC/GitHub/ISL1_project`), committed and pushed to
`Han-Z-BDC/ISL1_project` (private). All jobs run from this repo on Alpine with `sbatch`; every config points at its
folder here. Scratch outputs keep their original folder names (e.g. `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/`).
