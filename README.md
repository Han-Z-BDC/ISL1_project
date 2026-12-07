# ISL1_project

Code for the ISL1 stem-cell islet differentiation study: single-cell RNA-seq of control and ISL1 KO cells and ISL1
CUT&RUN over differentiation, and a pooled CRISPR knockout screen of SC-islet cell fate, as used in Figures 1 and 4-6
and their supplements. Data and large outputs stay on Alpine
storage (scratch / `/pl/active`); this repo holds code, configs and small tables.

| Folder | Assay | Built on | Figures |
|---|---|---|---|
| `scRNAseq/` | scRNA-seq, 10x GEM-X On-Chip Multiplexing: D15, D22 (differentiation 37) and D40 (differentiation 34), control vs ISL1 KO, 2 replicates each | `single-cell-pipeline` (vendored in `scRNAseq/pipeline/`) | 4 (D22 + D40), 5 (D15), 6 (D15 + D22) |
| `CUTnRUN/` | ISL1 CUT&RUN, control line, D15 / D18 / D22, 3 libraries per day: peaks, consensus peaks, tracks (raw reads -> GEO processed files) | `cutnrun-pipeline` (vendored in `CUTnRUN/pipeline/`) | 5 |
| `figures/Figure5/CUTnRUN/` | ISL1 CUT&RUN analyses for Figure 5: IGV session, HOMER peak annotation, peak classes, ISL1 target genes (TSS and ABC links) | | 5 |
| `CRISPR_screen/` | Pooled CRISPR KO screen (Brunello), FACS-sorted SC-alpha / SC-beta / SC-EC / SC-delta vs unsorted: UMI-deduplicated sgRNA counts (raw reads -> GEO count tables) | | 1 |
| `figures/Figure1/` | CRISPR screen statistics (MAGeCK RRA and MLE) and the Figure 1 / Extended Data Figure 1 panels | | 1 |
| `figures/Figure5/integration/` | ISL1 binding of the D15 scRNA-seq trajectory gene clusters, candidate TFs | | 5 |

Each folder has its own README with its design, steps and outputs; `scRNAseq/DECISIONS.md` records the scRNA-seq
decisions and results.

## Working in this repo

Scripts are edited in the Alpine copy (`/pl/active/ZhuLab_BDC/GitHub/ISL1_project`), committed and pushed to
`Han-Z-BDC/ISL1_project` (private). All jobs run from this repo on Alpine with `sbatch`; every config points at its
folder here. Scratch outputs keep their original folder names (e.g. `/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/`).
