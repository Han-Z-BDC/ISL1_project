# Shared scRNA-seq plotting scripts

Panels drawn the same way for any day, used by Figures 4 and 5. They plot the per-day outputs of `scRNAseq/`
(labels 7.1h, SCT B UMAPs 7.1c, composition test 7.1l, genes exported with
`scRNAseq/analysis/01_preprocessing/fig_export_genes.py`). Run from `scRNAseq/` on the outputs copied to
`scRNAseq/reports/`; output under `scRNAseq/plot/` (both git-ignored). Colours: `scRNAseq/study_config/annotation/
label_colours.tsv`; dot-plot markers per day: header of `fig_feature_dot.R`.

| Script | Panels | Figure 4 (D22, D40) | Figure 5 (D15 endocrine) |
|---|---|---|---|
| `fig_umap_labels.R` | UMAPs by final label, all cells and control / KO side by side; PNG cores | `fig_umap_labels.R D22 D40` | `PLOT_DIR=plot/D15 fig_umap_labels.R D15_endocrine` |
| `fig_composition.R` | label proportions KO vs control (propeller FDR), log2 KO / control, stacked bars | `fig_composition.R` | `DAYS=D15_endocrine PLOT_DIR=plot/D15 fig_composition.R` |
| `fig_feature_dot.R` | marker feature plots (control / KO) and dot plots | `fig_feature_dot.R D22 <genes>`, `... D40 <genes>` | `PLOT_DIR=plot/D15 fig_feature_dot.R D15_endocrine <genes>` |

Each line is run as `Rscript ../figures/shared_plotting_scripts/<script> ...` from `scRNAseq/`.
