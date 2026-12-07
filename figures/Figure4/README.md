# Figure 4: D22 and D40 EC cells (scRNA-seq)

ISL1 KO vs control enterochromaffin-like (SC-EC) cells at D22 and D40: whether KO EC cells keep their EC1 / EC2
identity, and how far D22 KO EC cells are from control EC and control beta cells. Built on the per-day objects and
labels of `scRNAseq/` (steps 7.1-7.1h). Methods and results: `scRNAseq/DECISIONS.md`, section "Figure 4".

## Contents

| Folder | What |
|---|---|
| `scRNAseq/` | 7.1m KO vs control EC similarity, 7.1o KO EC vs control EC vs control beta, and the two panel scripts |
| `../shared_plotting_scripts/` | UMAPs, cell type composition, feature and dot plots of D22 and D40 (shared with Figure 5) |

## Steps (`scRNAseq/`)

Jobs run on Alpine from `scRNAseq/` (the run directory of every scRNA-seq script; paths and environments from
`scRNAseq/study_config/config.sh`), after the per-day labels (7.1h) and the composition test (7.1l).

| Step | Script | What | Output (scratch, `out_all/day_analysis/`) |
|---|---|---|---|
| 7.1m | `7.1m_ec_similarity.sb D22 D40` (`7.1m_ec_similarity.py`, `7.1m_ec_similarity_edger.R`) | pseudobulk correlation and edgeR DE of KO vs control EC1 / EC2, kNN genotype mixing, EC dot plot data | `ec_similarity/` |
| 7.1o | `7.1o_ec_beta.sb` (`7.1o_ec_beta_model.R`, `7.1o_ec_beta_cells.py`) | D22: edgeR of control EC1, EC2, beta and KO EC1, EC2 (layer 1); per-cell beta / EC scores (layer 2) | `ec_beta_D22/` |

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/scRNAseq
sbatch ../figures/Figure4/scRNAseq/7.1m_ec_similarity.sb D22 D40
sbatch ../figures/Figure4/scRNAseq/7.1o_ec_beta.sb          # after 7.1m
```

## Panels

Panel scripts run from `scRNAseq/` on the outputs copied to `scRNAseq/reports/` and write to `scRNAseq/plot/D22D40/`
(both git-ignored).

| Panels | Script | Output (`plot/D22D40/`) |
|---|---|---|
| UMAPs by cell type, control and KO | `../shared_plotting_scripts/fig_umap_labels.R D22 D40` | `umap_{D22,D40}.pdf`, `umap_{D22,D40}_genotype.pdf`, `umap_core/` |
| Cell type composition, KO vs control | `../shared_plotting_scripts/fig_composition.R` | `composition_{D22,D40}.pdf`, `composition_log2ratio_*.pdf`, `composition_stacked.pdf` |
| Marker feature plots and dot plots | `../shared_plotting_scripts/fig_feature_dot.R <day> <genes>` (markers in `DECISIONS.md`, "Figure conventions") | `feature_{D22,D40}/`, `dotplot_{D22,D40}.pdf` |
| KO vs control EC similarity | `scRNAseq/fig_ec_similarity.R` | `ec_corr_{D22,D40}.pdf`, `ec_de_counts.pdf`, `ec_mixing.pdf`, `ec_dotplot_{D22,D40}.pdf` |
| KO EC vs control EC vs control beta (identity heatmap in the main figure; quadrant plot, scores in the supplement) | `scRNAseq/fig_ec_beta.R` | `ec_beta/` (`ec_beta_identity_heatmap`, `ec_beta_quadrant`, `ec_beta_umap_{beta,EC}_score`, `ec_beta_de_counts`, `ec_beta_scores`, `ec_beta_vs_INS`, `ec_beta_corr`) |

```
cd scRNAseq
Rscript ../figures/shared_plotting_scripts/fig_umap_labels.R D22 D40
Rscript ../figures/shared_plotting_scripts/fig_composition.R
Rscript ../figures/shared_plotting_scripts/fig_feature_dot.R D22 GCG ARX INS ...
Rscript ../figures/Figure4/scRNAseq/fig_ec_similarity.R
Rscript ../figures/Figure4/scRNAseq/fig_ec_beta.R
```
