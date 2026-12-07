# Figure 6: D15 + D22 alpha / beta competence (scRNA-seq)

D15 endocrine and D22 alpha, beta and EC lineage cells integrated: lineages from D15 progenitors to D22 alpha, beta
and EC cells, the alpha / beta bias of the progenitors in control and ISL1 KO, and the regulators of the alpha and beta
programs. Built on the per-day objects and labels of `scRNAseq/` and the D15 endocrine subclusters (7.1d). Methods and
results: `scRNAseq/DECISIONS.md`, section "Figure 6".

## Contents

| Folder | What |
|---|---|
| `scRNAseq/` | 7.2 integration, 7.4 trajectory and fates, 7.3i alpha / beta bias, 7.4j progenitor group tests, 7.4g-i KO vs control along the lineages, 7.4k competency DE, 7.4l NEBULA fate-bias test, regulator list, panel scripts |

## Steps (`scRNAseq/`)

Jobs run on Alpine from the top-level `scRNAseq/` folder (paths and environments from
`scRNAseq/study_config/config.sh`). Outputs on scratch under
`out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/`.

| Step | Script | What |
|---|---|---|
| 7.2a-d | `bash 7.2_integrate_submit.sh alpha_beta_EC` | subset (`study_config/annotation/integration_subset_alpha_beta_EC.txt`), SCT B, Harmony / RPCA / scVI, report; scVI used |
| 7.4 | `bash 7.4_submit.sh alpha_beta_EC` | prep, Slingshot on the scVI latent (`7.4a`), velocyto D22 (`figures/Figure5/scRNAseq/7.3b_velocyto.sb`), scVelo (`7.4c`), CellRank (`7.4d`) |
| 7.3i | `7.3i_alpha_bias.sb` | alpha / beta bias and progenitor groups (also the D15 panels of Figure 5) |
| 7.4j | `7.4j_progenitor_group_tests.sb` | progenitor group tests along the trunk and KO vs control |
| 7.4g-i | `7.4g_lost_in_ko.sb`, `7.4h_ko_along_lineages.sb`, `7.4i_gene_patterns.sb` | KO vs control along the D15 + D22 lineages; KO-line-wide flag |
| regulators | `python build_regulator_list.py` | `study_config/annotation/regulators.tsv` |
| 7.4k | `7.4k_competency_de.sb` | competency DE (edgeR) in ENP2 + ENP_FEV_high |
| 7.4l | `7.4l_install_nebula.sb`, `7.4l_fate_bias.sb` | NEBULA fate-bias test at the single-cell level |

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/scRNAseq
bash ../figures/Figure6/scRNAseq/7.2_integrate_submit.sh alpha_beta_EC
bash ../figures/Figure6/scRNAseq/7.4_submit.sh alpha_beta_EC
sbatch ../figures/Figure6/scRNAseq/7.3i_alpha_bias.sb
sbatch ../figures/Figure6/scRNAseq/7.4j_progenitor_group_tests.sb
sbatch ../figures/Figure6/scRNAseq/7.4g_lost_in_ko.sb
sbatch ../figures/Figure6/scRNAseq/7.4h_ko_along_lineages.sb
sbatch ../figures/Figure6/scRNAseq/7.4i_gene_patterns.sb
python ../figures/Figure6/scRNAseq/build_regulator_list.py
sbatch ../figures/Figure6/scRNAseq/7.4k_competency_de.sb
sbatch ../figures/Figure6/scRNAseq/7.4l_install_nebula.sb
sbatch ../figures/Figure6/scRNAseq/7.4l_fate_bias.sb
```

(each step after the one it depends on)

## Panels

Panel scripts run from `scRNAseq/` on the outputs copied to `scRNAseq/reports/` and write to `scRNAseq/plot/D15_D22/`
(both git-ignored).

| Panels | Script | Output (`plot/D15_D22/`) |
|---|---|---|
| scVI UMAP by label, stage, genotype | `Rscript ../figures/Figure6/scRNAseq/fig_d15_d22_umap.R` | `umap_D15_D22_scvi_{stage,genotype,D22_labels,D15_labels,all_labels}.pdf`, `umap_core/` |
| Lineage tree, fates, alpha / beta bias, progenitor groups | `Rscript ../figures/Figure6/scRNAseq/fig_d15_d22_trajectory.R` | `trajectory/` (`slingshot_umap*.pdf`, `lineage_tree.pdf`, `cellrank_fates_umap.pdf`, `alpha_bias_umap.pdf`, `alpha_bias_hist.pdf`, `progenitor_groups_*.pdf`) |
| Regulator heatmap | `Rscript ../figures/Figure6/scRNAseq/fig_d15_d22_regulator_heatmap.R` | `competency/regulator_heatmap_enp.pdf`, `competency/regulator_programs_enp.csv` |
