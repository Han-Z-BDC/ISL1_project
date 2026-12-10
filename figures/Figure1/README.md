# Figure 1 and Extended Data Figure 1: pooled CRISPR screen

MAGeCK RRA and MLE on the sgRNA counts of `CRISPR_screen/` and the panel scripts. Paths and environments come from
`CRISPR_screen/study_config/config.sh`.

## Steps (`scripts/`, run from `figures/Figure1/` on Alpine, after `CRISPR_screen/scripts/02_mageck_count.sb`)

| Step | Script | What it does |
|---|---|---|
| 01 | `01_mageck_rra.sb` | MAGeCK RRA (`mageck test`, control-normalised) for 13 population pairs on the population counts; copies the 10 comparisons the figures use into `data/rra_results/` |
| 02 | `02_mageck_mle.sb` | MAGeCK count of the 8 batch-2 libraries per replicate; MAGeCK MLE (baseline = unsorted; one beta each for SC-alpha, SC-beta, SC-EC; 100 permutations); copies the gene summary into `data/mle_results/`. The design matrix lists the unsorted libraries first: MAGeCK MLE betas depend on the row order, and this order gives `data/mle_results/` (betas, z and Wald statistics reproduce exactly; permutation p-values and FDRs vary from run to run) |

## Tables (`data/`)

- `countsummary.txt`, `normalized_counts.txt`: MAGeCK count summary and control-normalised sgRNA counts
  (from `CRISPR_screen/scripts/02_mageck_count.sb`)
- `rra_results/*.gene_summary.txt`: the 10 RRA comparisons the figures use (step 01)
- `mle_results/mle_gene_summary.txt`: MLE beta scores (step 02)

## Panels (`analysis/`)

Run from `figures/Figure1/`; outputs go to `plot/` (git-ignored). R: the single.cell env Rscript with UpSetR, ggsignif
and openxlsx from `${FIG_RLIB}` (`CRISPR_screen/study_config/config.sh`):
`R_LIBS=<FIG_RLIB> <FIG_RSCRIPT> analysis/fig1_screen.R` (same for `ext_fig1_screen.R`).

| Script | Panels |
|---|---|
| `fig1_screen.R` | 1b UpSet of the lineage-specifying gene sets; 1c RRA candidates clustered by scaled MLE beta; sgRNA count panels ARX, PRKAR1A, PAX4, MAFA, PDX1, ISL1, INSM1, RFX3 |
| `ext_fig1_screen.R` | ED 1b Gini index; ED 1c missed sgRNAs; ED 1d-g RRA rank views of SC-delta vs unsorted, SC-alpha, SC-beta, SC-EC; ED 1h sgRNA count panels MAFB, FOXA2, PLCE1, ALKBH5, SFMBT2 |

`screen_helpers.R` holds the shared functions (RRA hit calls, sgRNA count panels).

## Methods and results

- **Lineage-specifying genes (Fig. 1b).** For each RRA comparison A_vs_B, genes depleted from A (neg FDR < cut-off,
  neg LFC < 0) specify A and genes enriched in B (pos FDR < cut-off, pos LFC > 0) specify B; a gene specifying
  "unsorted" is called lineage-inhibitory. FDR cut-off 0.05 for comparisons against unsorted, 0.01 between sorted
  populations; 10 comparisons: each sorted population vs unsorted (4), SC-beta vs SC-alpha, SC-beta vs SC-EC,
  SC-alpha vs SC-EC, and SC-alpha / SC-beta / SC-EC vs SC-delta. Genes per set: SC-alpha 77, SC-beta 34, SC-EC 741, SC-delta 272,
  lineage-inhibitory 46.
- **MLE clustering (Fig. 1c).** RRA candidates from the 6 comparisons without SC-delta; MLE betas of SC-alpha,
  SC-beta, SC-EC scaled per gene, clustered on 1 - Pearson correlation (Ward.D2), cut into 6 clusters
  (841 genes: 47, 33, 10, 172, 378, 201 from top to bottom).
- **Rank views (ED 1d-g).** Signed RRA score = log10(neg score) or -log10(pos score), whichever is larger in
  magnitude; SC-delta vs SC-alpha / SC-beta / SC-EC are the sign-flipped X_vs_Delta tables.
- **sgRNA count panels.** Control-normalised counts of each sgRNA per population; stars = the gene's RRA FDR
  (smaller of neg / pos) for each population pair: * < 0.05, ** < 0.01, *** < 0.001, **** < 0.0001.
- **Count QC (ED 1b, c).** Bars are per library and overlap within a population, so each bar shows the
  population's highest value. SC-delta libraries have Gini 0.53-0.73 and 14,226-41,765 missed sgRNAs (of 77,441),
  the other populations Gini 0.12-0.20 and 1,090-4,431 missed.
