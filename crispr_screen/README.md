# Pooled CRISPR screen of SC-islet cell fate

Genome-wide knockout screen in hESCs (Brunello library, 4 sgRNAs per gene plus non-targeting controls), differentiated
to SC-islets and sorted by FACS into SC-alpha (GCG+ NKX6-1-), SC-beta (NKX6-1+ C-peptide+ SLC18A1-), SC-EC
(SLC18A1+) and SC-delta populations, plus unsorted cells. sgRNA reads carry a 5-nt UMI on each side of the
protospacer, so reads are deduplicated per sgRNA and UMI before counting. Figure 1 and Extended Data Figure 1 come
from this folder.

## Data

| Population | Libraries | Raw R1 reads |
|---|---|---|
| Unsorted, SC-alpha, SC-beta, SC-EC | 2 screens each (`Screen_1_*`, `Screen_2_*`; batch 2) | `/pl/active/ZhuLab_BDC/raw_data/new_CRISPR_screen_cut_N_run/new_crispr_screen_xiuqing/` |
| SC-delta | 7 sorts from 3 screens (`Screen_1_Delta_rep1`-`rep3` day 3, `Screen_2_Delta_rep1`-`rep2` day 5, `Screen_3_Delta_rep1`-`rep2` day 7; DMSO arm; batch 1) | `/pl/active/ZhuLab_BDC/raw_data/hESC_CRISPR_screen/` |

One row per library in `study_config/samples.tsv` (sample, population label, replicate, batch, R1 file,
collection day of the SC-delta sorts); sample names are the GEO sample names. All paths, reference files and
environments in `study_config/config.sh`. Reference: Broad GPP Brunello library (corrected),
`/pl/active/ZhuLab_BDC/genome/brunello_ref/`.

## Steps (`scripts/`, run from `crispr_screen/` on Alpine)

| Step | Script | What it does |
|---|---|---|
| 00 | `00_fastqc.sb` | FastQC on every raw R1 file, MultiQC summary |
| 01 | `01_trim_umi_align_dedup.sb` (array, one task per library) | cutadapt (Illumina adapter) -> `umi_extract.py` (5-nt UMI upstream of the U6 flank and downstream of the scaffold start, each motif with <= 1 mismatch; reads without both UMIs dropped) -> cutadapt (U6 flank, scaffold start) -> bowtie2 to the library (`--norc`) -> `umi_tools dedup` |
| 02 | `02_mageck_count_rra.sb` | MAGeCK count of the 15 BAMs grouped by population (normalised to non-targeting controls); MAGeCK RRA for 13 population pairs |
| 03 | `03_mageck_count_mle.sb` | MAGeCK count of the 8 batch-2 libraries per replicate; MAGeCK MLE (baseline = unsorted; one beta each for SC-alpha, SC-beta, SC-EC; 100 permutations) |

Run order: `sbatch scripts/00_fastqc.sb`; `sbatch scripts/01_trim_umi_align_dedup.sb`; then 02 and 03 (after 01).
Work outputs: `/scratch/alpine/hzhu10@xsede.org/ISL1_crispr_screen/` (`fastqc/`, `reads/<sample>/`, `dedup/`,
`mageck/`). Steps 02 and 03 copy the tables the figures read into `data/`:

- `countsummary.txt`, `normalized_counts.txt`: MAGeCK count summary and control-normalised sgRNA counts (step 02)
- `rra_results/*.gene_summary.txt`: the 10 RRA comparisons the figures use (step 02)
- `mle_results/mle_gene_summary.txt`: MLE beta scores (step 03)

## Figures (`analysis/`)

Run from `crispr_screen/`; outputs go to `plot/` (git-ignored). R: the single.cell env Rscript with UpSetR, ggsignif
and openxlsx from `${FIG_RLIB}` (`config.sh`):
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
