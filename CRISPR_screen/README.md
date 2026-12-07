# Pooled CRISPR screen of SC-islet cell fate

Genome-wide knockout screen in hESCs (Brunello library, 4 sgRNAs per gene plus non-targeting controls), differentiated
to SC-islets and sorted by FACS into SC-alpha (NKX6-1- GCG+), SC-beta (NKX6-1+ C-peptide+), SC-EC (NKX6-1+ SLC18A1+)
and SC-delta (SST+) populations, plus unsorted cells. sgRNA reads carry a 5-nt UMI on each side of the protospacer,
so reads are deduplicated per sgRNA and UMI before counting. This folder goes from the raw reads to the sgRNA count
tables deposited in GEO; the screen statistics and the Figure 1 / Extended Data Figure 1 panels are in
`figures/Figure1/`.

## Data

| Population | Libraries |
|---|---|
| Unsorted, SC-alpha, SC-beta, SC-EC | 2 screens each (`Screen_1_*`, `Screen_2_*`; batch 2) |
| SC-delta | 7 sorts from 3 screens (`Screen_1_Delta_rep1`-`rep3`, `Screen_2_Delta_rep1`-`rep2`, `Screen_3_Delta_rep1`-`rep2`; batch 1) |

One row per library in `study_config/samples.tsv` (sample, population label, replicate, batch, R1 file);
sample and file names are the GEO names, and the R1 files are read from `FASTQ_DIR`. All paths, reference files and
environments in `study_config/config.sh`. Reference: Broad GPP Brunello library (corrected),
`/pl/active/ZhuLab_BDC/genome/brunello_ref/`.

## Steps (`scripts/`, run from `CRISPR_screen/` on Alpine)

| Step | Script | What it does |
|---|---|---|
| 00 | `00_fastqc.sb` | FastQC on every raw R1 file, MultiQC summary |
| 01 | `01_trim_umi_align_dedup.sb` (array, one task per library) | cutadapt (Illumina adapter) -> `umi_extract.py` (5-nt UMI upstream of the U6 flank and downstream of the scaffold start, each motif with <= 1 mismatch; reads without both UMIs dropped) -> cutadapt (U6 flank, scaffold start) -> bowtie2 to the library (`--norc`) -> `umi_tools dedup` |
| 02 | `02_mageck_count.sb` | MAGeCK count of the 15 BAMs grouped by population, normalised to the non-targeting controls |
| 03 | `03_geo_processed.sb` | GEO processed files in `GEO_DIR` (`study_config/config.sh`): MAGeCK count of each library (one column per library; checked to add up to the population counts), its count summary (File = the R1 FASTQ), and the population counts of step 02; md5 sums in `GEO_MD5` |

Run order: `sbatch scripts/00_fastqc.sb`; `sbatch scripts/01_trim_umi_align_dedup.sb`; then `sbatch
scripts/02_mageck_count.sb` (after 01); `sbatch scripts/03_geo_processed.sb` (after 02). Work outputs: `/scratch/alpine/hzhu10@xsede.org/ISL1_crispr_screen/`
(`fastqc/`, `reads/<sample>/`, `dedup/`, `mageck/count_rra/`, `mageck/library_counts/`).

Outputs:

- `mageck/count_rra/counts.count.txt`, `counts.count_normalized.txt`: raw and control-normalised sgRNA counts per
  population (GEO: `CRISPR_screen_population_counts.txt`, `CRISPR_screen_population_counts_normalized.txt`)
- `counts.countsummary.txt` and `counts.count_normalized.txt` are copied into `figures/Figure1/data/`
  (`countsummary.txt`, `normalized_counts.txt`); Figure 1 continues from there.
