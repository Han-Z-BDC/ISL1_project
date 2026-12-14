#!/bin/bash
# ISL1 project, pooled CRISPR screen (Brunello library, SC-islet cell fate): study config, sourced by every
# scripts/*.sb job. Samples: study_config/samples.tsv (one row per sequenced library).

STUDY_DIR=/pl/active/ZhuLab_BDC/GitHub/ISL1_project/CRISPR_screen
FIG_DIR=/pl/active/ZhuLab_BDC/GitHub/ISL1_project/figures/Figure1     # Figure 1 analyses and panel scripts
SAMPLE_SHEET=${STUDY_DIR}/study_config/samples.tsv
DATA_DIR=${FIG_DIR}/data                       # tables read by the Figure 1 scripts (copied by the MAGeCK steps)

# Raw FASTQs under their GEO file names (fastq_r1 in samples.tsv; the files deposited in GEO).
FASTQ_DIR=/pl/active/ZhuLab_BDC/GEO_upload/ISL1_project/crispr_screen
# GEO processed files (step 03) and their md5 sums; set GEO_DIR / GEO_MD5 to write elsewhere.
GEO_DIR=${GEO_DIR:-/pl/active/ZhuLab_BDC/GEO_upload/ISL1_project/crispr_screen}
GEO_MD5=${GEO_MD5:-/pl/active/ZhuLab_BDC/GEO_upload/ISL1_project/_md5/crispr_screen_processed_md5.txt}

# Work folders: FastQC, trimmed / UMI / aligned / deduplicated reads, MAGeCK outputs.
SCRATCH=/scratch/alpine/hzhu10@xsede.org/ISL1_crispr_screen
LOGS=${SCRATCH}/logs
QC_DIR=${SCRATCH}/fastqc
WORK_DIR=${SCRATCH}/reads                      # <sample>/ trimmed, umi_extracted, aligned, log files
DEDUP_DIR=${SCRATCH}/dedup                     # <sample>_dedup_sorted.bam (input of MAGeCK)
MAGECK_DIR=${SCRATCH}/mageck                   # count_rra/ (step 02), library_counts/ (step 03), mle/ (Figure 1 MLE)

# Brunello library (Broad GPP, corrected): bowtie2 index, MAGeCK library and the non-targeting control sgRNAs.
BREF=/pl/active/ZhuLab_BDC/genome/brunello_ref
BOWTIE2_INDEX=${BREF}/broadgpp_brunello_corrected_bt2index/broadgpp_brunello_corrected
LIBRARY=${BREF}/mageck_broadgpp_brunello_corrected.txt
NT_CONTROL=${BREF}/negative_control_sgrna_id.txt

# Read structure: Illumina adapter (3'), sgRNA flank upstream (5', U6 end) and downstream (3', scaffold start).
# A 5-nt UMI sits on each side of the protospacer (scripts/umi_extract.py).
ADAPTER=GATCGGAAGAGCACACGTCTGAAC
FLANK_5=ggaaaggacgaaacaccg
FLANK_3=gttttagagctagaaatagca

# Environments: cml-env (cutadapt 4.9, UMI-tools 1.1.6, bowtie2 2.5.5, samtools 1.23.1, MAGeCK 0.5.9.5,
# python + regex); FastQC 0.13.0 / MultiQC from the cutnrun env.
ENVS=/projects/hzhu10@xsede.org/software/anaconda/envs
TOOLS=${ENVS}/cml-env/bin
QC_TOOLS=${ENVS}/cutnrun/bin
# Figure scripts (analysis/): single.cell env R plus UpSetR, ggsignif, openxlsx in a work-folder R library.
FIG_RSCRIPT=${ENVS}/single.cell/bin/Rscript
FIG_RLIB=${SCRATCH}/Rlib

mkdir -p "$LOGS"
