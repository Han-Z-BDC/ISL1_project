#!/bin/bash
# Paths and settings of the ISL1 scRNA-seq (10x OCM) analysis. Sourced by the analysis/ jobs and, through the
# pipeline/config.sh symlink (study_config/setup_links.sh), by the single-cell-pipeline steps in pipeline/.

set -euo pipefail

# --- Paths -------------------------------------------------------------
# The 14 scRNA-seq FASTQs of GEO GSE359115, in one folder (names as deposited; checked by step 00).
FASTQ_DIR=/pl/active/ZhuLab_BDC/raw_data/ISL1_scRNAseq/fastq_geo
REPO_DIR=/pl/active/ZhuLab_BDC/GitHub/ISL1_project/scRNAseq   # this folder
FIG_ROOT=/pl/active/ZhuLab_BDC/GitHub/ISL1_project/figures      # figure analyses (figures/Figure{4,5,6}/scRNAseq)
# Output root (logs, Cell Ranger, pipeline outputs).
SCRATCH_DIR=/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq
LOGS="${SCRATCH_DIR}/logs"
CELLRANGER_OUT="${SCRATCH_DIR}/cellranger"

# Cell Ranger reference (10x ARC GRCh38 2020-A 2.0.0, used for GEX).
REFERENCE=/pl/active/ZhuLab_BDC/genome/refdata-cellranger-arc-GRCh38-2020-A-2.0.0

# --- Tools ---------------------------------------------------------------
# Cell Ranger 9.0.1 (OCM needs >= 9.0).
CELLRANGER=/projects/hzhu10@xsede.org/software/cellranger-9.0.1/bin/cellranger

# --- Samples ---------------------------------------------------------------
# OCM channels (Cell Ranger run ids); multi config in configs/<run_id>.multi.csv.
RUNS=(
  HZ_Diff34_D40_scRNA_combined
  HZ_Diff37_D15_scRNA
  HZ_Diff37_D22_scRNA
)

# --- single-cell-pipeline (pipeline/, git subtree) -----------------------
# Cell Ranger per-sample output folders, searched in order by setup_links.sh.
CELLRANGER_SAMPLE_DIRS=(
  "${CELLRANGER_OUT}/HZ_Diff34_D40_scRNA_combined/outs/per_sample_outs"
  "${CELLRANGER_OUT}/HZ_Diff37_D15_scRNA/outs/per_sample_outs"
  "${CELLRANGER_OUT}/HZ_Diff37_D22_scRNA/outs/per_sample_outs"
)
IN_DIR="${SCRATCH_DIR}/cellranger_std_all"                # pipeline input: per-sample h5 links (setup_links.sh)
OUT_DIR="${SCRATCH_DIR}/out_all"                          # all pipeline and analysis outputs
# GEO processed files (step 02) and their md5 sums.
GEO_DIR=${GEO_DIR:-/pl/active/ZhuLab_BDC/GEO_upload/ISL1_project/scRNAseq}
GEO_MD5=${GEO_MD5:-/pl/active/ZhuLab_BDC/GEO_upload/ISL1_project/_md5/scRNAseq_processed_md5.txt}
SAMPLE_SHEET="${REPO_DIR}/study_config/samples.tsv"
CONFIG_DIR="${REPO_DIR}/pipeline/configs"
TOOLS=/projects/hzhu10@xsede.org/software/anaconda/envs/single.cell/bin   # single.cell conda env (python, Rscript)
CELLRANK_ENV=/projects/hzhu10@xsede.org/software/anaconda/envs/cellrank   # CellRank 2 + scVelo + scanpy (step 7.3d)
NEBULA_LIB=/projects/hzhu10@xsede.org/software/R_libs/nebula   # R library with nebula, used with the single.cell R (step 7.4l)
# Library path and R_HOME of the single.cell env, for its binaries called by full path.
_ENV_LIB=/projects/hzhu10@xsede.org/software/anaconda/envs/single.cell/lib
export LD_LIBRARY_PATH="${_ENV_LIB}:${LD_LIBRARY_PATH:-}"
export R_HOME="${_ENV_LIB}/R"

# --- Cross-sample merge + integration (pipeline 5.2-5.4) ------------------
# Samples merged by pipeline step 5.2, sample name map ({diff_batch}_{stage}_{tech_batch}), Harmony thetas.
INTEGRATION_SAMPLES_FILE="${REPO_DIR}/study_config/integration/samples_for_integration.txt"
INTEGRATION_SAMPLE_MAP_CSV="${REPO_DIR}/study_config/rename_manifest.csv"
HARMONY_THETA_DIFF_BATCH=3.0
HARMONY_THETA_TECH_BATCH=0.5
