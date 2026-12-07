# integration/config.sh -- input and output paths for step 12: ISL1 CUT&RUN binding of the D15 scRNA-seq trajectory
# gene clusters (Figure 5). Sourced by every script in scripts/.

PROJECT=/pl/active/ZhuLab_BDC/GitHub/ISL1_project
INT_DIR=${PROJECT}/figures/Figure5/integration
RESULTS=${INT_DIR}/results
LOGS=${INT_DIR}/logs

# ---- CUT&RUN: ISL1, control line, D15 / D18 / D22 (CUTnRUN/, on scratch) ------------
CNR_RESULTS=/scratch/alpine/hzhu10@xsede.org/ISL1_cutnrun_timecourse/results
CNR_ABC=${CNR_RESULTS}/abc_targets          # figures/Figure5/CUTnRUN step 13: ISL1 site -> gene links (TSS +/- 1 kb, ABC)
CNR_TRACKS=${CNR_RESULTS}/tracks/groups/ISL1 # CUT&RUN step 08: per-day mean ISL1 bigWigs
GTF=/pl/active/ZhuLab_BDC/genome/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf

# ---- scRNA-seq D15 trajectory genes (scRNAseq 7.3h k = 10 clusters, 7.3l tested genes) ------------------------------
SC_TRAJ=/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/D15/trajectory/pseudobulk

# ---- Environments -------------------------------------------------------------------------------
R_ENV=/projects/hzhu10@xsede.org/software/anaconda/envs/r_env
CNR_TOOLS=/projects/hzhu10@xsede.org/software/anaconda/envs/cutnrun/bin   # deepTools (step 12)
