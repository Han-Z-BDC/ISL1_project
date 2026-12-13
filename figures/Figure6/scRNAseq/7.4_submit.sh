#!/bin/bash
# Step 7.4: submit the D15 + D22 trajectory chain: prep -> 7.4a Slingshot -> 7.4d CellRank.
# Run from scRNAseq/: bash ../figures/Figure6/scRNAseq/7.4_submit.sh
set -euo pipefail
S=../figures/Figure6/scRNAseq
K="--kill-on-invalid-dep=yes"
prep=$(sbatch --parsable "$S/7.4_prep.sb")
sling=$(sbatch --parsable --dependency=afterok:${prep} $K "$S/7.4a_slingshot.sb")
cr=$(sbatch --parsable --dependency=afterok:${sling} $K "$S/7.4d_cellrank.sb")
echo "prep ${prep} -> Slingshot ${sling} -> CellRank ${cr}"
