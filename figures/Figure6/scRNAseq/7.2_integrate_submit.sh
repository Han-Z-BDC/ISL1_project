#!/bin/bash
# Step 7.2: D15 + D22 endocrine integration (alpha, beta and EC lineages). Submits 7.2a -> 7.2b -> 7.2c (GPU) in order.
# Run from scRNAseq/: bash ../figures/Figure6/scRNAseq/7.2_integrate_submit.sh
set -euo pipefail
S=../figures/Figure6/scRNAseq
K="--kill-on-invalid-dep=yes"
a=$(sbatch --parsable $S/7.2a_integrate_prep.sb)
b=$(sbatch --parsable --dependency=afterok:$a $K $S/7.2b_integrate_sct.sb)
c=$(sbatch --parsable --dependency=afterok:$b $K $S/7.2c_integrate_scvi.sb)
echo "7.2a $a  7.2b $b  7.2c $c"
