#!/bin/bash
# Step 7.3m: full D15 tradeSeq (beta / alpha / EC), prep -> fit array (one core per chunk) -> combine, then the 7.3h
# re-clustering of the 7.3l pseudobulk genes (GENESET=pseudobulk, k = 10 plus the silhouette-best k; needs 7.3l).
# Run from the repo root (scRNAseq/):  bash analysis/fig5_D15/7.3m_tradeseq_submit.sh [test]
#   test: prep + chunk 0 only (to check time and memory before the full array)
set -euo pipefail
S=/pl/active/ZhuLab_BDC/GitHub/ISL1_project/scRNAseq/analysis/fig5_D15
prep=$(sbatch --parsable "${S}/7.3m_tradeseq_prep.sb")
if [[ "${1:-}" == "test" ]]; then
  fit=$(sbatch --parsable --array=0 --dependency=afterok:${prep} "${S}/7.3m_tradeseq_fit.sb")
  echo "7.3m test: prep ${prep}, chunk 0 ${fit}"; exit 0
fi
fit=$(sbatch --parsable --dependency=afterok:${prep} "${S}/7.3m_tradeseq_fit.sb")
comb=$(sbatch --parsable --dependency=afterok:${fit} "${S}/7.3m_tradeseq_combine.sb")
pb=$(sbatch --parsable --dependency=afterok:${comb} --export=ALL,GENESET=pseudobulk "${S}/7.3h_gene_patterns.sb" 10)
echo "7.3m: prep ${prep}, fit ${fit}, combine ${comb}, 7.3h pseudobulk re-clustering ${pb}"
