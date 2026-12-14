#!/bin/bash
# Third-party gene lists used by the regulator list (figures/Figure6/scRNAseq/build_regulator_list.py) and the TF
# annotations of Figures 5 and 6. Downloads them into this folder and checks them against the md5 sums of the copies
# used for the paper; non-zero exit if a file is missing or differs.
#   TF_names_v_1.01.txt                Lambert et al. 2018 (Cell 172:650), human TFs; CR line endings removed
#   EpiFactors_v2.0_EpiGenes_main.csv  EpiFactors v2.0 (Marakulina et al. 2023, NAR)
#   AnimalTFDB4_Homo_sapiens_Cof.txt   AnimalTFDB 4 human transcription cofactors: no direct link; download
#                                      "Homo sapiens - Transcription cofactors" from https://guolab.wchscu.cn/AnimalTFDB4
#                                      (Download page) and save it here under this name
#   bash study_config/annotation/download_lists.sh      (from scRNAseq/, light; then build_regulator_list.py)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
curl -fsSL http://humantfs.ccbr.utoronto.ca/download/v_1.01/TF_names_v_1.01.txt | tr -d '\r' > TF_names_v_1.01.txt
curl -fsSL -o EpiFactors_v2.0_EpiGenes_main.csv https://epifactors.autosome.org/public_data/v2.0/EpiGenes_main.csv
[[ -s AnimalTFDB4_Homo_sapiens_Cof.txt ]] || echo "AnimalTFDB4_Homo_sapiens_Cof.txt missing: download it by hand (see header)" >&2
md5sum -c - <<MD5
b57105c473b5701465d2765858cb40dd  TF_names_v_1.01.txt
af75412c1b8111deada822949ef1dabe  EpiFactors_v2.0_EpiGenes_main.csv
fe3be43016a4e49ad12ce6008fdc5a91  AnimalTFDB4_Homo_sapiens_Cof.txt
MD5
