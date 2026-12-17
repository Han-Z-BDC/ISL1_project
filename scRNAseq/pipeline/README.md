# single-cell-pipeline (RNA QC steps 1.0-1.3)

The per-sample RNA QC steps of the lab `single-cell-pipeline`, as used for this project. Only these four steps
are kept here; the pipeline's ATAC, multiome-merge, normalization and integration steps are not used.

| Step | Script | What |
|---|---|---|
| 1.0 | `scripts/1.0_nuclear_fraction.py` | nuclear fraction (intronic / (intronic + exonic) UMIs) per called cell, from the Cell Ranger BAM |
| 1.1 | `scripts/1.1_rna_qc.py` | count / gene thresholds (MAD), %MT cutoff (MAD, clamped), optional nuclear-fraction minimum; `configs/qc_RNA.yaml` |
| 1.2 | `scripts/1.2_remove_background.py` | ambient RNA removal with SoupX (`autoEstCont`); `configs/remove_background.yaml` |
| 1.3 | `scripts/1.3_detect_doublets.py` | doublet detection: scDblFinder (expected doublet rate 1.5 per 1,000 cells, OCM), Scrublet off in this project; `configs/detect_doublets.yaml` |

## Setup

In this project `pipeline/config.sh` is a link to `../study_config/config.sh` (made by
`study_config/setup_links.sh`), which sets `IN_DIR`, `OUT_DIR`, `SAMPLE_SHEET`, `CONFIG_DIR` and `TOOLS`. For a
new project: `cp config.example.sh config.sh` and `cp samples.example.tsv samples.tsv`, then fill in the paths
(one row per sample: `sample_id` and its `raw_feature_bc_matrix.h5` relative to `IN_DIR`). `environment.yml`
describes the environment the steps need.

## Run (from `pipeline/`, in order; each is an array job, one task per sample)

```bash
bash scripts/submit_1.0_nuclear_fraction.sh
bash scripts/submit_1.1_rna_qc.sh            # after 1.0
bash scripts/submit_1.2_remove_background.sh # after 1.1
bash scripts/submit_1.3_detect_doublets.sh   # after 1.2
```

## Outputs (`$OUT_DIR`)

```
nuclear_fraction/   {sample}.nuclear_fraction.tsv
rna_qc/             h5ad/{sample}.qc_annotated.h5ad, {sample}.qc_filtered.h5ad; plots/; summary/
remove_background/  h5ad/{sample}.soupx_corrected.h5ad; plots/; summary/
detect_doublets/    h5ad/{sample}.doublets_annotated.h5ad, {sample}.doublets_removed.h5ad; plots/; summary/
```

`detect_doublets/h5ad/{sample}.doublets_removed.h5ad` is the input of the analysis (`analysis/01_preprocessing/`).
The parameters of each step are in its config file in `configs/`.
