# Figure 5: ISL1 CUT&RUN analyses

Built on the CUT&RUN outputs of `CUTnRUN/` (consensus peaks of step 05, DiffBind of step 07, tracks of step 08c), on
scratch (`/scratch/alpine/hzhu10@xsede.org/ISL1_cutnrun_timecourse/results`). Paths and environments come from
`CUTnRUN/study_config/config.sh`; step numbers continue those of `CUTnRUN/`. The binding of the D15 trajectory gene
clusters is in `figures/Figure5/integration/`.

## Steps (`scripts/`, run from `figures/Figure5/CUTnRUN/` on Alpine)

| Step | Script | What |
|---|---|---|
| 08d | `scripts/08d_igv_session.sb` (acpu; `tracks_session.py`) | bed tracks (tested 401 bp sites; DiffBind differential sites, background normalization, FDR < 0.05) and the IGV session, written next to the tracks of CUTnRUN step 08c |
| 10a | `scripts/10a_homer_prepare.sb` (`homer_inputs.py`) | each day's macs3_ge2 consensus peaks as 200 bp windows centred on the strongest summit; soft-masked hg38 FASTA (RepeatMasker) |
| 10c | `scripts/10c_homer_annotate.sb` (`homer_annotation.py`) | HOMER annotatePeaks.pl (10x GRCh38 2020-A GTF) of each day's windows and of 50,000 random genomic windows (seed 1, blacklist excluded) |
| 13 | `scripts/13_abc_targets.sb` (acpu, 4 CPUs, 14 GB; `abc_targets.R`) | ISL1 target genes (user, 2026-11-22): the D15 / D18 / D22 macs3_ge2 regions pooled and merged (14,300 sites, days kept); a site links to a gene by **TSS** (within +/- 1 kb of any transcript start, 10x GRCh38 2020-A GTF as the scRNA-seq) or **ABC** (overlaps an ABC element with ABC >= 0.02, own-promoter links included, in ENP2, ENP3 or early_SC_alpha of the diff-multiome ABC run, `/pl/active/ZhuLab_BDC/Han_analysis/diff_multiome_2026/out/abc/results`; PP2 left out); several genes per site allowed; `abc_targets/`: `links.tsv`, `genes.tsv`, `sites.tsv`, `summary.tsv`, `unmatched.tsv` |
| 14 | `scripts/14_peak_annotation.sb` (acpu, 2 CPUs, 7 GB; `peak_annotation.R`) | genomic class of each day's consensus peaks (user, 2026-11-28): the step 10c annotation plus RepeatMasker (`RMSK`, all classes) at the window centre, one class per peak in HOMER's priority order promoter-TSS (-1 kb to +100 bp) > TTS > exon > repeat > intron > intergenic; the 50,000 random windows as baseline; `peak_annotation/`: `peaks.tsv`, `summary.tsv`, `peak_annotation.pdf` (horizontal stacked bars of D15 / D18 / D22: peak counts and % of peaks; random genome in `summary.tsv` only) |

Steps 10a and 10c run on `amem` (12 CPUs, 240 GB); 08d, 13 and 14 on acpu.

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/figures/Figure5/CUTnRUN
sbatch scripts/08d_igv_session.sb        # after CUTnRUN 08c
sbatch scripts/10a_homer_prepare.sb      # after CUTnRUN 05
sbatch --dependency=afterok:<10a> scripts/10c_homer_annotate.sb
sbatch scripts/13_abc_targets.sb         # after CUTnRUN 05
sbatch --dependency=afterok:<10c> scripts/14_peak_annotation.sb
```

Tracks for the figure (genome-browser panels): load `CUTnRUN/results/tracks/igv_session.xml` (hg38); the three day
tracks share one autoscale group, so heights compare across days. The ABC links of the Figure 5 TFs for the same
panels come from `figures/Figure5/integration/` (`12_abc_bedpe_TFs.sh`).

## ISL1 target genes (step 13)

10,978 of 14,300 sites link to >= 1 gene (TSS 7,440; ABC 10,694; ABC only 3,538); 17,908 genes, 14,753 protein
coding (76% of the GTF's 19,352): 5,068 by TSS only, 4,269 by TSS and enhancer, 8,571 by ABC enhancer only. TSS links
alone: 9,337 genes (7,354 protein coding, 38%). Most ABC-only links are weak (median ABC 0.034); ABC >= 0.1 with
TSS: 10,847 genes.

## Outputs

On scratch under `results/` (`homer/`, `abc_targets/`, `peak_annotation/`); step 13 copies `abc_targets/` to
`results/abc_targets/` in this folder on /pl/active (not tracked by git).
