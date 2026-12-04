# ISL1 CUT&RUN time course (control, D15 / D18 / D22)

ISL1 binding over islet differentiation in control cells: three ISL1 CUT&RUN libraries per day, each with its own
IgG, analysed from raw fastqs in one Slurm chain. Built on the lab pipeline
[cutnrun-pipeline](https://github.com/ZhuLab-CUAnschutz/cutnrun-pipeline), vendored unchanged in `pipeline/`
(commit `1afe307`). Used in Figure 5 (tracks, peak annotation, ISL1 target genes; the binding of the D15 trajectory
gene clusters is in `integration/`).

Repo (Alpine): `/pl/active/ZhuLab_BDC/GitHub/ISL1_project/cutnrun_ISL1_timecourse`. Scratch:
`/scratch/alpine/hzhu10@xsede.org/ISL1_cutnrun_timecourse`.

## Design (decided 2026-11-12)

- **Control ISL1 only**, D15, D18 and D22; no KO, no histone marks, no D9.
- **Three libraries per day:** one batch 3 library (rep1) and two earlier libraries (rep2-3), the replicates that
  agree best with each other.

| Sample | Day | Batch (model) | Delivery | Original library |
|---|---|---|---|---|
| D15_Ctr_rep1 | D15 | batch3 | 7535-0003 (2026-11) | D15_H3CTR_rep1 |
| D15_Ctr_rep2 | D15 | earlier | 7535-0001 (2026-08) | D12_Ctr_rep1 (Ctr-GFP, electroporated D12) |
| D15_Ctr_rep3 | D15 | earlier | 7535-0002 (2026-10) | D12_Ctr_rep2 (Ctr-GFP, electroporated D12) |
| D18_Ctr_rep1 | D18 | batch3 | 7535-0003 | D18_H3CTR_rep1 |
| D18_Ctr_rep2 | D18 | earlier | 7535-0001 | D15_Ctr_rep1 (Ctr-GFP, electroporated D15) |
| D18_Ctr_rep3 | D18 | earlier | 7535-0003 | D15_CtrGFP_rep2 (prep batch 2, sequenced with batch 3) |
| D22_Ctr_rep1 | D22 | batch3 | 7535-0003 | D22_H3CTR_rep2 |
| D22_Ctr_rep2 | D22 | earlier | 7535-0002 | D22_Ctr_rep2 |
| D22_Ctr_rep3 | D22 | earlier | 7535-0002 | D22_Ctr_rep3 |

Each ISL1 library has an IgG of the same name (`<sample>_IgG`). Days are collection days; the earlier libraries'
original names use the electroporation day. Sample sheets: `study_config/samples.tsv` (pipeline format) and
`study_config/sample_metadata.tsv`.

## Steps

| Step | Script | What |
|---|---|---|
| 01 | `scripts/01_filter_10x.sb` | Remove 10x 3' GEX reads that leaked into the batch 3 delivery (R1 >= 10 T at bases 29-38 or >= 24 T in 29-58; both mates). The 8 libraries of delivery 7535-0003 only. |
| 02 | `pipeline/scripts/01_align.sb` | cutadapt, bowtie2 (hg38, very-sensitive-local, 10-700 bp), MAPQ 20, properly paired; duplicates marked, kept |
| 03 | `pipeline/scripts/02_build_igg_background.sb` | each IgG deduplicated (matched IgG) |
| 04 | `scripts/04_call_peaks.sb` | MACS3 per ISL1 library vs its own IgG: BAMPE, q 0.01, `--call-summits`, duplicates kept, blacklist filtered; FRiP |
| 05 | `scripts/05_consensus.sb` | per day, regions with peaks in >= 2 of 3 libraries (**macs3_ge2**, the consensus peaks) and 3 of 3; shuffled-chance estimate |
| 06 | `scripts/06_diff_sites.sb` (`diff_sites.py`) | 401 bp sites: each macs3_ge2 region centred on its strongest summit, summit +/- 200 bp, overlaps across days resolved by the stronger summit |
| 07 | `scripts/07_diffbind.sb` (`diffbind.R`) | IgG greylist (GreyListChIP, p 0.999, 9 IgGs); DiffBind (DESeq2), `~ batch + day`; background normalization (15 kb bins); its size factors scale the tracks of step 08 |
| 08a-c | `scripts/08{a,b,c}_*.sb` (`tracks_session.py`) | bigWigs (deepTools, fragments, 10 bp): ISL1 scaled to CPM at the mean library size with the DiffBind background size factors, IgG plain CPM; one track per day = mean of its 3 libraries; beds; IGV session |
| 10a | `scripts/10a_homer_prepare.sb` (`homer_inputs.py`) | each day's macs3_ge2 consensus peaks as 200 bp windows centred on the strongest summit; soft-masked hg38 FASTA (RepeatMasker) |
| 10c | `scripts/10c_homer_annotate.sb` (`homer_annotation.py`) | HOMER annotatePeaks.pl (10x GRCh38 2020-A GTF) of each day's windows and of 50,000 random genomic windows (seed 1, blacklist excluded) |
| 13 | `scripts/13_abc_targets.sb` (acpu, 4 CPUs, 14 GB; `abc_targets.R`) | ISL1 target genes (user, 2026-11-22): the D15 / D18 / D22 macs3_ge2 regions pooled and merged (14,300 sites, days kept); a site links to a gene by **TSS** (within +/- 1 kb of any transcript start, 10x GRCh38 2020-A GTF as the scRNA-seq) or **ABC** (overlaps an ABC element with ABC >= 0.02, own-promoter links included, in ENP2, ENP3 or early_SC_alpha of the diff-multiome ABC run, `/pl/active/ZhuLab_BDC/Han_analysis/diff_multiome_2026/out/abc/results`; PP2 left out); several genes per site allowed; `abc_targets/`: `links.tsv`, `genes.tsv`, `sites.tsv`, `summary.tsv`, `unmatched.tsv` |
| 14 | `scripts/14_peak_annotation.sb` (acpu, 2 CPUs, 7 GB; `peak_annotation.R`) | genomic class of each day's consensus peaks (user, 2026-11-28): the step 10c annotation plus RepeatMasker (`RMSK`, all classes) at the window centre, one class per peak in HOMER's priority order promoter-TSS (-1 kb to +100 bp) > TTS > exon > repeat > intron > intergenic; the 50,000 random windows as baseline; `peak_annotation/`: `peaks.tsv`, `summary.tsv`, `peak_annotation.pdf` (horizontal stacked bars of D15 / D18 / D22: peak counts and % of peaks; random genome in `summary.tsv` only) |

Steps 01-10c run on `amem` (12 CPUs, 240 GB); 13 and 14 on acpu. Tracks for the figure (genome-browser panels):
load `results/tracks/igv_session.xml` (hg38); the three day tracks share one autoscale group, so heights compare
across days. The ABC links of the Figure 5 TFs for the same panels come from `integration/`
(`12_abc_bedpe_TFs.sh`).

## ISL1 target genes (step 13)

10,978 of 14,300 sites link to >= 1 gene (TSS 7,440; ABC 10,694; ABC only 3,538); 17,908 genes, 14,753 protein
coding (76% of the GTF's 19,352): 5,068 by TSS only, 4,269 by TSS and enhancer, 8,571 by ABC enhancer only. TSS links
alone: 9,337 genes (7,354 protein coding, 38%). Most ABC-only links are weak (median ABC 0.034); ABC >= 0.1 with
TSS: 10,847 genes.

## Run (Alpine)

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/cutnrun_ISL1_timecourse
bash study_config/setup_links.sh
bash scripts/run_all.sh                  # 01 -> 08c, 10a -> 10c
sbatch scripts/13_abc_targets.sb         # after 05
sbatch scripts/14_peak_annotation.sb     # after 10c
```

## Outputs

On scratch under `results/`; step 08c copies the tracks to `results/tracks/` in this folder on /pl/active (not
tracked by git).
