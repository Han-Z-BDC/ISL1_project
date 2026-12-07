# ISL1 CUT&RUN time course (control, D15 / D18 / D22)

ISL1 binding over islet differentiation in control cells: three ISL1 CUT&RUN libraries per day, each with its own
IgG, analysed from raw fastqs in one Slurm chain. Built on the lab pipeline
[cutnrun-pipeline](https://github.com/ZhuLab-CUAnschutz/cutnrun-pipeline), vendored unchanged in `pipeline/`
(commit `1afe307`). This folder goes from the raw reads to the
files deposited in GEO (per-library bigWigs and narrowPeaks, consensus peaks per day, per-day mean bigWigs); the
Figure 5 analyses built on them (IGV session, peak annotation, ISL1 target genes) are in `figures/Figure5/CUTnRUN/`.

Repo (Alpine): `/pl/active/ZhuLab_BDC/GitHub/ISL1_project/CUTnRUN`. Scratch:
`/scratch/alpine/hzhu10@xsede.org/ISL1_cutnrun_timecourse`.

## Design (decided 2026-11-12)

- **Control ISL1 only**, D15, D18 and D22; no KO, no histone marks, no D9.
- **Three libraries per day:** one batch 3 library (rep1) and two earlier libraries (rep2-3), the replicates that
  agree best with each other.

| Sample | Day | Batch (model) | Delivery |
|---|---|---|---|
| D15_Ctr_rep1 | D15 | batch3 | 7535-0003 (2026-11) |
| D15_Ctr_rep2 | D15 | earlier | 7535-0001 (2026-08) |
| D15_Ctr_rep3 | D15 | earlier | 7535-0002 (2026-10) |
| D18_Ctr_rep1 | D18 | batch3 | 7535-0003 |
| D18_Ctr_rep2 | D18 | earlier | 7535-0001 |
| D18_Ctr_rep3 | D18 | earlier | 7535-0003 |
| D22_Ctr_rep1 | D22 | batch3 | 7535-0003 |
| D22_Ctr_rep2 | D22 | earlier | 7535-0002 |
| D22_Ctr_rep3 | D22 | earlier | 7535-0002 |

Each ISL1 library has an IgG of the same name (`<sample>_IgG`). Days are collection days. Library and fastq names
are the GEO names. Sample sheets: `study_config/samples.tsv` (pipeline format) and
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
| 08a-c | `scripts/08{a,b,c}_*.sb` | bigWigs (deepTools, fragments, 10 bp): ISL1 scaled to CPM at the mean library size with the DiffBind background size factors, IgG plain CPM; one track per day = mean of its 3 libraries; consensus peak beds |
| 09 | `scripts/09_geo_processed.sb` (acpu, 4 CPUs, 8 GB) | GEO processed files under their GEO names in `GEO_DIR` (`study_config/config.sh`): per-library bigWigs and ISL1 narrowPeaks, consensus peaks per day, per-day mean ISL1 bigWigs; md5 sums in `GEO_MD5` |

Steps 01-08c run on `amem` (12 CPUs, 240 GB); 09 on acpu.

## Run (Alpine)

```
cd /pl/active/ZhuLab_BDC/GitHub/ISL1_project/CUTnRUN
bash study_config/setup_links.sh
bash scripts/run_all.sh                  # 01 -> 08c
sbatch scripts/09_geo_processed.sb       # after 08c
```

## Outputs

On scratch under `results/`; step 08c copies the tracks to `results/tracks/` in this folder on /pl/active (not
tracked by git). Step 09 collects the GEO processed files from `tracks/replicates/`, `macs3/`,
`consensus/*.macs3_ge2.bed` and `tracks/groups/ISL1/`.
