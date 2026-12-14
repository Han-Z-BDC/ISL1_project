#!/usr/bin/env Rscript
# Step 07 analysis: background size factors of the 9 ISL1 libraries for the browser tracks (step 08a).
# Run by scripts/07_diffbind.sb, which writes <dir>/libraries.tsv.
#   Peaks   the macs3_ge2 consensus peaks of D15, D18 and D22 (step 05), pooled and merged (DiffBind needs a peak set;
#           the background factors do not depend on it)
#   Counts  DiffBind dba.count: paired-end fragments (summarizeOverlaps), duplicates kept, no control subtraction
#   Factors DiffBind background normalization: DESeq2 native size factors on reads in 15 kb genome bins
# Output in <dir>: peaks.bed, norm_factors.tsv (method, normalization, sample, lib_size, norm_factor)
# usage: Rscript diffbind.R <results/diff> <results/consensus>

suppressPackageStartupMessages({
  library(DiffBind)
  library(GenomicRanges)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
d <- args[1]; cons <- args[2]
ncores <- as.integer(Sys.getenv("DB_CORES", "4"))
set.seed(1)

trio <- fread(file.path(d, "libraries.tsv"), header = FALSE,
              col.names = c("sample", "day", "replicate", "batch", "isl1_bam", "igg_bam"))
stopifnot(nrow(trio) == 9, all(file.exists(trio$isl1_bam)))

pk <- rbindlist(lapply(c("D15", "D18", "D22"), function(x)
  fread(file.path(cons, sprintf("%s_Ctr_ISL1.macs3_ge2.bed", x)), header = FALSE, select = 1:3)))
gr <- reduce(GRanges(pk$V1, IRanges(pk$V2 + 1, pk$V3)))
bed <- data.table(chr = as.character(seqnames(gr)), start = start(gr) - 1, end = end(gr))
bed[, name := sprintf("peak%05d", .I)]
fwrite(bed, file.path(d, "peaks.bed"), sep = "\t", col.names = FALSE)
cat(sprintf("peaks: %d pooled consensus regions\n", nrow(bed)))

ss <- data.frame(SampleID = trio$sample, Tissue = "ISL1", Factor = as.character(trio$day),
                 Condition = as.character(trio$day), Treatment = trio$batch, Replicate = trio$replicate,
                 bamReads = trio$isl1_bam, Peaks = file.path(d, "peaks.bed"), PeakCaller = "bed",
                 stringsAsFactors = FALSE)
db <- dba(sampleSheet = ss, minOverlap = 1)
db$config$cores <- ncores
db$config$singleEnd <- FALSE
db <- dba.count(db, peaks = gr, summits = FALSE, bUseSummarizeOverlaps = TRUE, bRemoveDuplicates = FALSE,
                bSubControl = FALSE, minCount = 0, filter = 0)
db <- dba.normalize(db, method = DBA_DESEQ2, normalize = DBA_NORM_NATIVE, library = DBA_LIBSIZE_BACKGROUND,
                    background = TRUE)
f <- dba.normalize(db, method = DBA_DESEQ2, bRetrieve = TRUE)
nf <- data.table(method = "diffbind", normalization = "background", sample = trio$sample,
                 lib_size = f$lib.sizes, norm_factor = f$norm.factors)
fwrite(nf, file.path(d, "norm_factors.tsv"), sep = "\t")
print(nf)
