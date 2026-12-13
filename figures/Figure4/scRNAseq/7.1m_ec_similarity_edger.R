# Step 7.1m (correlation): pseudobulk profile correlation per day (D22, D40), after 7.1m_ec_similarity.py.
#   pseudobulks (sample x label, >= MIN_CELLS cells), TMM logCPM (prior count 2) on the day's 3,000 SCT B variable genes,
#   each gene centred on its mean over the day's pseudobulks, Pearson r between all pseudobulks.
# Writes ${OUT_DIR}/day_analysis/ec_similarity/corr_{day}.csv (reruns overwrite)
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
days <- commandArgs(TRUE)
da <- file.path(Sys.getenv("OUT_DIR"), "day_analysis"); od <- file.path(da, "ec_similarity")
MIN_CELLS <- 20

for (day in days) {
  cnt <- fread(file.path(od, sprintf("pb_counts_%s.csv.gz", day)))
  genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
  s <- fread(file.path(od, sprintf("pb_samples_%s.csv", day)))[match(colnames(m), pb)]
  keep <- s$cells >= MIN_CELLS
  cat(day, ": pseudobulks kept", sum(keep), "of", length(keep), "( dropped:", paste(s$pb[!keep], collapse = "; "), ")\n")
  m <- m[, keep]; s <- s[keep]
  s[, id := sprintf("%s %s %s", label, genotype, sub(".*_", "", sample))]
  colnames(m) <- s$id

  # correlation
  y <- calcNormFactors(DGEList(m))
  lc <- cpm(y, log = TRUE, prior.count = 2)
  hv <- intersect(fread(file.path(da, day, "sct", "SCT_B_variable_features.csv"))$gene, rownames(lc))
  z <- lc[hv, ] - rowMeans(lc[hv, ])
  fwrite(data.table(pb = colnames(z), cor(z)), file.path(od, sprintf("corr_%s.csv", day)))
}
cat("wrote", od, "\n")
