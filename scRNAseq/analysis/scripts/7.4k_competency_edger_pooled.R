# Step 7.4k (part 4): the D15 progenitor groups compared regardless of cluster (user, 2026-12-01: "I also want to just
# compare these cell groups regardless of which cluster they are from").
# Pseudobulks: the 7.4k part-1 pseudobulks (sample x cluster x group, all D15 clusters) summed over clusters = one
#   pseudobulk per sample x group (12). Design ~ 0 + cell + ctr_rep2 + KO_rep2 (cell = genotype_group; replicates not
#   paired across genotypes); filterByExpr (cell), TMM, estimateDisp, glmQLFit robust (as part 2).
# Contrasts: alpha_vs_beta, EC_vs_beta, EC_vs_alpha within each genotype; KO_vs_ctr per group (unpaired);
#   EC_KO_specific = (KO EC - KO beta) - (ctr EC - ctr beta). Call = FDR < 0.05 and |log2FC| >= 0.5 (program = call; there
#   is no per-cluster consistency here).
# Caveat: the groups also differ in cluster / stage (alpha-leaning cells are mostly early ENP1 / ENP2, EC-committed cells
#   late ENP_FEV_high / pre_EC), so these contrasts mix fate lean and maturation; the within-cluster contrasts (part 2)
#   separate them.
# Writes .../competency_de/ (reruns overwrite): de_pooled_<contrast>.csv, summary_pooled.csv, pb_pooled.csv,
#   logcpm_pooled.csv.gz
# Run: in analysis/scripts/7.4k_competency_de.sb after part 2 (TOOLS Rscript)
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
od <- file.path(Sys.getenv("OUT_DIR"), "day_analysis", "integration_D15_D22_endocrine_alpha_beta_EC", "trajectory", "competency_de")
LFC <- 0.5; FDR_MAX <- 0.05

cnt <- fread(file.path(od, "pb_counts.csv.gz"))
genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
s <- fread(file.path(od, "pb_samples.csv"))[match(colnames(m), pb)]
stopifnot(identical(s$pb, colnames(m)))
s[, key := paste(sample, group, sep = "|")]
keys <- unique(s$key)
mp <- sapply(keys, function(k) rowSums(m[, s$key == k, drop = FALSE])); colnames(mp) <- keys
sp <- s[, .(cells = sum(cells), clusters = paste(cluster[cells > 0], collapse = ",")), by = .(key, sample, genotype, rep, group)][match(keys, key)]
sp[, cell := paste(genotype, group, sep = "_")]
fwrite(sp, file.path(od, "pb_pooled.csv"))
print(sp[, .(key, cells)])

cellf <- factor(sp$cell)
des <- model.matrix(~ 0 + cellf); colnames(des) <- levels(cellf)
des <- cbind(des, ctr_rep2 = as.numeric(sp$genotype == "ctr" & sp$rep == "rep2"),
             KO_rep2 = as.numeric(sp$genotype == "KO" & sp$rep == "rep2"))
y <- DGEList(mp, group = cellf)
y <- y[filterByExpr(y, group = cellf), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y); y <- estimateDisp(y, des)
fit <- glmQLFit(y, des, robust = TRUE)
cat("genes tested:", nrow(y), "| common BCV:", round(sqrt(y$common.dispersion), 3), "\n")
lc <- cpm(y, log = TRUE, prior.count = 1); colnames(lc) <- sp$key
fwrite(data.table(gene = rownames(lc), lc), file.path(od, "logcpm_pooled.csv.gz"))

v <- function(...) { a <- list(...); x <- setNames(rep(0, ncol(des)), colnames(des)); for (n in names(a)) x[n] <- a[[n]]; x }
CON <- list()
for (g in c("ctr", "KO")) {
  CON[[sprintf("alpha_vs_beta_%s", g)]] <- do.call(v, setNames(list(1, -1), paste0(g, c("_alpha", "_beta"))))
  CON[[sprintf("EC_vs_beta_%s", g)]] <- do.call(v, setNames(list(1, -1), paste0(g, c("_EC", "_beta"))))
  CON[[sprintf("EC_vs_alpha_%s", g)]] <- do.call(v, setNames(list(1, -1), paste0(g, c("_EC", "_alpha"))))
}
for (gr in c("alpha", "beta", "EC")) CON[[sprintf("KO_vs_ctr_%s", gr)]] <- do.call(v, setNames(list(1, -1), paste0(c("KO_", "ctr_"), gr)))
CON[["EC_KO_specific"]] <- v(KO_EC = 1, KO_beta = -1, ctr_EC = -1, ctr_beta = 1)

summ <- rbindlist(lapply(names(CON), function(nm) {
  r <- topTags(glmQLFTest(fit, contrast = CON[[nm]]), n = Inf, sort.by = "none")$table
  out <- data.table(gene = rownames(r), log2FC = r$logFC, logCPM = r$logCPM, F = r$F, p = r$PValue, FDR = r$FDR)
  out[, call := fifelse(FDR < FDR_MAX & abs(log2FC) >= LFC, fifelse(log2FC > 0, "up", "down"), "-")][, program := call]
  setorder(out, p)
  fwrite(out, file.path(od, sprintf("de_pooled_%s.csv", nm)))
  data.table(contrast = nm, up = out[call == "up", .N], down = out[call == "down", .N],
             top_up = paste(head(out[call == "up" & logCPM >= 4][order(-log2FC)]$gene, 12), collapse = " "),
             top_down = paste(head(out[call == "down" & logCPM >= 4][order(log2FC)]$gene, 12), collapse = " "))
}))
fwrite(summ, file.path(od, "summary_pooled.csv"))
options(width = 250); print(summ[, .(contrast, up, down)])
for (i in seq_len(nrow(summ))) cat("\n", summ$contrast[i], "\n  up:  ", summ$top_up[i], "\n  down:", summ$top_down[i], "\n")
