# Step 7.4k (part 2): gene-level competency analysis, edgeR QL on the pseudobulks of 7.4k part 1 (user, 2026-12-01:
# "what makes alpha and beta competency at gene level and what makes EC-commitment at gene level"; "build and run 7.4k").
# Model (DECISIONS.md, gene level): pseudobulks with >= MIN_CELLS cells; cell = genotype_cluster_group; design
#   ~ 0 + cell + ctr_rep2 + KO_rep2 (replicates are not paired across genotypes, user); filterByExpr (cell), TMM,
#   estimateDisp, glmQLFit robust (as 7.1o). A cluster enters a contrast only when every pseudobulk it needs (both
#   replicates of the genotype, both groups) passed the cell filter.
# Contrasts: the mean of the per-cluster differences (user), each cluster weighted equally; per-cluster contrasts are
#   tested too. Call = FDR < 0.05 and |log2FC| >= 0.5 in the mean contrast (BH within the contrast); program gene = called
#   and the per-cluster log2FC has the same sign in every contributing cluster.
#   alpha_vs_beta_ctr, alpha_vs_beta_KO      alpha-leaning - beta-leaning within genotype
#   EC_vs_beta_ctr, EC_vs_beta_KO            EC-committed - beta-leaning within genotype
#   EC_KO_specific                           (KO EC - KO beta) - (ctr EC - ctr beta), clusters in both
#   KO_vs_ctr_{alpha,beta,EC}                KO - control within the group (unpaired), clusters with both genotypes
# Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de/ (reruns overwrite):
#   de_<contrast>.csv (mean contrast + per-cluster log2FC / FDR), summary.csv, pb_used.csv, logcpm.csv.gz (TMM logCPM per
#   pseudobulk, for heatmaps)
# Cluster set (argument): "all" (default) = every D15 cluster that qualifies; "enp" = ENP2 and ENP_FEV_high only (user,
#   2026-12-01: "do the same way you did but only do ENP2 and the FEV high clusters"; ENP2 has too few EC-committed cells,
#   so the EC contrasts use ENP_FEV_high alone); the model is fitted on all pseudobulks either way (shared dispersion),
#   only the contrasts change; outputs de_enp_<contrast>.csv, summary_enp.csv.
# Run: sbatch analysis/scripts/7.4k_competency_de.sb   (TOOLS Rscript; Rscript 7.4k_competency_edger.R [all|enp])
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
od <- file.path(Sys.getenv("OUT_DIR"), "day_analysis", "integration_D15_D22_endocrine_alpha_beta_EC", "trajectory", "competency_de")
MIN_CELLS <- 20; LFC <- 0.5; FDR_MAX <- 0.05
SET <- commandArgs(TRUE)[1]; if (is.na(SET)) SET <- "all"; stopifnot(SET %in% c("all", "enp"))
PFX <- if (SET == "all") "" else "enp_"

cnt <- fread(file.path(od, "pb_counts.csv.gz"))
genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
s <- fread(file.path(od, "pb_samples.csv"))[match(colnames(m), pb)]
stopifnot(identical(s$pb, colnames(m)))
s[, cell := paste(genotype, cluster, group, sep = "_")]
keep <- s$cells >= MIN_CELLS
s <- s[keep]; m <- m[, keep]
fwrite(s, file.path(od, "pb_used.csv"))
cat(nrow(s), "pseudobulks with >=", MIN_CELLS, "cells\n")

cellf <- factor(s$cell)
des <- model.matrix(~ 0 + cellf); colnames(des) <- levels(cellf)
des <- cbind(des, ctr_rep2 = as.numeric(s$genotype == "ctr" & s$rep == "rep2"),
             KO_rep2 = as.numeric(s$genotype == "KO" & s$rep == "rep2"))
y <- DGEList(m, group = cellf)
y <- y[filterByExpr(y, group = cellf), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y); y <- estimateDisp(y, des)
fit <- glmQLFit(y, des, robust = TRUE)
cat("genes tested:", nrow(y), "| common BCV:", round(sqrt(y$common.dispersion), 3), "\n")
lc <- cpm(y, log = TRUE, prior.count = 1)
fwrite(data.table(gene = rownames(lc), lc), file.path(od, "logcpm.csv.gz"))

# a (genotype, cluster, group) cell is usable when both replicates passed the filter
ok <- function(g, cl, gr) s[genotype == g & cluster == cl & group == gr, uniqueN(rep)] == 2
CLUSTERS <- if (SET == "all") c("ENP1", "ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1", "pre_beta2", "pre_alpha_KO", "pre_alpha") else
  c("ENP2", "ENP_FEV_high")
cn <- function(g, cl, gr) paste(g, cl, gr, sep = "_")
# each contrast: a list of per-cluster terms (named vectors of coefficients)
within <- function(g, g1, g2) {
  cls <- CLUSTERS[sapply(CLUSTERS, function(cl) ok(g, cl, g1) && ok(g, cl, g2))]
  setNames(lapply(cls, function(cl) setNames(c(1, -1), c(cn(g, cl, g1), cn(g, cl, g2)))), cls)
}
inter <- function() {
  cls <- CLUSTERS[sapply(CLUSTERS, function(cl) all(c(ok("KO", cl, "EC"), ok("KO", cl, "beta"), ok("ctr", cl, "EC"), ok("ctr", cl, "beta"))))]
  setNames(lapply(cls, function(cl) setNames(c(1, -1, -1, 1), c(cn("KO", cl, "EC"), cn("KO", cl, "beta"), cn("ctr", cl, "EC"),
                                                                cn("ctr", cl, "beta")))), cls)
}
geno <- function(gr) {
  cls <- CLUSTERS[sapply(CLUSTERS, function(cl) ok("KO", cl, gr) && ok("ctr", cl, gr))]
  setNames(lapply(cls, function(cl) setNames(c(1, -1), c(cn("KO", cl, gr), cn("ctr", cl, gr)))), cls)
}
CON <- list(alpha_vs_beta_ctr = within("ctr", "alpha", "beta"), alpha_vs_beta_KO = within("KO", "alpha", "beta"),
            EC_vs_beta_ctr = within("ctr", "EC", "beta"), EC_vs_beta_KO = within("KO", "EC", "beta"),
            EC_KO_specific = inter(), KO_vs_ctr_alpha = geno("alpha"), KO_vs_ctr_beta = geno("beta"), KO_vs_ctr_EC = geno("EC"))
vec <- function(terms) { v <- setNames(rep(0, ncol(des)), colnames(des)); for (t in terms) v[names(t)] <- v[names(t)] + t; v }
test <- function(v) topTags(glmQLFTest(fit, contrast = v), n = Inf, sort.by = "none")$table

summ <- list()
for (nm in names(CON)) {
  terms <- CON[[nm]]
  if (!length(terms)) { cat(nm, ": no cluster qualifies\n"); next }
  r <- test(vec(terms) / length(terms))
  out <- data.table(gene = rownames(r), log2FC = r$logFC, logCPM = r$logCPM, F = r$F, p = r$PValue, FDR = r$FDR)
  for (cl in names(terms)) {
    rc <- test(vec(list(terms[[cl]])))
    out[, (paste0("log2FC_", cl)) := rc$logFC][, (paste0("FDR_", cl)) := rc$FDR]
  }
  lfcs <- as.matrix(out[, paste0("log2FC_", names(terms)), with = FALSE])
  out[, call := fifelse(FDR < FDR_MAX & abs(log2FC) >= LFC, fifelse(log2FC > 0, "up", "down"), "-")]
  out[, consistent := apply(sign(lfcs), 1, function(z) length(unique(z)) == 1)]
  out[, program := fifelse(call != "-" & consistent, call, "-")]
  setorder(out, p)
  fwrite(out, file.path(od, sprintf("de_%s%s.csv", PFX, nm)))
  summ[[nm]] <- data.table(contrast = nm, clusters = paste(names(terms), collapse = ", "), up = out[call == "up", .N],
                           down = out[call == "down", .N], program_up = out[program == "up", .N],
                           program_down = out[program == "down", .N],
                           top_up = paste(head(out[program == "up"][order(-log2FC)]$gene, 12), collapse = " "),
                           top_down = paste(head(out[program == "down"][order(log2FC)]$gene, 12), collapse = " "))
}
summ <- rbindlist(summ); fwrite(summ, file.path(od, sprintf("summary%s.csv", if (SET == "all") "" else "_enp")))
options(width = 250); print(summ[, .(contrast, clusters, up, down, program_up, program_down)])
for (i in seq_len(nrow(summ))) cat("\n", summ$contrast[i], "\n  up:  ", summ$top_up[i], "\n  down:", summ$top_down[i], "\n")
for (g in c("NKX6-1", "ARX", "PDX1", "MAFB", "ISL1", "PAX6", "NEUROD1", "TPH1", "LMX1A", "FEV")) {
  if (!file.exists(file.path(od, sprintf("de_%sKO_vs_ctr_alpha.csv", PFX)))) break
  x <- fread(file.path(od, sprintf("de_%sKO_vs_ctr_alpha.csv", PFX)))[gene == g]
  if (nrow(x)) cat(sprintf("KO_vs_ctr_alpha %-8s log2FC %6.2f FDR %.3g\n", g, x$log2FC, x$FDR))
}
