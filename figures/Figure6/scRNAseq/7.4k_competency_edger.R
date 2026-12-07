# Step 7.4k (part 2): gene-level competency analysis, edgeR QL on the pseudobulks of 7.4k part 1 (user, 2026-12-01:
# "what makes alpha and beta competency at gene level and what makes EC-commitment at gene level"; "build and run 7.4k").
# Model (DECISIONS.md, gene level): pseudobulks with >= MIN_CELLS cells; cell = genotype_cluster_group; design
#   ~ 0 + cell + ctr_rep2 + KO_rep2 (replicates are not paired across genotypes, user); filterByExpr (cell), TMM,
#   estimateDisp, glmQLFit robust (as 7.1o). A cluster enters a contrast only when every pseudobulk it needs (both
#   replicates of the genotype, both groups) passed the cell filter.
# Contrasts: the mean of the per-cluster differences (user), each cluster weighted equally; per-cluster contrasts are
#   tested too. Call = FDR < 0.05 and |log2FC| >= 0.5 in the mean contrast (BH within the contrast); program gene = called
#   and the per-cluster log2FC has the same sign in every contributing cluster and the gene is expressed in the higher
#   group (expression rule, user, 2026-12-02: option A, then "go for logCPM>3.5 and 10% detected" so that on / off genes
#   such as ARX pass): mean logCPM >= 3.5 over the higher side's pseudobulks and detected
#   (>= 1 count) in >= 10% of that side's cells (7.4k part 1 pb_detected.csv.gz); higher side = the groups with positive
#   contrast weights for up calls, negative for down; for the *_KO_specific interactions the gene must pass in any of
#   its four groups.
#   Columns logCPM_up_side / pct_up_side / logCPM_down_side / pct_down_side / expressed give the numbers.
#   alpha_vs_beta_ctr, alpha_vs_beta_KO      alpha-leaning - beta-leaning within genotype
#   EC_vs_beta_ctr, EC_vs_beta_KO            EC-committed - beta-leaning within genotype
#   EC_vs_beta_both                          the two genotypes together (user, 2026-12-02: combined EC contrast): mean of
#                                            the control and KO EC_vs_beta contrasts (each the mean over its clusters);
#                                            program = same sign in every genotype x cluster term
#   EC_KO_specific                           (KO EC - KO beta) - (ctr EC - ctr beta), clusters in both
#   alpha_beta_KO_specific                   (KO alpha - KO beta) - (ctr alpha - ctr beta), clusters in both (user,
#                                            2026-12-02: "add the interaction contrast"; is the alpha / beta bias lost
#                                            or changed in the KO)
#   KO_vs_ctr_{alpha,beta,EC}                KO - control within the group (unpaired), clusters with both genotypes
# Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de/ (reruns overwrite):
#   de_<contrast>.csv (mean contrast + per-cluster log2FC / FDR), summary.csv, pb_used.csv, logcpm.csv.gz (TMM logCPM per
#   pseudobulk, for heatmaps)
# Cluster set (argument): "all" (default) = every D15 cluster that qualifies; "enp" = ENP2 and ENP_FEV_high only (user,
#   2026-12-01: "do the same way you did but only do ENP2 and the FEV high clusters"; ENP2 has too few EC-committed cells,
#   so the EC contrasts use ENP_FEV_high alone); the model is fitted on all pseudobulks either way (shared dispersion),
#   only the contrasts change; outputs de_enp_<contrast>.csv, summary_enp.csv.
# Run: sbatch ../figures/Figure6/scRNAseq/7.4k_competency_de.sb   (TOOLS Rscript; Rscript 7.4k_competency_edger.R enp)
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
det <- fread(file.path(od, "pb_detected.csv.gz"))
dm <- as.matrix(det[, -1]); rownames(dm) <- det[[1]]; dm <- dm[rownames(y), s$pb, drop = FALSE]
stopifnot(identical(colnames(lc), s$pb))
EXPR_LOGCPM <- 3.5; EXPR_PCT <- 0.1
# expression of a set of model cells (genotype_cluster_group): mean logCPM over their pseudobulks, fraction of their cells
# with >= 1 count
expr <- function(cells) {
  i <- which(s$cell %in% cells)
  list(lcpm = rowMeans(lc[, i, drop = FALSE]), pct = rowSums(dm[, i, drop = FALSE]) / sum(s$cells[i]))
}
passes <- function(e) e$lcpm >= EXPR_LOGCPM & e$pct >= EXPR_PCT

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
inter <- function(g1 = "EC", g2 = "beta") {
  cls <- CLUSTERS[sapply(CLUSTERS, function(cl) all(c(ok("KO", cl, g1), ok("KO", cl, g2), ok("ctr", cl, g1), ok("ctr", cl, g2))))]
  setNames(lapply(cls, function(cl) setNames(c(1, -1, -1, 1), c(cn("KO", cl, g1), cn("KO", cl, g2), cn("ctr", cl, g1),
                                                                cn("ctr", cl, g2)))), cls)
}
geno <- function(gr) {
  cls <- CLUSTERS[sapply(CLUSTERS, function(cl) ok("KO", cl, gr) && ok("ctr", cl, gr))]
  setNames(lapply(cls, function(cl) setNames(c(1, -1), c(cn("KO", cl, gr), cn("ctr", cl, gr)))), cls)
}
# a contrast = per-cluster terms and their weights (default: the mean over the terms)
mk <- function(terms, w = rep(1 / length(terms), length(terms))) list(terms = terms, w = w)
both <- function(g1, g2) {
  a <- within("ctr", g1, g2); b <- within("KO", g1, g2)
  if (!length(a) || !length(b)) return(mk(list()))
  mk(c(setNames(a, paste0("ctr_", names(a))), setNames(b, paste0("KO_", names(b)))),
     c(rep(0.5 / length(a), length(a)), rep(0.5 / length(b), length(b))))
}
CON <- list(alpha_vs_beta_ctr = mk(within("ctr", "alpha", "beta")), alpha_vs_beta_KO = mk(within("KO", "alpha", "beta")),
            EC_vs_beta_ctr = mk(within("ctr", "EC", "beta")), EC_vs_beta_KO = mk(within("KO", "EC", "beta")),
            EC_vs_beta_both = both("EC", "beta"), EC_KO_specific = mk(inter()),
            alpha_beta_KO_specific = mk(inter("alpha", "beta")), KO_vs_ctr_alpha = mk(geno("alpha")),
            KO_vs_ctr_beta = mk(geno("beta")), KO_vs_ctr_EC = mk(geno("EC")))
vec <- function(terms, w = rep(1, length(terms))) {
  v <- setNames(rep(0, ncol(des)), colnames(des))
  for (k in seq_along(terms)) { t <- terms[[k]]; v[names(t)] <- v[names(t)] + w[k] * t }
  v
}
test <- function(v) topTags(glmQLFTest(fit, contrast = v), n = Inf, sort.by = "none")$table

summ <- list()
for (nm in names(CON)) {
  terms <- CON[[nm]]$terms
  if (!length(terms)) { cat(nm, ": no cluster qualifies\n"); next }
  cf <- vec(terms, CON[[nm]]$w)
  r <- test(cf)
  out <- data.table(gene = rownames(r), log2FC = r$logFC, logCPM = r$logCPM, F = r$F, p = r$PValue, FDR = r$FDR)
  for (cl in names(terms)) {
    rc <- test(vec(list(terms[[cl]])))
    out[, (paste0("log2FC_", cl)) := rc$logFC][, (paste0("FDR_", cl)) := rc$FDR]
  }
  lfcs <- as.matrix(out[, paste0("log2FC_", names(terms)), with = FALSE])
  out[, call := fifelse(FDR < FDR_MAX & abs(log2FC) >= LFC, fifelse(log2FC > 0, "up", "down"), "-")]
  out[, consistent := apply(sign(lfcs), 1, function(z) length(unique(z)) == 1)]
  pos <- names(cf)[cf > 0]; neg <- names(cf)[cf < 0]
  eu <- expr(pos); ed <- expr(neg)
  out[, `:=`(logCPM_up_side = eu$lcpm, pct_up_side = eu$pct, logCPM_down_side = ed$lcpm, pct_down_side = ed$pct)]
  if (grepl("_KO_specific$", nm)) {   # any of the four genotype x group sets
    sets <- split(c(pos, neg), sub("_.*_", "_", c(pos, neg)))
    out[, expressed := Reduce(`|`, lapply(sets, function(cs) passes(expr(cs))))]
  } else out[, expressed := fifelse(log2FC > 0, passes(eu), passes(ed))]
  out[, program := fifelse(call != "-" & consistent & expressed, call, "-")]
  setorder(out, p)
  fwrite(out, file.path(od, sprintf("de_%s%s.csv", PFX, nm)))
  summ[[nm]] <- data.table(contrast = nm, clusters = paste(names(terms), collapse = ", "), up = out[call == "up", .N],
                           down = out[call == "down", .N],
                           low_expression = out[call != "-" & consistent & !expressed, .N], program_up = out[program == "up", .N],
                           program_down = out[program == "down", .N],
                           top_up = paste(head(out[program == "up"][order(-log2FC)]$gene, 12), collapse = " "),
                           top_down = paste(head(out[program == "down"][order(log2FC)]$gene, 12), collapse = " "))
}
summ <- rbindlist(summ); fwrite(summ, file.path(od, sprintf("summary%s.csv", if (SET == "all") "" else "_enp")))
options(width = 250); print(summ[, .(contrast, clusters, up, down, low_expression, program_up, program_down)])
for (i in seq_len(nrow(summ))) cat("\n", summ$contrast[i], "\n  up:  ", summ$top_up[i], "\n  down:", summ$top_down[i], "\n")
for (g in c("NKX6-1", "ARX", "PDX1", "MAFB", "ISL1", "PAX6", "NEUROD1", "TPH1", "LMX1A", "FEV")) {
  if (!file.exists(file.path(od, sprintf("de_%sKO_vs_ctr_alpha.csv", PFX)))) break
  x <- fread(file.path(od, sprintf("de_%sKO_vs_ctr_alpha.csv", PFX)))[gene == g]
  if (nrow(x)) cat(sprintf("KO_vs_ctr_alpha %-8s log2FC %6.2f FDR %.3g\n", g, x$log2FC, x$FDR))
}
