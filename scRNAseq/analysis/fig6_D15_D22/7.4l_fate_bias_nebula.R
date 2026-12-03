# Step 7.4l (part 2): genes whose expression tracks alpha / beta fate bias in the D15 progenitors, single-cell level
# (user, 2026-12-03: "can i do this at single cell level?"; "yes, write the NEBULA script"; cells: ENP2 + ENP_FEV_high,
# P(alpha) + P(beta) >= 0.05, "0.05 (as 7.4k)"). Inputs from 7.4l part 1 (fate_bias_nebula/counts.mtx.gz, genes.txt,
# cells.csv).
# (A) NEBULA negative-binomial mixed models (NBGMM, LN method) on SoupX counts, offset = cell library size, random
#     intercept per sample (replicate):
#       ctr / KO (one fit per genotype)   counts ~ bias + pseudotime + cluster
#       interaction (both genotypes)      counts ~ genotype * bias + genotype * pseudotime + cluster
#     bias = P(alpha) / (P(alpha) + P(beta)) (0 = beta, 1 = alpha); log2FC_bias = NEBULA logFC / log(2), i.e. the log2
#     change from bias 0 to bias 1; for the interaction, log2FC = KO slope - control slope. BH within each fit over the
#     genes with convergence == 1 (other codes kept in the table, not called).
#     Genes tested: detected (>= 1 count) in >= MIN_PCT of the fit's cells (interaction: in either genotype).
# (B) Per-replicate check: in each sample, Spearman correlation of log-normalised expression (log1p(count / libsize *
#     1e4)) with bias, both residualised on pseudotime + cluster (ranks regressed, partial Spearman); no smoothing.
# Call (ctr / KO): FDR < FDR_MAX, |log2FC_bias| >= LFC, convergence == 1, and rho has the NEBULA sign in both replicates
#   of the genotype; "alpha" = up with bias, "beta" = down. Interaction call: FDR < FDR_MAX, |log2FC| >= LFC,
#   convergence == 1 ("trend_changed_in_KO"). MIN_PCT / LFC / FDR_MAX follow 7.4k (10% detected, 0.5, 0.05).
# Regulators flagged from study_config/annotation/regulators.tsv (class TF / epigenetic / cofactor).
# Writes ${OUT_DIR}/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/fate_bias_nebula/ (reruns
#   overwrite): nebula_{ctr,KO,interaction}.csv, summary.csv
# EC axis (FATE=ec; user, 2026-12-03: EC regulators get a KO effect too, EC score "Percentile (A)"): the same models and
#   calls with score = ec_score (percentile of P(EC), 0 = least, 1 = most EC-fated) in place of bias, on all D15 ENP2 +
#   ENP_FEV_high cells (no S cutoff); call "EC" = up with the EC score, "non_EC" = down; interaction call as above.
#   Inputs / outputs in .../trajectory/fate_ec_nebula/ (same file names).
# Run: sbatch analysis/scripts/7.4l_fate_bias.sb   (EC axis: sbatch --export=ALL,FATE=ec analysis/scripts/7.4l_fate_bias.sb)
#   (TOOLS Rscript; nebula from ${NEBULA_LIB}, 7.4l_install_nebula.sb)
.libPaths(c(Sys.getenv("NEBULA_LIB"), .libPaths()))
suppressPackageStartupMessages({ library(nebula); library(Matrix); library(data.table) })
FATE <- Sys.getenv("FATE", "bias"); stopifnot(FATE %in% c("bias", "ec"))
SCORE <- c(bias = "bias", ec = "ec_score")[[FATE]]
LAB <- list(bias = c(up = "alpha", down = "beta"), ec = c(up = "EC", down = "non_EC"))[[FATE]]
od <- file.path(Sys.getenv("OUT_DIR"), "day_analysis", "integration_D15_D22_endocrine_alpha_beta_EC", "trajectory",
                c(bias = "fate_bias_nebula", ec = "fate_ec_nebula")[[FATE]])
MIN_PCT <- 0.10; LFC <- 0.5; FDR_MAX <- 0.05
NCORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

cnt <- as(readMM(file.path(od, "counts.mtx.gz")), "CsparseMatrix")
cells <- fread(file.path(od, "cells.csv"))
rownames(cnt) <- readLines(file.path(od, "genes.txt")); colnames(cnt) <- cells$cell
stopifnot(ncol(cnt) == nrow(cells), !anyDuplicated(rownames(cnt)))
cells[, genotype := factor(genotype, levels = c("ctr", "KO"))]
cells[, score := get(SCORE)]
cells[, cluster := factor(cluster, levels = c("ENP2", "ENP_FEV_high"))]
reg <- fread(file.path(Sys.getenv("REPO_DIR"), "study_config", "annotation", "regulators.tsv"))[, .(gene, class)]
detected <- function(idx) Matrix::rowMeans(cnt[, idx, drop = FALSE] > 0)

run_nebula <- function(idx, form, genes) {
  m <- cells[idx]
  X <- model.matrix(form, m); colnames(X) <- gsub(":", "_x_", colnames(X))
  g <- group_cell(count = cnt[genes, idx, drop = FALSE], id = m$sample, pred = X, offset = m$libsize)
  if (is.null(g)) g <- list(count = cnt[genes, idx, drop = FALSE], id = m$sample, pred = X, offset = m$libsize)
  r <- nebula(g$count, g$id, pred = g$pred, offset = g$offset, model = "NBGMM", method = "LN", ncore = NCORE)
  s <- as.data.table(r$summary)
  s[, `:=`(convergence = r$convergence, overdisp_subject = r$overdispersion$Subject,
           overdisp_cell = r$overdispersion$Cell)]
  s
}

# (B) partial Spearman per sample: rank expression and bias, regress the ranks on pseudotime + cluster, correlate
partial_rho <- function(genes) {
  out <- sapply(sort(unique(cells$sample)), function(s) {
    i <- which(cells$sample == s); m <- cells[i]
    E <- as.matrix(log1p(t(t(cnt[genes, i, drop = FALSE]) / m$libsize) * 1e4))
    R <- apply(E, 1, rank)                                   # cells x genes
    Z <- qr(model.matrix(~ pseudotime + cluster, m))
    Rr <- qr.resid(Z, R); b <- qr.resid(Z, rank(m$score))
    sd_ok <- apply(Rr, 2, sd) > 1e-8
    rho <- rep(NA_real_, length(genes)); rho[sd_ok] <- cor(Rr[, sd_ok, drop = FALSE], b)[, 1]
    rho
  })
  rownames(out) <- genes
  out
}

tidy <- function(s, term) {
  d <- s[, .(gene, log2FC = get(paste0("logFC_", term)) / log(2), se_log2FC = get(paste0("se_", term)) / log(2),
             p = get(paste0("p_", term)), convergence, overdisp_subject, overdisp_cell)]
  d[, FDR := NA_real_][convergence == 1, FDR := p.adjust(p, "BH")]
  d
}

res <- list(); summ <- list()
for (gt in c("ctr", "KO")) {
  idx <- which(cells$genotype == gt)
  genes <- names(which(detected(idx) >= MIN_PCT))
  message(sprintf("[%s] %s: %d cells, %d genes", format(Sys.time(), "%T"), gt, length(idx), length(genes)))
  d <- tidy(run_nebula(idx, ~ score + pseudotime + cluster, genes), "score")
  d[, pct_detected := detected(idx)[gene]]
  rho <- partial_rho(d$gene)
  reps <- sort(unique(cells[idx]$sample))
  for (j in seq_along(reps)) d[, (paste0("rho_", sub(".*_(rep\\d+)$", "\\1", reps[j]))) := rho[gene, reps[j]]]
  rcols <- grep("^rho_rep", names(d), value = TRUE)
  d[, reps_agree := Reduce(`&`, lapply(rcols, function(cc) !is.na(get(cc)) & sign(get(cc)) == sign(log2FC)))]
  d[, call := fifelse(convergence == 1 & !is.na(FDR) & FDR < FDR_MAX & abs(log2FC) >= LFC & reps_agree,
                      fifelse(log2FC > 0, LAB[["up"]], LAB[["down"]]), "-")]
  d <- merge(d, reg, by = "gene", all.x = TRUE)[, class := fifelse(is.na(class), "", class)]
  setorder(d, FDR, p, gene, na.last = TRUE)
  fwrite(d, file.path(od, sprintf("nebula_%s.csv", gt)))
  res[[gt]] <- d
  summ[[gt]] <- data.table(fit = gt, cells = length(idx), genes_tested = nrow(d), converged = sum(d$convergence == 1),
                           up = sum(d$call == LAB[["up"]]), down = sum(d$call == LAB[["down"]]),
                           up_regulators = sum(d$call == LAB[["up"]] & d$class != ""),
                           down_regulators = sum(d$call == LAB[["down"]] & d$class != ""))
  setnames(summ[[gt]], c("up", "down", "up_regulators", "down_regulators"),
           c(LAB, paste0(LAB, "_regulators")))
}

# interaction: does the bias slope differ in the KO
idx <- seq_len(nrow(cells))
genes <- names(which(pmax(detected(which(cells$genotype == "ctr")), detected(which(cells$genotype == "KO"))) >= MIN_PCT))
message(sprintf("[%s] interaction: %d cells, %d genes", format(Sys.time(), "%T"), length(idx), length(genes)))
d <- tidy(run_nebula(idx, ~ genotype * score + genotype * pseudotime + cluster, genes), "genotypeKO_x_score")
d[, call := fifelse(convergence == 1 & !is.na(FDR) & FDR < FDR_MAX & abs(log2FC) >= LFC, "trend_changed_in_KO", "-")]
d <- merge(d, res$ctr[, .(gene, log2FC_ctr = log2FC, FDR_ctr = FDR, call_ctr = call)], by = "gene", all.x = TRUE)
d <- merge(d, res$KO[, .(gene, log2FC_KO = log2FC, FDR_KO = FDR, call_KO = call)], by = "gene", all.x = TRUE)
d <- merge(d, reg, by = "gene", all.x = TRUE)[, class := fifelse(is.na(class), "", class)]
setorder(d, FDR, p, gene, na.last = TRUE)
fwrite(d, file.path(od, "nebula_interaction.csv"))
summ$interaction <- data.table(fit = "interaction", cells = length(idx), genes_tested = nrow(d),
                               converged = sum(d$convergence == 1), trend_changed = sum(d$call != "-"),
                               trend_changed_regulators = sum(d$call != "-" & d$class != ""))
s <- rbindlist(summ, fill = TRUE)
fwrite(s, file.path(od, "summary.csv"))
print(s)
for (f in names(res)) { cat("convergence codes,", f, ":\n"); print(table(res[[f]]$convergence)) }
cat("convergence codes, interaction:\n"); print(table(d$convergence))
