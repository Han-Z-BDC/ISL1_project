# Step 7.1o (edgeR): D22 KO EC vs control EC vs control beta (after 7.1m).
#
# One edgeR QL model of the D22 replicate pseudobulks (7.1m, SoupX counts summed per sample x label, >= 20 cells):
#   groups ctr_EC1, ctr_EC2, ctr_beta, KO_EC1, KO_EC2; design ~ 0 + group + ctr_rep2 + KO_rep2 (replicate effect within
#   genotype); filterByExpr (group), TMM, estimateDisp, glmQLFit robust; call = FDR < 0.05 and |log2FC| >= 0.5.
#   Contrasts: KO_EC1 - ctr_EC1, KO_EC2 - ctr_EC2; reference ctr_beta - ctr_EC1, ctr_beta - ctr_EC2.
# Beta axis (per EC type k): genes with FDR < 0.05 and |log2FC| >= 1 in ctr_beta - ctr_ECk, INS left out. Shift of KO ECk
#   toward beta = least-squares slope (through 0) of log2FC(KO_ECk - ctr_ECk) on log2FC(ctr_beta - ctr_ECk) over the axis
#   genes (0 = like control EC, 1 = like control beta), Spearman r, and the quadrant of each axis gene by its KO call.
# Score genes (7.1o_ec_beta_cells.py): beta-high / EC-high in both EC types (log2FC >= 1 / <= -1 vs EC1 and vs EC2,
#   FDR < 0.05), INS left out, expressed in the higher group (mean logCPM >= 3.5 over its pseudobulks and SoupX count
#   > 0 in >= 10% of its cells, 7.1m pb_detected_D22.csv.gz; higher group = control beta for beta-high, control EC1 +
#   EC2 for EC-high), top 100 each by the smaller |log2FC|.
# Writes ${OUT_DIR}/day_analysis/ec_beta_D22/ (reruns overwrite): de_{contrast}.csv, de_wide.csv, summary.csv,
#   beta_shift.csv, quadrants.csv, score_genes.csv
# Run: sbatch ../figures/Figure4/scRNAseq/7.1o_ec_beta.sb
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
da <- file.path(Sys.getenv("OUT_DIR"), "day_analysis"); od <- file.path(da, "ec_beta_D22")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
MIN_CELLS <- 20; LFC <- 0.5; AXIS_LFC <- 1; N_SCORE <- 100; EXPR_LOGCPM <- 3.5; EXPR_PCT <- 0.1

cnt <- fread(file.path(da, "ec_similarity", "pb_counts_D22.csv.gz"))
genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
s <- fread(file.path(da, "ec_similarity", "pb_samples_D22.csv"))[match(colnames(m), pb)]
s[, grp := paste(genotype, sub("^SC_", "", label), sep = "_")]
keep <- s$cells >= MIN_CELLS & s$grp %in% c("ctr_EC1", "ctr_EC2", "ctr_beta", "KO_EC1", "KO_EC2")
s <- s[keep]; m <- m[, keep]
print(s[, .(pb, cells, grp)])
grp <- factor(s$grp, levels = c("ctr_EC1", "ctr_EC2", "ctr_beta", "KO_EC1", "KO_EC2"))
rep2 <- grepl("rep2$", s$sample)
des <- cbind(model.matrix(~ 0 + grp), ctr_rep2 = as.numeric(rep2 & s$genotype == "ctr"),
             KO_rep2 = as.numeric(rep2 & s$genotype == "KO"))
colnames(des) <- sub("^grp", "", colnames(des))
stopifnot(qr(des)$rank == ncol(des))
y <- DGEList(m, group = grp)
y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y); y <- estimateDisp(y, des)
fit <- glmQLFit(y, des, robust = TRUE)
cat("genes tested:", nrow(y), "\n")
CON <- c(KO_EC1_vs_ctr_EC1 = "KO_EC1 - ctr_EC1", KO_EC2_vs_ctr_EC2 = "KO_EC2 - ctr_EC2",
         ctr_beta_vs_ctr_EC1 = "ctr_beta - ctr_EC1", ctr_beta_vs_ctr_EC2 = "ctr_beta - ctr_EC2")
wide <- data.table(gene = rownames(y)); summ <- list()
for (cn in names(CON)) {
  r <- topTags(glmQLFTest(fit, contrast = makeContrasts(contrasts = CON[[cn]], levels = des)), n = Inf, sort.by = "none")$table
  r <- data.table(gene = rownames(r), r); r[, call := FDR < 0.05 & abs(logFC) >= LFC]
  fwrite(r[order(PValue)], file.path(od, sprintf("de_%s.csv", cn)))
  wide[, (paste0("lfc_", cn)) := r$logFC][, (paste0("FDR_", cn)) := r$FDR]
  summ[[cn]] <- data.table(contrast = cn, up = sum(r$call & r$logFC > 0), down = sum(r$call & r$logFC < 0))
}
wide[, logCPM := aveLogCPM(y)]
fwrite(wide, file.path(od, "de_wide.csv"))
summ <- rbindlist(summ); print(summ); fwrite(summ, file.path(od, "summary.csv"))

# beta axis, shift, quadrants per EC type
sh <- list(); qd <- list()
for (k in c("EC1", "EC2")) {
  ax <- wide[get(paste0("FDR_ctr_beta_vs_ctr_", k)) < 0.05 & abs(get(paste0("lfc_ctr_beta_vs_ctr_", k))) >= AXIS_LFC &
             gene != "INS"]
  xa <- ax[[paste0("lfc_ctr_beta_vs_ctr_", k)]]; ya <- ax[[sprintf("lfc_KO_%s_vs_ctr_%s", k, k)]]
  fa <- ax[[sprintf("FDR_KO_%s_vs_ctr_%s", k, k)]]
  called <- fa < 0.05 & abs(ya) >= LFC
  sh[[k]] <- data.table(ec = k, axis_genes = nrow(ax), beta_high = sum(xa > 0), EC_high = sum(xa < 0),
                        slope = sum(xa * ya) / sum(xa^2), spearman = cor(xa, ya, method = "spearman"),
                        slope_called_only = if (any(called)) sum(xa[called] * ya[called]) / sum(xa[called]^2) else NA)
  qd[[k]] <- ax[, .(ec = k, gene, beta_vs_EC = xa, KO_vs_ctr_EC = ya, FDR_KO = fa, called,
                    quadrant = fifelse(!called, "not changed in KO",
                      fifelse(xa > 0 & ya > 0, "beta-high, up in KO EC",
                      fifelse(xa > 0 & ya < 0, "beta-high, down in KO EC (check ambient)",
                      fifelse(xa < 0 & ya < 0, "EC-high, down in KO EC", "EC-high, up in KO EC")))))]
}
sh <- rbindlist(sh); qd <- rbindlist(qd)
print(sh); print(qd[, .N, by = .(ec, quadrant)][order(ec, quadrant)])
fwrite(sh, file.path(od, "beta_shift.csv")); fwrite(qd, file.path(od, "quadrants.csv"))

# score genes: expression in the higher group = mean logCPM over its pseudobulks, fraction of its cells detected
lc <- cpm(y, log = TRUE, prior.count = 1)
det <- fread(file.path(da, "ec_similarity", "pb_detected_D22.csv.gz"))
dm <- as.matrix(det[, -1]); rownames(dm) <- det[[1]]; dm <- dm[rownames(y), s$pb, drop = FALSE]
stopifnot(identical(colnames(lc), s$pb))
expressed <- function(groups) { i <- which(s$grp %in% groups)
  rowMeans(lc[, i, drop = FALSE]) >= EXPR_LOGCPM & rowSums(dm[, i, drop = FALSE]) / sum(s$cells[i]) >= EXPR_PCT }
wide[, `:=`(expr_beta = expressed("ctr_beta"), expr_EC = expressed(c("ctr_EC1", "ctr_EC2")))]
b <- wide[gene != "INS" & FDR_ctr_beta_vs_ctr_EC1 < 0.05 & FDR_ctr_beta_vs_ctr_EC2 < 0.05]
b[, m1 := pmin(lfc_ctr_beta_vs_ctr_EC1, lfc_ctr_beta_vs_ctr_EC2)][, m2 := pmax(lfc_ctr_beta_vs_ctr_EC1, lfc_ctr_beta_vs_ctr_EC2)]
cat("beta-high:", b[m1 >= AXIS_LFC, .N], "| expressed:", b[m1 >= AXIS_LFC & expr_beta, .N],
    "| EC-high:", b[m2 <= -AXIS_LFC, .N], "| expressed:", b[m2 <= -AXIS_LFC & expr_EC, .N], "\n")
bh <- b[m1 >= AXIS_LFC & expr_beta][order(-m1)][seq_len(min(.N, N_SCORE))]
eh <- b[m2 <= -AXIS_LFC & expr_EC][order(m2)][seq_len(min(.N, N_SCORE))]
sg <- rbind(bh[, .(set = "beta", gene, min_abs_lfc = m1)], eh[, .(set = "EC", gene, min_abs_lfc = -m2)])
fwrite(sg, file.path(od, "score_genes.csv"))
cat("score genes: beta", nrow(bh), "| EC", nrow(eh), "\n")
