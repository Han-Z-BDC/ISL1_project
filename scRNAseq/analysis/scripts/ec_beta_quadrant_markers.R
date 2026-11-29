# D22 EC vs beta quadrant plot (fig_ec_beta.R, 7.1o): which coloured genes (KO EC vs control EC FDR < 0.05,
# |log2FC| >= 0.5, on the beta axis) are beta, alpha or EC marker / identity genes (user, 2026-11-29: "Any genes within
# those are beta, alpha or EC marker/identity genes"; both a curated list and markers from our own control cells).
# Markers, two layers:
#   curated  literature SC-islet / human islet identity genes (beta, alpha, EC); pan-endocrine genes (ISL1, NEUROD1,
#            PAX6, NKX2-2, CHGA, ...) kept as their own class, not identity
#   data     D22 control pseudobulks (reports/ec_similarity/pb_counts_D22.csv.gz, >= 20 cells), edgeR QL, design
#            ~ type + replicate, control endocrine types only (SC_beta, SC_alpha, SC_EC1, SC_EC2, SC_delta, GHRL+, ENP);
#            a marker is up (log2FC >= 1, FDR < 0.05) against EVERY other endocrine type; EC = EC1 or EC2 passing against
#            all non-EC types
# Inputs (copied from Alpine, git-ignored): reports/ec_beta_D22/quadrants.csv, reports/ec_similarity/pb_counts_D22.csv.gz,
#   pb_samples_D22.csv
# Output (git-ignored): reports/ec_beta_D22/quadrant_identity_genes.csv (coloured genes that are markers),
#   quadrant_identity_summary.csv (markers per class per quadrant), data_markers_D22.csv (the data-driven marker table)
# Usage (from scRNAseq/): Rscript analysis/scripts/ec_beta_quadrant_markers.R
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
D <- "reports/ec_beta_D22"
CUR <- list(
  beta  = c("INS", "IAPP", "PDX1", "NKX6-1", "MAFA", "G6PC2", "PCSK1", "ERO1B", "HADH", "GCK", "ABCC8", "SLC30A8",
            "ADCYAP1", "NPTX2", "DLK1", "SIX2", "SIX3", "PFKFB2", "GJD2", "SYT13", "ENTPD3", "RBP4", "PIR", "MEG3"),
  alpha = c("GCG", "ARX", "IRX1", "IRX2", "TTR", "CRYBA2", "GC", "DPP4", "FAP", "PTPRT", "LOXL4", "TM4SF4", "MAFB",
            "POU3F4", "PCSK2", "KCTD12", "SMARCA1"),
  EC    = c("TPH1", "SLC18A1", "DDC", "FEV", "LMX1A", "TAC1", "ADRA2A", "GCH1", "CES1", "VTN", "SCGN", "NTS"),
  pan_endocrine = c("ISL1", "NEUROD1", "PAX6", "NKX2-2", "CHGA", "CHGB", "SCG2", "SCG3", "SCG5", "INSM1", "RFX6",
                    "PCSK1N", "SYP"))
cur <- data.table(gene = unlist(CUR), class = rep(names(CUR), lengths(CUR)))

# ---- data-driven markers from the control endocrine pseudobulks
cnt <- fread("reports/ec_similarity/pb_counts_D22.csv.gz"); gn <- cnt[[1]]; cm <- as.matrix(cnt[, -1]); rownames(cm) <- gn
ps <- fread("reports/ec_similarity/pb_samples_D22.csv")[match(colnames(cm), pb)]
TYPES <- c("SC_beta", "SC_alpha", "SC_EC1", "SC_EC2", "SC_delta", "GHRL+", "ENP")
k <- ps$genotype == "ctr" & ps$label %in% TYPES & ps$cells >= 20
ps <- ps[k]; cm <- cm[, k]
cat("control pseudobulks used:\n"); print(ps[, .(label, sample, cells)])
ty <- factor(make.names(ps$label)); rep_ <- factor(ps$sample)
y <- DGEList(cm); y <- y[filterByExpr(y, group = ty), , keep.lib.sizes = FALSE]; y <- calcNormFactors(y)
des <- model.matrix(~ 0 + ty + rep_); colnames(des) <- sub("^ty", "", colnames(des))
fit <- glmQLFit(estimateDisp(y, des), des)
lv <- levels(ty)
pair <- function(a, b) {
  ct <- numeric(ncol(des)); names(ct) <- colnames(des); ct[a] <- 1; ct[b] <- -1
  tt <- topTags(glmQLFTest(fit, contrast = ct), n = Inf)$table
  data.table(gene = rownames(tt), lfc = tt$logFC, FDR = tt$FDR)
}
spec <- function(a, others) {   # min log2FC and max FDR of a vs each of the others
  r <- rbindlist(lapply(others, function(b) pair(a, b)[, vs := b]))
  r[, .(min_lfc = min(lfc), max_FDR = max(FDR)), by = gene][, type := a]
}
nonEC <- setdiff(lv, c("SC_EC1", "SC_EC2"))
dm <- rbind(spec("SC_beta", setdiff(lv, "SC_beta")), spec("SC_alpha", setdiff(lv, "SC_alpha")),
            spec("SC_EC1", nonEC), spec("SC_EC2", nonEC))
dm[, marker := min_lfc >= 1 & max_FDR < 0.05]
dm[, class := c(SC_beta = "beta", SC_alpha = "alpha", SC_EC1 = "EC", SC_EC2 = "EC")[type]]
fwrite(dm[marker == TRUE][order(class, -min_lfc)], file.path(D, "data_markers_D22.csv"))
dmk <- dm[marker == TRUE, .(min_lfc = max(min_lfc), data_type = paste(sort(unique(sub("SC_", "", type))), collapse = "+")),
          by = .(gene, class)]
cat("\ndata-driven markers per class:\n"); print(dmk[, .N, by = class])

# ---- cross with the coloured quadrant genes
q <- fread(file.path(D, "quadrants.csv"))[quadrant != "not changed in KO"]
mk <- merge(cur[, .(gene, class, curated = TRUE)], dmk[, .(gene, class, data = TRUE, data_min_lfc = min_lfc, data_type)],
            by = c("gene", "class"), all = TRUE)
mk[is.na(curated), curated := FALSE]; mk[is.na(data), data := FALSE]
mk[, source := fifelse(curated & data, "both", fifelse(curated, "curated", "data"))]
x <- merge(q, mk, by = "gene")
QL <- c("beta-high, up in KO EC", "beta-high, down in KO EC (check ambient)", "EC-high, down in KO EC", "EC-high, up in KO EC")
x[, quadrant := factor(quadrant, QL)][, class := factor(class, c("beta", "alpha", "EC", "pan_endocrine"))]
x <- x[order(ec, class, quadrant, -abs(KO_vs_ctr_EC))]
out <- x[, .(ec, class, gene, quadrant, beta_vs_EC = round(beta_vs_EC, 2), KO_vs_ctr_EC = round(KO_vs_ctr_EC, 2),
             FDR_KO = signif(FDR_KO, 2), source, data_type, data_min_lfc = round(data_min_lfc, 2))]
fwrite(out, file.path(D, "quadrant_identity_genes.csv"))
sm <- dcast(x, ec + class ~ quadrant, value.var = "gene", fun.aggregate = length, drop = FALSE)
sm <- merge(sm, q[, .(coloured_genes = .N), by = ec], by = "ec")
fwrite(sm, file.path(D, "quadrant_identity_summary.csv"))
cat("\ncoloured genes per EC type:\n"); print(q[, .N, by = .(ec, quadrant)][order(ec, quadrant)])
cat("\nmarkers per class x quadrant:\n"); print(sm)
cat("\n"); for (e in c("EC1", "EC2")) for (cl in levels(x$class)) for (qq in QL) {
  g <- out[ec == e & class == cl & quadrant == qq]
  if (nrow(g)) cat(sprintf("%s | %s | %s (%d): %s\n", e, cl, qq, nrow(g),
                           paste(sprintf("%s%s", g$gene, c(both = "**", curated = "*", data = "")[g$source]), collapse = ", ")))
}
cat("(** curated + data, * curated only, none = data only)\n")
