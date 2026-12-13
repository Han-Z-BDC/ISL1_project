# Figure for step 7.1m: pseudobulk profile correlation, D22 and D40 (Fig. 4j,k). Runs locally (R, ggplot2).
# Inputs (copied from Alpine, git-ignored): reports/ec_similarity/corr_{day}.csv (7.1m)
# Output (git-ignored) in plot/D22D40/: ec_corr_{day}.pdf   pseudobulk correlation (sample x label, gene-centred logCPM
#   on the day's variable genes), endocrine labels, ordered by label then genotype
# Usage (from scRNAseq/): Rscript ../figures/Figure4/scRNAseq/fig_ec_similarity.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
# output folder: plot/D22D40 (user, 2026-11-22: D22 / D40 figures in their own subfolder); override with PLOT_DIR
PLOT <- Sys.getenv("PLOT_DIR", "plot/D22D40"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
D <- "reports/ec_similarity"
pal <- fread("study_config/annotation/label_colours.tsv"); pal <- setNames(pal$colour, pal$label)
ENDO <- c("SC_alpha", "SC_beta", "SC_delta", "SC_delta_GHRL", "GHRL+", "ENP", "SC_EC1", "SC_EC2")   # SC_delta_GHRL = D40 (2026-11-22)
th <- theme_classic(base_size = 8) + theme(plot.title = element_text(face = "bold"),
                                           strip.background = element_blank(), strip.text = element_text(face = "bold"))
days <- c("D22", "D40")

# 1. correlation heatmaps
for (d in days) {
  c <- fread(file.path(D, sprintf("corr_%s.csv", d))); m <- as.matrix(c[, -1]); rownames(m) <- c$pb
  info <- data.table(pb = rownames(m))   # "<label> <genotype> <rep>"; labels may contain spaces
  info[, `:=`(label = sub(" \\S+ \\S+$", "", pb), geno = sub("^.* (\\S+) \\S+$", "\\1", pb), rep = sub("^.* ", "", pb))]
  # GHRL+ (D22, 1 control pseudobulk) left out of the heatmap (user, 2026-11-22); the correlations themselves are
  # unchanged (7.1m centres each gene over all of the day's pseudobulks, incl. the non-endocrine ones not shown)
  info <- info[label %in% setdiff(ENDO, "GHRL+")][, label := factor(label, intersect(names(pal), ENDO))]
  setorder(info, label, geno, rep)
  info[, name := sprintf("%s %s %s", label, ifelse(geno == "KO", "KO", "ctr"), rep)]
  x <- as.data.table(as.table(m[info$pb, info$pb]))
  setnames(x, c("a", "b", "r"))
  x[, a := factor(info$name[match(a, info$pb)], info$name)][, b := factor(info$name[match(b, info$pb)], rev(info$name))]
  p <- ggplot(x, aes(a, b, fill = r)) + geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 1.7) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "Pearson r") +
    coord_fixed() + labs(x = NULL, y = NULL, title = sprintf("%s: pseudobulk profile correlation", d)) +
    th + theme(axis.text.x = element_text(angle = 60, hjust = 1), axis.line = element_blank(),
               axis.ticks = element_blank())
  n <- nrow(info)
  ggsave(file.path(PLOT, sprintf("ec_corr_%s.pdf", d)), p, width = 1.9 + 0.24 * n, height = 1.2 + 0.24 * n,
         useDingbats = FALSE)
}

cat("wrote plot/D22D40/ec_corr_*.pdf\n")
