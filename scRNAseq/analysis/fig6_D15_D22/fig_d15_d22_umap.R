# Figure: the D15 + D22 scVI UMAP (step 7.2, alpha_beta_EC subset) in four colourings (user, 2026-12-01: "I will only
# use the scVI UMAP, 4 of them in your html, can you make pdf and then png of UMAP cores"): stage, genotype, D22 labels
# (D15 cells grey) and D15 labels (D22 cells grey), as the scVI row of the 7.2d overview; plus all labels (user,
# 2026-12-02: the D15 and D22 label panels put into one UMAP, every cell in its own day's label colour, random order).
# Style as fig_umap_labels.R: no labels on the UMAP (legend only, with cell numbers), every plotting region a square of
# PANEL_CM, equal x / y scales (the data range centred in the square), cells drawn in a fixed random order (seed 1234).
# Colours: stage and genotype as the 7.2d report (D15 #e08214, D22 #5e3c99); genotype control #1b7837, KO #762a83 (as panel D); labels from
# study_config/annotation/label_colours.tsv (the finalized D15 endocrine and D22 colours), legend in lineage order.
# Inputs: ${INT_DIR}/umap_scvi.csv and cells.tsv (default out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC).
# Outputs in ${PLOT_DIR} (default plot/D15_D22; git-ignored):
#   umap_D15_D22_scvi_{stage,genotype,D22_labels,D15_labels,all_labels}.pdf   one panel each, PANEL_CM square, legend
#   umap_core/umap_D15_D22_scvi_{...}.png                           the plotting square only, PANEL_CM at PNG_DPI
# Usage (from scRNAseq/ or the fig_regen folder): Rscript analysis/fig6_D15_D22/fig_d15_d22_umap.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(grid) })
INT <- Sys.getenv("INT_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22"); dir.create(file.path(PLOT, "umap_core"), showWarnings = FALSE, recursive = TRUE)
PANEL_CM <- 6; POINT_SIZE <- 0.6; GREY <- "#e3e3e3"; SEED <- 1234; PNG_DPI <- 600
STAGE_COL <- c(D15 = "#e08214", D22 = "#5e3c99")
GENO_COL <- c(Control = "#1b7837", `ISL1 KO` = "#762a83")   # control green, KO purple, as panel D (user, 2026-12-02)
D15_ORDER <- c("ENP1", "ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1", "pre_beta2", "pre_alpha_KO", "pre_alpha")
D22_ORDER <- c("SC_beta", "SC_alpha", "SC_EC1", "SC_EC2")
pal <- fread("study_config/annotation/label_colours.tsv"); pal <- setNames(pal$colour, pal$label)
stopifnot(all(c(D15_ORDER, D22_ORDER) %in% names(pal)))
n_fmt <- function(n) trimws(format(as.integer(n), big.mark = ","))

u <- fread(file.path(INT, "umap_scvi.csv")); setnames(u, 1, "barcode")
ce <- fread(file.path(INT, "cells.tsv"))
x <- merge(ce[, .(barcode, stage, genotype, label)], u, by = "barcode")
stopifnot(nrow(x) == nrow(u), nrow(x) == nrow(ce))
x[, `:=`(geno = fifelse(genotype == "ctr", "Control", "ISL1 KO"), lab = sub("^D15 ", "", label))]
stopifnot(all(x[stage == "D15", lab] %in% D15_ORDER), all(x[stage == "D22", lab] %in% D22_ORDER))
set.seed(SEED); x <- x[sample(.N)]
cat("cells:", nrow(x), "| D15", x[stage == "D15", .N], "| D22", x[stage == "D22", .N], "\n")

half <- max(diff(range(x$UMAP1)), diff(range(x$UMAP2))) / 2 * 1.08
cx <- mean(range(x$UMAP1)); cy <- mean(range(x$UMAP2))
base <- list(scale_x_continuous(limits = cx + c(-half, half), expand = c(0, 0)),
             scale_y_continuous(limits = cy + c(-half, half), expand = c(0, 0)), coord_fixed(),
             guides(colour = guide_legend(override.aes = list(size = 2.5))),
             theme_classic(base_size = 8),
             theme(axis.text = element_blank(), axis.ticks = element_blank(), plot.title = element_text(face = "bold"),
                   legend.key.height = unit(0.32, "cm"), legend.key.width = unit(0.3, "cm"), plot.margin = margin(4, 4, 4, 4)))
labs_n <- function(v, lv) { n <- table(factor(v, lv)); setNames(sprintf("%s (%s)", lv, n_fmt(n)), lv) }

save_fixed <- function(p, f) {
  g <- ggplotGrob(p); pp <- g$layout[grepl("^panel", g$layout$name), ]
  for (i in unique(pp$l)) g$widths[i] <- unit(PANEL_CM, "cm")
  for (i in unique(pp$t)) g$heights[i] <- unit(PANEL_CM, "cm")
  w <- convertWidth(sum(g$widths), "in", valueOnly = TRUE); h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  pdf(f, width = w, height = h, useDingbats = FALSE); grid.draw(g); invisible(dev.off())
  cat(sprintf("%s: page %.2f x %.2f in\n", f, w, h))
}
core_png <- function(p, f)
  ggsave(f, p + labs(title = NULL) + theme_void() + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0)),
         width = PANEL_CM, height = PANEL_CM, units = "cm", dpi = PNG_DPI, bg = "white")
out <- function(p, nm) {
  save_fixed(p, file.path(PLOT, sprintf("umap_D15_D22_scvi_%s.pdf", nm)))
  core_png(p, file.path(PLOT, "umap_core", sprintf("umap_D15_D22_scvi_%s.png", nm)))
}

# 1 stage
x[, stage_f := factor(stage, names(STAGE_COL))]
p <- ggplot(x, aes(UMAP1, UMAP2, colour = stage_f)) + geom_point(size = POINT_SIZE, stroke = 0) +
  scale_colour_manual(values = STAGE_COL, labels = labs_n(x$stage, names(STAGE_COL)), name = NULL) +
  labs(title = sprintf("D15 + D22, scVI (%s cells): stage", n_fmt(nrow(x)))) + base
out(p, "stage")
# 2 genotype
x[, geno_f := factor(geno, names(GENO_COL))]
p <- ggplot(x, aes(UMAP1, UMAP2, colour = geno_f)) + geom_point(size = POINT_SIZE, stroke = 0) +
  scale_colour_manual(values = GENO_COL, labels = labs_n(x$geno, names(GENO_COL)), name = NULL) +
  labs(title = "Genotype") + base
out(p, "genotype")
# 3 D22 labels, D15 grey
d22 <- x[stage == "D22"][, f := factor(lab, D22_ORDER)]
p <- ggplot(x, aes(UMAP1, UMAP2)) + geom_point(data = x[stage == "D15"], colour = GREY, size = POINT_SIZE, stroke = 0) +
  geom_point(data = d22, aes(colour = f), size = POINT_SIZE, stroke = 0) +
  scale_colour_manual(values = pal[D22_ORDER], labels = labs_n(d22$lab, D22_ORDER), name = "D22 (D15 grey)") +
  labs(title = "D22 labels") + base
out(p, "D22_labels")
# 4 D15 labels, D22 grey
d15 <- x[stage == "D15"][, f := factor(lab, D15_ORDER)]
p <- ggplot(x, aes(UMAP1, UMAP2)) + geom_point(data = x[stage == "D22"], colour = GREY, size = POINT_SIZE, stroke = 0) +
  geom_point(data = d15, aes(colour = f), size = POINT_SIZE, stroke = 0) +
  scale_colour_manual(values = pal[D15_ORDER], labels = labs_n(d15$lab, D15_ORDER), name = "D15 (D22 grey)") +
  labs(title = "D15 labels") + base
out(p, "D15_labels")
# 5 all labels: D15 cells by D15 label, D22 cells by D22 label, drawn in the shared random order
ALL_ORDER <- c(D15_ORDER, D22_ORDER)
x[, f_all := factor(lab, ALL_ORDER)]
p <- ggplot(x, aes(UMAP1, UMAP2, colour = f_all)) + geom_point(size = POINT_SIZE, stroke = 0) +
  scale_colour_manual(values = pal[ALL_ORDER], labels = labs_n(x$lab, ALL_ORDER), name = NULL) +
  labs(title = "D15 + D22 labels") + base
out(p, "all_labels")
cat("wrote", PLOT, "\n")
