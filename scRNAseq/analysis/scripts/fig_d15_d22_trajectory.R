# Figures: D15 + D22 Slingshot trajectory (step 7.4a on the scVI latent, alpha_beta_EC subset) on the scVI UMAP, as the
# D15 figures 1 and 2 of fig_d15_trajectory.R (user, 2026-12-01: "I need a slingshot trajectory UMAP and a lineage tree
# plot like what we did for D15"; nothing rerun).
# Style as fig_d15_trajectory.R / fig_d15_d22_umap.R: fixed square UMAP panels (PANEL_CM, equal scales; limits cover the
# cells and the curves, so the square is slightly larger than in fig_d15_d22_umap.R), label colours
# from study_config/annotation/label_colours.tsv in lineage order, control | KO with the other genotype grey.
# Inputs: ${INT_DIR}/umap_scvi.csv, cells.tsv, trajectory/slingshot_scvi_{lineages,curves_2d}.csv
#   (default out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC)
# Outputs in ${PLOT_DIR} (default plot/D15_D22/trajectory; git-ignored):
#   slingshot_umap.pdf       lineage curves (arrows) on the scVI UMAP, cells by label, control | KO
#   slingshot_umap_all.pdf   the same, all cells on one panel
#   lineage_tree.pdf         labels at their UMAP medians (size = cells), edges along the Slingshot paths, arrows
#   png/ UMAP cores (plotting square only, curves / arrows kept, PANEL_CM at PNG_DPI): slingshot_umap_{ctr,KO,all},
#     lineage_tree
# Usage (from scRNAseq/ or the fig_regen folder): Rscript analysis/scripts/fig_d15_d22_trajectory.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(grid) })
INT <- Sys.getenv("INT_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/trajectory"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
PNG <- file.path(PLOT, "png"); dir.create(PNG, showWarnings = FALSE)
PANEL_CM <- 6; POINT_SIZE <- 0.6; GREY <- "#e3e3e3"; TREE_BG <- "#d0d0d0"; SEED <- 1234; PNG_DPI <- 600
GENO <- c(ctr = "Control", KO = "ISL1 KO")
ORDER <- c("ENP1", "ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1", "pre_beta2", "pre_alpha_KO", "pre_alpha",
           "SC_beta", "SC_alpha", "SC_EC1", "SC_EC2")
END_NAME <- c(SC_beta = "beta", SC_alpha = "alpha", SC_EC1 = "EC1", SC_EC2 = "EC2")
pal <- fread("study_config/annotation/label_colours.tsv"); pal <- setNames(pal$colour, pal$label)
stopifnot(all(ORDER %in% names(pal)))
n_fmt <- function(n) trimws(format(as.integer(n), big.mark = ","))

# ---- cells (labels without the "D15 " prefix: the D15 and D22 label names do not overlap)
u <- fread(file.path(INT, "umap_scvi.csv")); setnames(u, 1, "barcode")
ce <- fread(file.path(INT, "cells.tsv"))
x <- merge(ce[, .(barcode, genotype, label = sub("^D15 ", "", label))], u, by = "barcode")
stopifnot(nrow(x) == nrow(u), all(x$label %in% ORDER))
x[, label := factor(label, levels = ORDER)]
set.seed(SEED); x <- x[sample(.N)]
ng <- x[, .N, by = genotype]; FL <- setNames(sprintf("%s (%s cells)", GENO[ng$genotype], n_fmt(ng$N)), ng$genotype)
x[, panel := factor(FL[genotype], levels = FL[names(GENO)])]
bg <- x[, .(UMAP1, UMAP2, panel = factor(FL[setdiff(names(GENO), genotype)], levels = levels(x$panel))), by = genotype]

umap_theme_fn <- function() list(
  scale_x_continuous(limits = cx + c(-half, half), expand = c(0, 0)),
  scale_y_continuous(limits = cy + c(-half, half), expand = c(0, 0)), coord_fixed(), theme_classic(base_size = 8),
  theme(axis.text = element_blank(), axis.ticks = element_blank(), plot.title = element_text(face = "bold"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8, hjust = 0),
        legend.key.height = unit(0.32, "cm"), legend.key.width = unit(0.3, "cm"), plot.margin = margin(4, 4, 4, 4),
        panel.spacing = unit(0.4, "cm")))
nt <- table(x$label)
label_scale <- function() list(
  scale_colour_manual(values = pal[ORDER], name = NULL, labels = function(b) sprintf("%s (%s)", b, n_fmt(nt[b]))),
  guides(colour = guide_legend(override.aes = list(size = 2.5))))
save_fixed <- function(p, f) {
  g <- ggplotGrob(p); pp <- g$layout[grepl("^panel", g$layout$name), ]
  for (i in unique(pp$l)) g$widths[i] <- unit(PANEL_CM, "cm")
  for (i in unique(pp$t)) g$heights[i] <- unit(PANEL_CM, "cm")
  w <- convertWidth(sum(g$widths), "in", valueOnly = TRUE); h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  pdf(f, width = w, height = h, useDingbats = FALSE); grid.draw(g); invisible(dev.off())
  cat(sprintf("%s: page %.2f x %.2f in, %d panel(s)\n", f, w, h, nrow(pp)))
}
core_png <- function(layers, f) {
  p <- ggplot() + layers + umap_theme + theme_void() + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
  ggsave(f, p, width = PANEL_CM, height = PANEL_CM, units = "cm", dpi = PNG_DPI, bg = "white")
}

# ---- Slingshot (7.4a)
ln <- fread(file.path(INT, "trajectory", "slingshot_scvi_lineages.csv"))
paths <- setNames(lapply(strsplit(ln$clusters, " -> "), function(p) sub("^D15 ", "", p)), ln$lineage)
lend <- sapply(paths, function(p) p[length(p)]); stopifnot(all(lend %in% names(END_NAME)))
cv <- fread(file.path(INT, "trajectory", "slingshot_scvi_curves_2d.csv"))
stopifnot(nrow(cv) > 0, setequal(unique(cv$lineage), names(paths)))
# square limits over the cells AND the curves (the beta curve extends past the cells; user's figures keep every curve)
X <- c(x$UMAP1, cv$UMAP1); Y <- c(x$UMAP2, cv$UMAP2)
half <- max(diff(range(X)), diff(range(Y))) / 2 * 1.08
cx <- mean(range(X)); cy <- mean(range(Y))
umap_theme <- umap_theme_fn()
print(data.table(lineage = names(paths), path = sapply(paths, paste, collapse = " -> ")))
curve_layer <- function() geom_path(data = cv, aes(UMAP1, UMAP2, group = lineage), colour = "black", linewidth = 0.55,
                                    arrow = arrow(length = unit(0.12, "cm"), type = "closed"))
cend <- cv[, .SD[.N], by = lineage][, name := END_NAME[lend[lineage]]]
end_labels <- function() geom_label(data = cend, aes(UMAP1, UMAP2, label = name), size = 2.2, label.size = 0,
                                    label.padding = unit(0.06, "lines"), fill = "white", alpha = 0.85, nudge_y = 0.35)

# 1. curves on the UMAP, control | KO
p <- ggplot(x, aes(UMAP1, UMAP2)) +
  geom_point(data = bg, colour = GREY, size = POINT_SIZE, stroke = 0) +
  geom_point(aes(colour = label), size = POINT_SIZE, stroke = 0) +
  curve_layer() + end_labels() + facet_wrap(~panel, nrow = 1) + label_scale() + umap_theme +
  labs(title = "D15 + D22 (scVI): Slingshot lineages (start D15 ENP1, fixed ends)")
save_fixed(p, file.path(PLOT, "slingshot_umap.pdf"))
for (gt in names(GENO)) core_png(list(
  geom_point(data = x[genotype != gt], aes(UMAP1, UMAP2), colour = GREY, size = POINT_SIZE, stroke = 0),
  geom_point(data = x[genotype == gt], aes(UMAP1, UMAP2, colour = label), size = POINT_SIZE, stroke = 0),
  curve_layer(), scale_colour_manual(values = pal)), file.path(PNG, sprintf("slingshot_umap_%s.png", gt)))
# 1b. all cells together
p <- ggplot(x, aes(UMAP1, UMAP2)) + geom_point(aes(colour = label), size = POINT_SIZE, stroke = 0) +
  curve_layer() + end_labels() + label_scale() + umap_theme +
  labs(title = sprintf("D15 + D22 (scVI): Slingshot lineages, all cells (%s)", n_fmt(nrow(x))))
save_fixed(p, file.path(PLOT, "slingshot_umap_all.pdf"))
core_png(list(geom_point(data = x, aes(UMAP1, UMAP2, colour = label), size = POINT_SIZE, stroke = 0),
              curve_layer(), scale_colour_manual(values = pal)), file.path(PNG, "slingshot_umap_all.png"))

# 2. lineage tree: labels at their UMAP medians, edges along the Slingshot paths
cen <- x[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), n = .N), by = label]
ed <- unique(rbindlist(lapply(paths, function(p) data.table(from = head(p, -1), to = p[-1]))))
ed <- merge(merge(ed, cen[, .(from = label, x0 = UMAP1, y0 = UMAP2)], by = "from"),
            cen[, .(to = label, x1 = UMAP1, y1 = UMAP2)], by = "to")
ed[, `:=`(x1s = x0 + 0.82 * (x1 - x0), y1s = y0 + 0.82 * (y1 - y0))]
print(ed[, .(from, to)])
node <- function() geom_point(data = cen, aes(UMAP1, UMAP2, fill = label, size = n), shape = 21, colour = "white", stroke = 0.8)
edges <- function() geom_segment(data = ed, aes(x0, y0, xend = x1s, yend = y1s), linewidth = 0.6, colour = "grey30",
                                 arrow = arrow(length = unit(0.14, "cm"), type = "closed"))
p <- ggplot() + geom_point(data = x, aes(UMAP1, UMAP2), colour = TREE_BG, size = POINT_SIZE, stroke = 0) +
  edges() + node() +
  (if (requireNamespace("ggrepel", quietly = TRUE))
     ggrepel::geom_label_repel(data = cen, aes(UMAP1, UMAP2, label = label), size = 2.1, label.size = 0,
                               label.padding = unit(0.05, "lines"), fill = alpha("white", 0.8), seed = 1,
                               box.padding = 0.35, point.padding = 0.6, min.segment.length = 0.3, segment.size = 0.2)
   else geom_label(data = cen, aes(UMAP1, UMAP2, label = label), size = 2.1, vjust = -0.9, label.size = 0,
                   label.padding = unit(0.05, "lines"), fill = "white", alpha = 0.8)) +
  scale_size_area(max_size = 7, guide = "none") +
  scale_fill_manual(values = pal[ORDER], name = NULL, labels = function(b) sprintf("%s (%s)", b, n_fmt(nt[b]))) +
  guides(fill = guide_legend(override.aes = list(size = 2.5, stroke = 0.4))) + umap_theme +
  labs(title = "Slingshot lineage tree", subtitle = "labels at their UMAP centres, size = cells")
save_fixed(p, file.path(PLOT, "lineage_tree.pdf"))
core_png(list(geom_point(data = x, aes(UMAP1, UMAP2), colour = TREE_BG, size = POINT_SIZE, stroke = 0), edges(), node(),
              scale_size_area(max_size = 7), scale_fill_manual(values = pal)), file.path(PNG, "lineage_tree.png"))
cat("wrote", PLOT, "\n")
