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
#   cellrank_fates_umap.pdf  CellRank fate probability per end state (rows) on the scVI UMAP, control | KO (user,
#                            2026-12-01: "make the cellrank fate UMAP plots like D15"): pseudotime kernel, run on all
#                            cells (7.4d, the one fate set used); nodes + arrows = the Slingshot path to that end state per
#                            genotype (median position, area = that genotype's cells; dashed circle = < 20 cells), as D15
#   alpha_bias_umap.pdf, alpha_bias_hist.pdf   P(alpha) / (P(alpha) + P(beta)) of every D15 label (7.3i D15_D22, the
#                            same all-cells pseudotime-kernel fates), as the D15 figure 7
#                            (user, 2026-12-01); x = P(alpha) + P(beta) < 0.05; histogram: dashed line at the 0.5
#                            alpha / beta-leaning cut-off; only cells with P(alpha) + P(beta) >= 0.05, EC-committed
#                            cells counted in the strips
#   progenitor_groups_umap.pdf  the grouping of the D15 cells on the UMAP, control | KO (user, 2026-12-01: "also plot the
#                            grouping"): alpha-leaning (bias > 0.5), beta-leaning (bias < 0.5), EC-committed (P(alpha) +
#                            P(beta) < 0.05); colours SC_alpha / SC_beta label colours, EC-committed dark grey
#   progenitor_groups_bars.pdf  % alpha-leaning / beta-leaning / EC-committed per D15 cluster, one stacked bar per
#                            replicate (control rep1, rep2 | KO rep1, rep2), cells per bar on top (user, 2026-12-01:
#                            "stacked bar plots per cluster with replicate values"); progenitor_groups_bars.tsv
#   progenitor_groups_bars_pseudotime.pdf  the same per pseudotime bin (user, 2026-12-01): the weight-averaged Slingshot
#                            pseudotime (0-1, as the CellRank kernel and 7.3i), bins 0-0.4, 0.4-0.5, 0.5-0.6, 0.6-0.7,
#                            0.7-1 (0.1 wide, sparse ends merged); progenitor_groups_bars_pseudotime.tsv
#   progenitor_groups_trunk.pdf  % alpha-leaning / beta-leaning / EC-committed along the shared trunk ENP1 -> ENP2 ->
#                            ENP_FEV_high -> pre_EC (facets), control vs KO: replicate values as points, lines through
#                            the genotype means; control trend (7.4j logistic regression, OR per step and p) in each
#                            facet; * KO vs control FDR (7.4j replicate-level quasi-binomial): * < 0.05, ** < 0.01,
#                            . < 0.1 (user, 2026-12-01: "build panel D")
#   progenitor_groups_pseudotime.pdf  the same over the pseudotime bins 0-0.4, 0.4-0.5, 0.5-0.6, 0.6-0.7 (0.7-1 mixes the
#                            alpha and beta branches and is left out, as in the 7.4j trend test)
#   png/ UMAP cores (plotting square only, curves / arrows kept, PANEL_CM at PNG_DPI): slingshot_umap_{ctr,KO,all},
#     lineage_tree, cellrank_fate_{beta,alpha,EC2,EC1}_{ctr,KO}, alpha_bias_umap_{ctr,KO}, progenitor_groups_umap_{ctr,KO}
# Usage (from scRNAseq/ or the fig_regen folder): Rscript analysis/fig6_D15_D22/fig_d15_d22_trajectory.R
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
# 3. CellRank fate probabilities on the UMAP (pseudotime kernel, all cells), as fig_d15_trajectory.R figure 4
FATE_SCALE <- scale_colour_gradientn(colours = c("#d9d9d9", "#fdbb84", "#e34a33", "#7f0000"), limits = c(0, 1),
                                     name = "fate\nprobability")
fa <- fread(file.path(INT, "trajectory", "cellrank_pseudotime_fates.csv")); setnames(fa, 1, "barcode")
ENDS <- c("SC_beta", "SC_alpha", "SC_EC2", "SC_EC1"); stopifnot(all(ENDS %in% names(fa)))
fl <- melt(merge(x[, .(barcode, UMAP1, UMAP2, genotype)], fa[, c("barcode", ENDS), with = FALSE], by = "barcode"),
           measure.vars = ENDS, variable.name = "fate", value.name = "p")
stopifnot(fl[, uniqueN(barcode)] == nrow(x))
FLAB <- setNames(sprintf("%s (%s)", END_NAME[ENDS], ENDS), ENDS)
fl[, `:=`(fate = factor(FLAB[as.character(fate)], levels = FLAB), gpanel = factor(GENO[genotype], levels = GENO))]
fbg <- fl[, .(UMAP1, UMAP2, gpanel = factor(GENO[setdiff(names(GENO), genotype)], levels = GENO)), by = .(genotype, fate)]
setorder(fl, p)
MIN_NODE <- 20
gc <- x[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), n = .N), by = .(label, genotype)]
NODE_MAX <- gc[, max(n)]
lin_of <- setNames(names(lend), lend)
nodes <- rbindlist(lapply(ENDS, function(e) rbindlist(lapply(names(GENO), function(gt) {
  pth <- paths[[lin_of[[e]]]]
  rbindlist(lapply(seq_along(pth), function(i) {
    own <- gc[label == pth[i] & genotype == gt]; oth <- gc[label == pth[i] & genotype != gt]
    ok <- nrow(own) == 1 && own$n >= MIN_NODE
    src <- if (ok) own else oth
    data.table(fate = FLAB[[e]], genotype = gt, step = i, label = pth[i], UMAP1 = src$UMAP1, UMAP2 = src$UMAP2,
               n = if (ok) own$n else 0L, present = ok)
  }))
}))))
nodes[, `:=`(fate = factor(fate, levels = FLAB), gpanel = factor(GENO[genotype], levels = GENO))]
print(nodes[present == FALSE, .(fate, genotype, label)])
R_MISS <- 2.4 / 60 * 2 * half; NODE_SIZE_MAX <- 10; MM <- 2 * half / (PANEL_CM * 10)
nodes[, r := fifelse(present, (0.41 * NODE_SIZE_MAX * sqrt(n / NODE_MAX) + 0.4) * MM, R_MISS)]
fedges <- nodes[, {
  i <- seq_len(.N - 1)
  dx <- UMAP1[i + 1] - UMAP1[i]; dy <- UMAP2[i + 1] - UMAP2[i]; d <- sqrt(dx^2 + dy^2)
  s0 <- (r[i] + 0.3 * MM) / d; s1 <- 1 - (r[i + 1] + 0.5 * MM) / d
  .(x0 = UMAP1[i] + s0 * dx, y0 = UMAP2[i] + s0 * dy, x1 = UMAP1[i] + s1 * dx, y1 = UMAP2[i] + s1 * dy,
    dashed = !present[i + 1], keep = s1 > s0)
}, by = .(fate, genotype, gpanel)][keep == TRUE]
node_layers <- function(nd, ed) list(
  geom_segment(data = ed, aes(x0, y0, xend = x1, yend = y1), linewidth = 2.1, colour = "white", lineend = "round",
               arrow = arrow(length = unit(0.26, "cm"), type = "closed")),
  geom_segment(data = ed[dashed == FALSE], aes(x0, y0, xend = x1, yend = y1), linewidth = 0.9, colour = "grey15",
               arrow = arrow(length = unit(0.2, "cm"), type = "closed")),
  geom_segment(data = ed[dashed == TRUE], aes(x0, y0, xend = x1, yend = y1), linewidth = 0.8, colour = "grey15",
               linetype = "22", arrow = arrow(length = unit(0.2, "cm"), type = "open")),
  ggforce::geom_circle(data = nd[present == FALSE], aes(x0 = UMAP1, y0 = UMAP2, r = R_MISS), inherit.aes = FALSE,
                       colour = "grey10", linetype = "22", linewidth = 1, fill = NA),
  geom_point(data = nd[present == TRUE], aes(UMAP1, UMAP2, fill = label, size = n), shape = 21, colour = "white", stroke = 1.1),
  scale_fill_manual(values = pal, guide = "none"),
  scale_size_area(max_size = NODE_SIZE_MAX, limits = c(0, NODE_MAX), guide = "none"))
p <- ggplot(fl, aes(UMAP1, UMAP2)) +
  geom_point(data = fbg, colour = GREY, size = POINT_SIZE, stroke = 0) +
  geom_point(aes(colour = p), size = POINT_SIZE, stroke = 0) + node_layers(nodes, fedges) +
  facet_grid(fate ~ gpanel, switch = "y") + FATE_SCALE + umap_theme +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(title = "CellRank fate probabilities (pseudotime kernel, run on all cells)",
       subtitle = sprintf(paste0("nodes: the Slingshot path to that end state, per genotype (median position, area = cells)\n",
                                 "dashed circle = < %d cells of that genotype"), MIN_NODE))
save_fixed(p, file.path(PLOT, "cellrank_fates_umap.pdf"))
for (e in ENDS) for (gt in names(GENO)) core_png(list(
  geom_point(data = fl[fate == FLAB[[e]] & genotype != gt], aes(UMAP1, UMAP2), colour = GREY, size = POINT_SIZE, stroke = 0),
  geom_point(data = fl[fate == FLAB[[e]] & genotype == gt], aes(UMAP1, UMAP2, colour = p), size = POINT_SIZE, stroke = 0),
  node_layers(nodes[fate == FLAB[[e]] & genotype == gt], fedges[fate == FLAB[[e]] & genotype == gt]),
  FATE_SCALE), file.path(PNG, sprintf("cellrank_fate_%s_%s.png", END_NAME[[e]], gt)))
# 4. alpha vs beta bias of the D15 progenitors (7.3i, D15_D22), as fig_d15_trajectory.R figure 7
AB <- Sys.getenv("AB_FILE", file.path(dirname(INT), "D15", "trajectory", "alpha_bias", "D15_D22", "alpha_bias_cells_pseudotime.csv"))
# bias colours = the SC_beta (0) and SC_alpha (1) label colours (user, 2026-12-01: "ratio = 0 with the SC_beta colour
# and ratio = 1 with the SC_alpha colour"), 0.5 = a grey a bit darker than the background cells (user, 2026-12-01)
BIAS_MID <- "#a0a0a0"
BIAS_SCALE <- scale_colour_gradientn(colours = c(pal[["SC_beta"]], BIAS_MID, pal[["SC_alpha"]]), values = c(0, 0.5, 1), limits = c(0, 1),
                                     name = "alpha bias\n0 = beta\n1 = alpha")
GCOL <- c(ctr = "#1b7837", KO = "#762a83")   # PRGn ends: control green, KO purple (panel D + bias histogram; user, 2026-12-02)
ab <- fread(AB); setnames(ab, 1, "barcode")
ab <- merge(x[, .(barcode, panel, UMAP1, UMAP2)], ab[, .(barcode, lab, genotype, bias, S, pseudotime)], by = "barcode")
stopifnot(nrow(ab) == nrow(fread(AB)))
ab[, lab := factor(lab, levels = intersect(ORDER, unique(lab)))]
setorder(ab, -S)
# x (EC-committed) drawn under the coloured D15 cells, above the grey background (user, 2026-12-01: "x too dark",
# chose "Option 2, under" over a lighter x on top)
bias_layers <- function(d) list(
  geom_point(data = d[S < 0.05], aes(UMAP1, UMAP2), colour = "black", shape = 4, size = 0.6, stroke = 0.3),
  geom_point(data = d[S >= 0.05], aes(UMAP1, UMAP2, colour = bias), size = POINT_SIZE, stroke = 0))
p <- ggplot(x, aes(UMAP1, UMAP2)) + geom_point(colour = GREY, size = POINT_SIZE, stroke = 0) +
  bias_layers(ab) +
  facet_wrap(~panel, nrow = 1) + BIAS_SCALE + umap_theme +
  labs(title = "Alpha vs beta bias of the D15 progenitors (CellRank, pseudotime kernel, all cells)",
       subtitle = sprintf("all D15 cells (%s); x = EC-committed (P(alpha) + P(beta) < 0.05)", n_fmt(nrow(ab))))
save_fixed(p, file.path(PLOT, "alpha_bias_umap.pdf"))
for (gt in names(GENO)) core_png(list(
  geom_point(data = x[genotype == gt], aes(UMAP1, UMAP2), colour = GREY, size = POINT_SIZE, stroke = 0),
  bias_layers(ab[genotype == gt]),
  BIAS_SCALE), file.path(PNG, sprintf("alpha_bias_umap_%s.png", gt)))
# histogram: only the cells grouped as alpha- / beta-leaning (P(alpha) + P(beta) >= 0.05); EC-committed cells (< 0.05)
# counted in the strip (user, 2026-12-01: "drop EC-leaning"; group named EC-committed by the user)
# 4b. the grouping on the UMAP (DECISIONS.md, progenitor grouping); grey background = TREE_BG, as the lineage tree
# (user, 2026-12-02: "the grey cells are too light", "match this background")
GRP <- c("alpha-leaning", "beta-leaning", "EC-committed")
GCOL3 <- c(`alpha-leaning` = pal[["SC_alpha"]], `beta-leaning` = pal[["SC_beta"]], `EC-committed` = "#3d3d3d")
ab[, grp := factor(fifelse(S < 0.05, "EC-committed", fifelse(bias > 0.5, "alpha-leaning", "beta-leaning")), levels = GRP)]
print(dcast(ab[, .N, by = .(genotype, grp)], genotype ~ grp, value.var = "N"))
gn <- ab[, .N, by = .(genotype, grp)]
GP <- setNames(sapply(names(GENO), function(g) sprintf("%s\n%s", GENO[[g]], paste(sprintf("%s %s",
  c("alpha", "beta", "EC-committed"), n_fmt(gn[genotype == g][match(GRP, grp), fifelse(is.na(N), 0L, N)])),
  collapse = " | "))), names(GENO))
ab[, gpanel := factor(GP[genotype], levels = GP[names(GENO)])]
gbg <- x[, .(UMAP1, UMAP2, gpanel = factor(GP[genotype], levels = GP[names(GENO)]))]
set.seed(SEED); abg <- ab[sample(.N)]
p <- ggplot(gbg, aes(UMAP1, UMAP2)) + geom_point(colour = TREE_BG, size = POINT_SIZE, stroke = 0) +
  geom_point(data = abg, aes(colour = grp), size = POINT_SIZE, stroke = 0) +
  facet_wrap(~gpanel, nrow = 1) +
  scale_colour_manual(values = GCOL3, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  umap_theme + theme(strip.text = element_text(size = 6.5)) +
  labs(title = "D15 progenitor groups (CellRank, pseudotime kernel, all cells)",
       subtitle = "alpha- / beta-leaning: P(alpha) + P(beta) >= 0.05 and bias > / < 0.5; EC-committed: P(alpha) + P(beta) < 0.05")
save_fixed(p, file.path(PLOT, "progenitor_groups_umap.pdf"))
for (gt in names(GENO)) core_png(list(
  geom_point(data = x[genotype == gt], aes(UMAP1, UMAP2), colour = TREE_BG, size = POINT_SIZE, stroke = 0),
  geom_point(data = abg[genotype == gt], aes(UMAP1, UMAP2, colour = grp), size = POINT_SIZE, stroke = 0),
  scale_colour_manual(values = GCOL3)), file.path(PNG, sprintf("progenitor_groups_umap_%s.png", gt)))

# 4c. stacked bars per cluster, one bar per replicate
smp <- ce[, .(barcode, sample)]
abs_ <- merge(ab[, .(barcode, lab, genotype, grp)], smp, by = "barcode"); stopifnot(nrow(abs_) == nrow(ab))
abs_[, rep := sub(".*_(rep[0-9]+)$", "\\1", sample)]
bc <- abs_[, .N, by = .(lab, genotype, rep, grp)][, pct := 100 * N / sum(N), by = .(lab, genotype, rep)]
bn <- abs_[, .(n = .N), by = .(lab, genotype, rep)]
fwrite(dcast(bc, lab + genotype + rep ~ grp, value.var = "pct", fill = 0)[bn, on = .(lab, genotype, rep)][
  order(match(lab, ORDER), -genotype, rep)], file.path(PLOT, "progenitor_groups_bars.tsv"), sep = "\t")
bc[, `:=`(bar = factor(sprintf("%s %s", fifelse(genotype == "ctr", "Ctr", "KO"), rep),
                       levels = c("Ctr rep1", "Ctr rep2", "KO rep1", "KO rep2")),
          lab = factor(lab, levels = intersect(ORDER, unique(lab))), grp = factor(grp, levels = rev(GRP)))]
bn[, `:=`(bar = factor(sprintf("%s %s", fifelse(genotype == "ctr", "Ctr", "KO"), rep), levels = levels(bc$bar)),
          lab = factor(lab, levels = levels(bc$lab)))]
p <- ggplot(bc, aes(bar, pct, fill = grp)) + geom_col(width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(data = bn, aes(bar, 103, label = n_fmt(n)), inherit.aes = FALSE, size = 5 / .pt, vjust = 0) +
  facet_grid(. ~ lab, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = GCOL3, breaks = GRP, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "% of cells", title = "D15 progenitor groups per cluster and replicate",
       subtitle = "CellRank fates (pseudotime kernel, all cells); numbers = cells per replicate") +
  theme_classic(base_size = 7) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 6.5), panel.spacing = unit(0.15, "cm"),
        plot.title = element_text(face = "bold"), legend.position = "top", legend.key.size = unit(0.3, "cm"))
ggsave(file.path(PLOT, "progenitor_groups_bars.pdf"), p, width = 7.2, height = 3, useDingbats = FALSE)

# 4e. panel D: groups along the shared trunk (clusters) and along pseudotime bins 0-0.7, control vs KO, with the 7.4j
# statistics (the 0.7-1 bin mixes the alpha and beta branches; 7.4j leaves it out of the trend test)
ABDIR <- dirname(AB)
trend_all <- fread(file.path(ABDIR, "group_tests_trend.tsv"))
gen_all <- fread(file.path(ABDIR, "group_tests_genotype.tsv"))
SHARE <- "alpha of alpha + beta"; LEV <- c(GRP, SHARE)   # 7.4j outcome name of the fourth panel
pfmt <- function(p) if (p < 1e-6) "p < 1e-6" else sprintf("p %.1g", p)
panel_d <- function(cells, unit_col, units, trend_axis, gen_type, title, xlab, f) {
  tt <- cells[get(unit_col) %in% units, .N, by = c(unit_col, "genotype", "rep", "grp")]
  setnames(tt, unit_col, "u")
  tt <- CJ(u = units, genotype = c("ctr", "KO"), rep = c("rep1", "rep2"), grp = GRP)[tt, N := i.N, on = .(u, genotype, rep, grp)]
  tt[is.na(N), N := 0L][, pct := 100 * N / sum(N), by = .(u, genotype, rep)]
  # fourth panel (user, 2026-12-02: "Yes, add it"): alpha-leaning among the alpha- + beta-leaning cells (EC-committed
  # left out), the share the bias histogram shows
  sh <- tt[grp != "EC-committed", .(pct = 100 * sum(N[grp == "alpha-leaning"]) / sum(N), N = sum(N)), by = .(u, genotype, rep)][N > 0]
  tt <- rbind(tt, sh[, .(u, genotype, rep, grp = SHARE, N, pct)])
  tt[, `:=`(u = factor(u, levels = units), grp = factor(grp, levels = LEV), gl = factor(GENO[genotype], levels = GENO))]
  tm <- tt[, .(pct = mean(pct)), by = .(u, genotype, grp, gl)]
  trd <- trend_all[axis == trend_axis & genotype == "ctr" & grepl("^both", sample)]
  gen <- gen_all[unit_type == gen_type & unit %in% units & outcome %in% LEV]
  ann <- trd[group %in% LEV, .(grp = factor(group, levels = LEV), txt = sprintf("control: OR %.2f per step, %s", OR_per_step, sapply(p, pfmt)))]
  gen[, star := fifelse(padj < 0.01, "**", fifelse(padj < 0.05, "*", fifelse(padj < 0.1, ".", "")))]
  ymax <- tt[, .(y = max(pct)), by = .(u, grp)]
  st <- merge(gen[, .(u = unit, grp = outcome, star)], ymax, by = c("u", "grp"))[star != ""]
  st[, `:=`(u = factor(u, levels = units), grp = factor(grp, levels = LEV), y = pmin(y + 7, 104))]
  print(st)
  p <- ggplot(tt, aes(u, pct, colour = gl)) +
    geom_line(data = tm, aes(group = gl, linetype = gl), linewidth = 0.5) +
    geom_point(position = position_dodge(width = 0.25), size = 1.1, alpha = 0.9) +
    geom_text(data = st, aes(u, y, label = star), inherit.aes = FALSE, size = 7 / .pt) +
    geom_text(data = ann, aes(x = 0.6, y = 112, label = txt), inherit.aes = FALSE, hjust = 0, size = 5 / .pt, colour = "grey25") +
    facet_wrap(~grp, nrow = 1, labeller = as_labeller(c(setNames(GRP, GRP), setNames("alpha-leaning\nof alpha + beta-leaning", SHARE)))) +
    scale_colour_manual(values = setNames(GCOL, GENO[names(GCOL)]), name = NULL) +
    scale_linetype_manual(values = setNames(c("solid", "22"), GENO), name = NULL) +
    scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(x = xlab, y = "% of cells", title = title,
         subtitle = "points = replicates, lines = genotype means; KO vs control (replicate-level): ** FDR < 0.01, * < 0.05, . < 0.1") +
    theme_classic(base_size = 7) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"), strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 7), plot.title = element_text(face = "bold"),
          legend.position = "top", legend.key.width = unit(0.6, "cm"))
  ggsave(file.path(PLOT, f), p, width = 8.2, height = 2.8, useDingbats = FALSE)
}
TRUNK <- c("ENP1", "ENP2", "ENP_FEV_high", "pre_EC")
panel_d(abs_, "lab", TRUNK, "trunk clusters", "cluster", "D15 progenitor groups along the shared trunk", NULL,
        "progenitor_groups_trunk.pdf")

# 4d. the same per pseudotime bin
BR <- c(0, 0.4, 0.5, 0.6, 0.7, 1)
BL2 <- c("0-0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", "0.7-1")
abt <- merge(ab[, .(barcode, genotype, grp, pseudotime)], smp, by = "barcode")
stopifnot(!anyNA(abt$pseudotime))
abt[, `:=`(rep = sub(".*_(rep[0-9]+)$", "\\1", sample), tbin = cut(pseudotime, BR, labels = BL2, include.lowest = TRUE))]
tc <- abt[, .N, by = .(tbin, genotype, rep, grp)][, pct := 100 * N / sum(N), by = .(tbin, genotype, rep)]
tn <- abt[, .(n = .N), by = .(tbin, genotype, rep)]
fwrite(dcast(tc, tbin + genotype + rep ~ grp, value.var = "pct", fill = 0)[tn, on = .(tbin, genotype, rep)][
  order(tbin, -genotype, rep)], file.path(PLOT, "progenitor_groups_bars_pseudotime.tsv"), sep = "\t")
BARS <- c("Ctr rep1", "Ctr rep2", "KO rep1", "KO rep2")
tc[, `:=`(bar = factor(sprintf("%s %s", fifelse(genotype == "ctr", "Ctr", "KO"), rep), levels = BARS),
          tbin = factor(tbin, levels = BL2), grp = factor(grp, levels = rev(GRP)))]
tn[, `:=`(bar = factor(sprintf("%s %s", fifelse(genotype == "ctr", "Ctr", "KO"), rep), levels = BARS), tbin = factor(tbin, levels = BL2))]
p <- ggplot(tc, aes(bar, pct, fill = grp)) + geom_col(width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(data = tn, aes(bar, 103, label = n_fmt(n)), inherit.aes = FALSE, size = 5 / .pt, vjust = 0) +
  facet_grid(. ~ tbin) +
  scale_fill_manual(values = GCOL3, breaks = GRP, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "% of cells", title = "D15 progenitor groups per pseudotime bin and replicate",
       subtitle = "Slingshot pseudotime (weight-averaged, 0-1); all D15 cells; numbers = cells per replicate") +
  theme_classic(base_size = 7) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 6.5), panel.spacing = unit(0.15, "cm"),
        plot.title = element_text(face = "bold"), legend.position = "top", legend.key.size = unit(0.3, "cm"))
ggsave(file.path(PLOT, "progenitor_groups_bars_pseudotime.pdf"), p, width = 5.2, height = 3, useDingbats = FALSE)
# panel D over the pseudotime bins 0-0.7 (user, 2026-12-01: "make the same plot for pseudotime bins")
panel_d(abt[, .(tbin = as.character(tbin), genotype, rep, grp)], "tbin", BL2[1:4], "pseudotime bins 0-0.7", "pseudotime bin",
        "D15 progenitor groups along pseudotime", "pseudotime bin (weight-averaged Slingshot, 0-1)",
        "progenitor_groups_pseudotime.pdf")

md <- ab[, .(m = median(bias[S >= 0.05], na.rm = TRUE), n = sum(S >= 0.05), n_ec = sum(S < 0.05)), by = .(lab, genotype)]
md[, txt := sprintf("%s median %.2f (n %s; EC-committed %s)", GENO[genotype], m, n_fmt(n), n_fmt(n_ec))]
md[, genotype := factor(genotype, levels = names(GENO))]
md <- md[order(lab, genotype), .(txt = paste(txt, collapse = "\n")), by = lab]
strip <- setNames(sprintf("%s\n%s", md$lab, md$txt), md$lab)
ab[, labf := factor(strip[as.character(lab)], levels = strip[levels(lab)])]
print(md)
p <- ggplot(ab[S >= 0.05], aes(bias, fill = genotype, colour = genotype)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.025, boundary = 0, alpha = 0.35, position = "identity",
                 linewidth = 0.25) +
  # grouping cut-off (user, 2026-12-01: alpha-leaning bias > 0.5, beta-leaning < 0.5, EC-committed P(alpha) + P(beta) < 0.05)
  geom_vline(xintercept = 0.5, linetype = "22", linewidth = 0.35, colour = "grey20") +
  geom_text(data = CJ(labf = factor(levels(ab$labf), levels(ab$labf)), side = 1:2)[
              , `:=`(x = c(0.48, 0.52)[side], txt = c("beta-leaning", "alpha-leaning")[side], hj = c(1, 0)[side])],
            aes(x = x, y = Inf, label = txt, hjust = hj), vjust = 1.3, size = 5.5 / .pt, colour = "grey20",
            inherit.aes = FALSE) +
  facet_wrap(~labf, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = GCOL, labels = GENO, name = NULL) + scale_colour_manual(values = GCOL, labels = GENO, name = NULL) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "alpha bias = P(alpha) / (P(alpha) + P(beta))   (0 = beta, 1 = alpha)", y = "density",
       title = "Distribution of the alpha vs beta bias (D15 + D22)",
       subtitle = "cells with P(alpha) + P(beta) >= 0.05; EC-committed cells (< 0.05) left out and counted per panel") +
  theme_classic(base_size = 8) + theme(strip.background = element_blank(), strip.text = element_text(size = 6.5),
                                       plot.title = element_text(face = "bold"), legend.position = "top")
ggsave(file.path(PLOT, "alpha_bias_hist.pdf"), p, width = 11, height = 5.4, useDingbats = FALSE)
cat("wrote", PLOT, "\n")
