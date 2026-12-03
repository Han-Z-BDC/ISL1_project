# Figures: the single-cell fate-bias test (7.4l, NEBULA) for the alpha / beta regulators of the ENP regulator heatmap,
# shown apart from the heatmap (user, 2026-12-03: "No need to show this along the heatmap"; "D plus C for the NEBULA
# panels"). KO effect and rows as fig_d15_d22_regulator_heatmap.R ("Rule 1"), read from its table
# regulator_programs_enp.csv (run that script first).
# nebula_scatter.pdf (D; plotting panel 80 x 80 pt, text 8 pt): one point per heatmap regulator (in_heatmap, 28; KO
#   effect Kept, Flipped, Lost, Gained); x = NEBULA
#   log2FC along alpha bias in control, y = in ISL1 KO (log2 change from bias 0 = beta to 1 = alpha); dashed line = same
#   in both; colour = KO effect, shape = program (circle alpha, triangle beta); open symbol = the NEBULA fit did not
#   converge in one genotype (estimate shown, not tested); genes not tested in one genotype (detected in < 10% of its
#   cells) are left out and listed in the console output. Labels: the changed regulators only (user, 2026-12-03:
#   "Only the 6 changed"); the Kept ones are named in the heatmap.
# nebula_curves.pdf (C): the changed regulators (Flipped, Lost, Gained): mean log-normalised expression
#   (log1p(count / libsize x 1e4), SoupX counts of the 7.4l cells: D15 ENP2 + ENP_FEV_high, P(alpha) + P(beta) >= 0.05)
#   in 5 equal-width alpha-bias bins (0-1); thin lines = replicates, thick = their mean; control green #1b7837, KO
#   purple #762a83 (user, 2026-12-02); points with < MIN_CELLS cells in a replicate are dropped. Raw binned means: the
#   NEBULA model also adjusts for pseudotime and cluster, these curves do not.
# KO-effect colours (proposed 2026-12-03, accepted with "Yes, build"): Kept #9e9e9e, Flipped #e08214, Lost #4393c3,
#   Gained #d6604d. Text Arial 8 pt (cairo_pdf).
# Inputs: ${NB_DIR} (7.4l fate_bias_nebula: nebula_ctr.csv, nebula_KO.csv, counts.mtx.gz, genes.txt, cells.csv),
#   ${PLOT_DIR}/regulator_programs_enp.csv. Output: ${PLOT_DIR} (default plot/D15_D22/competency); reruns overwrite.
# Usage (after fig_d15_d22_regulator_heatmap.R): Rscript analysis/scripts/fig_d15_d22_nebula_panels.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(Matrix); library(grid) })
NB <- Sys.getenv("NB_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/fate_bias_nebula")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/competency")
KO_EFFECT <- c("Kept", "Flipped", "Lost", "Gained")
EFF_COL <- c(Kept = "#9e9e9e", Flipped = "#e08214", Lost = "#4393c3", Gained = "#d6604d")
GCOL <- c(Control = "#1b7837", `ISL1 KO` = "#762a83")
MIN_CELLS <- 10; NBIN <- 5
stopifnot("Arial" %in% systemfonts::system_fonts()$family)
th <- theme_classic(base_size = 8, base_family = "Arial") +
  theme(axis.text = element_text(size = 8, colour = "black"), axis.title = element_text(size = 8),
        legend.text = element_text(size = 8), legend.title = element_text(size = 8),
        strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"))

reg <- fread(file.path(PLOT, "regulator_programs_enp.csv"), na.strings = c("", "NA"))
reg <- reg[in_heatmap %in% TRUE & program %in% c("alpha", "beta")]   # the 28 alpha / beta heatmap regulators (EC rows use the EC-axis fit)
stopifnot(nrow(reg) == 28, all(reg$ko_effect %in% KO_EFFECT))
reg[, `:=`(ko_effect = factor(ko_effect, levels = KO_EFFECT), program = factor(program, levels = c("alpha", "beta")))]

# D: control vs KO NEBULA log2FC
d <- reg[!is.na(nb_ctr_log2FC) & !is.na(nb_KO_log2FC)]
if (nrow(d) < nrow(reg)) cat("not tested in one genotype, left out of the scatter:",
                             paste(setdiff(reg$gene, d$gene), collapse = ", "), "\n")
d[, conv := nb_ctr_convergence == 1 & nb_KO_convergence == 1]
d[, shp := interaction(program, conv)]
lim <- range(c(0, d$nb_ctr_log2FC, d$nb_KO_log2FC)) + c(-0.6, 0.6)   # same range on both axes: square panel, diagonal at 45 degrees
p <- ggplot(d, aes(nb_ctr_log2FC, nb_KO_log2FC)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_point(aes(colour = ko_effect, fill = ko_effect, shape = shp), size = 1, stroke = 0.4) +
  geom_text_repel(data = d[ko_effect != "Kept"], aes(label = gene, colour = ko_effect), size = 8 / .pt, family = "Arial", max.overlaps = Inf,
                  min.segment.length = 0, segment.size = 0.2, box.padding = 0.12, point.padding = 0.05, force = 2,
                  max.iter = 20000, show.legend = FALSE, seed = 1) +
  scale_colour_manual(values = EFF_COL, name = "KO effect", drop = FALSE) +
  scale_fill_manual(values = EFF_COL, guide = "none") +
  scale_shape_manual(values = c(alpha.TRUE = 21, beta.TRUE = 24, alpha.FALSE = 1, beta.FALSE = 2),
                     breaks = c("alpha.TRUE", "beta.TRUE"), labels = c("alpha", "beta"), name = "Program") +
  coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
  labs(x = "log2FC along alpha bias\nControl", y = "log2FC along alpha bias\nISL1 KO") + th +
  theme(panel.widths = unit(80, "pt"), panel.heights = unit(80, "pt"), legend.box = "horizontal",
        legend.key.size = unit(9, "pt"), legend.spacing.x = unit(2, "pt"), legend.box.spacing = unit(4, "pt"))   # user, 2026-12-03: "80ptx 80pt, and text 8pt"
tf <- tempfile(fileext = ".pdf"); cairo_pdf(tf, family = "Arial")   # measure the figure with Arial metrics
gs <- ggplotGrob(p); W <- convertWidth(sum(gs$widths), "in", TRUE); H <- convertHeight(sum(gs$heights), "in", TRUE)
invisible(dev.off()); unlink(tf)
ggsave(file.path(PLOT, "nebula_scatter.pdf"), p, device = cairo_pdf, family = "Arial", width = W + 0.05, height = H + 0.05)

# C: expression along alpha bias for the changed regulators
g <- reg[ko_effect != "Kept"][order(ko_effect, program, gene)]
cells <- fread(file.path(NB, "cells.csv"))
genes <- readLines(file.path(NB, "genes.txt"))
cnt <- as(readMM(file.path(NB, "counts.mtx.gz")), "CsparseMatrix")
stopifnot(nrow(cnt) == length(genes), ncol(cnt) == nrow(cells), all(g$gene %in% genes))
E <- as.matrix(cnt[match(g$gene, genes), , drop = FALSE])
E <- log1p(t(t(E) / cells$libsize) * 1e4); rownames(E) <- g$gene
cells[, bin := cut(bias, seq(0, 1, length.out = NBIN + 1), include.lowest = TRUE, labels = FALSE)]
cells[, mid := (bin - 0.5) / NBIN]
x <- rbindlist(lapply(g$gene, function(gn) cells[, .(gene = gn, expr = mean(E[gn, .I]), n = .N), by = .(genotype, rep, bin, mid)]))
x <- x[n >= MIN_CELLS]
x[, geno := factor(fifelse(genotype == "ctr", "Control", "ISL1 KO"), levels = names(GCOL))]
m <- x[, .(expr = mean(expr), nrep = .N), by = .(gene, geno, mid)][nrep == 2]
lab <- g[, .(gene, strip = sprintf("%s (%s, %s)", gene, program, tolower(ko_effect)))]
x <- merge(x, lab, by = "gene"); m <- merge(m, lab, by = "gene")
lv <- lab$strip; x[, strip := factor(strip, levels = lv)]; m[, strip := factor(strip, levels = lv)]
p <- ggplot() +
  geom_line(data = x, aes(mid, expr, colour = geno, group = interaction(geno, rep)), linewidth = 0.3, alpha = 0.6) +
  geom_line(data = m, aes(mid, expr, colour = geno), linewidth = 0.9) +
  facet_wrap(~ strip, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = GCOL, name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1), labels = c("0\nbeta", "0.5", "1\nalpha"),
                     expand = expansion(add = 0.1)) +
  labs(x = "Alpha bias", y = "Mean expression (log-normalised)") + th + theme(legend.position = "top")
ggsave(file.path(PLOT, "nebula_curves.pdf"), p, width = 5.2, height = 0.6 + 1.5 * ceiling(nrow(g) / 3), device = cairo_pdf, family = "Arial")
cat("wrote", file.path(PLOT, c("nebula_scatter.pdf", "nebula_curves.pdf")), "\n")
