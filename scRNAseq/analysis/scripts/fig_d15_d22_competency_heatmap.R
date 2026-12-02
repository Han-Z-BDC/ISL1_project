# Figure: heatmap of the gene-level competency programs (7.4k) across the D15 progenitor pseudobulks (user, 2026-12-01:
# "filter those genes and make the heatmap").
# Programs (7.4k de_*.csv, program_filtered: FDR < 0.05, |log2FC| >= 0.5, same sign in every contributing cluster):
#   alpha      alpha_vs_beta_ctr up          beta       alpha_vs_beta_ctr down
#   EC         EC_vs_beta_ctr up             EC (KO)    EC_vs_beta_KO up and not in the control EC program
# Rows (user, 2026-12-01: "redraw with that selection"): per program the TOP_N genes with the largest |log2FC| among genes
#   with logCPM >= MIN_LOGCPM, plus the fixed markers MARKERS when they are program genes (ARX ranked 30th by expression
#   and was missed by the earlier expression-ranked selection); rows ordered by |log2FC|; a gene is shown once (first
#   program in the order above); program_heatmap_genes.csv gives the reason (top |log2FC| / marker).
# Columns: the 7.4k pseudobulks (>= 20 cells) of the clusters used in the within-genotype contrasts (ENP2, ENP_FEV_high,
#   pre_EC, pre_beta1), one column per replicate, grouped by genotype and cluster; values = TMM logCPM (7.4k logcpm.csv.gz)
#   centred within each genotype x cluster block (program_heatmap.pdf; user, 2026-12-01: "within cluster") or scaled
#   per gene over all columns (program_heatmap_overall.pdf, supplementary).
# Output: ${PLOT_DIR} (default plot/D15_D22/competency): program_heatmap.pdf, program_heatmap_overall.pdf,
#   program_heatmap_genes.csv; program_heatmap_enp.pdf / _enp_genes.csv from the ENP2 + ENP_FEV_high contrasts
#   (de_enp_*.csv; user, 2026-12-01), columns of those two clusters only
# Usage (from the fig_regen folder): Rscript analysis/scripts/fig_d15_d22_competency_heatmap.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
CD <- Sys.getenv("CD_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/competency"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
TOP_N <- 20; MIN_LOGCPM <- 4
MARKERS <- c("ARX", "NEUROG3", "NKX6-1")
GRP <- c(alpha = "alpha-leaning", beta = "beta-leaning", EC = "EC-committed")
pal <- fread("study_config/annotation/label_colours.tsv"); pal <- setNames(pal$colour, pal$label)
GCOL3 <- c(`alpha-leaning` = pal[["SC_alpha"]], `beta-leaning` = pal[["SC_beta"]], `EC-committed` = "#3d3d3d")

heat_set <- function(PFX, CLS, TAG, TITLE, OVERALL) {
  rd <- function(n) fread(file.path(CD, sprintf("de_%s%s.csv", PFX, n)))
  ab <- rd("alpha_vs_beta_ctr"); ec <- rd("EC_vs_beta_ctr"); eck <- rd("EC_vs_beta_KO")
  prog <- rbind(ab[program_filtered == "up", .(gene, program = "alpha", logCPM, log2FC)],
                ab[program_filtered == "down", .(gene, program = "beta", logCPM, log2FC)],
                ec[program_filtered == "up", .(gene, program = "EC", logCPM, log2FC)],
                eck[program_filtered == "up" & !gene %in% ec[program_filtered == "up", gene], .(gene, program = "EC (KO)", logCPM, log2FC)])
  prog <- prog[!duplicated(gene)]
  print(prog[, .N, by = program])
  sel <- prog[logCPM >= MIN_LOGCPM][order(program, -abs(log2FC))][, head(.SD, TOP_N), by = program][, reason := "top |log2FC|"]
  mk <- prog[gene %in% MARKERS & !gene %in% sel$gene][, reason := "marker"]
  sel <- rbind(sel, mk)[order(program, -abs(log2FC))]
  print(sel[gene %in% MARKERS])
  sel[, program := factor(program, levels = c("alpha", "beta", "EC", "EC (KO)"))]
  fwrite(sel, file.path(PLOT, sprintf("program_heatmap%s_genes.csv", TAG)))

  lc <- fread(file.path(CD, "logcpm.csv.gz")); s <- fread(file.path(CD, "pb_used.csv"))
  s <- s[cluster %in% CLS]
  x <- melt(lc[gene %in% sel$gene, c("gene", s$pb), with = FALSE], id.vars = "gene", variable.name = "pb", value.name = "logcpm")
  x[, z := (logcpm - mean(logcpm)) / sd(logcpm), by = gene]
  x <- merge(x, s[, .(pb, genotype, cluster, group, rep)], by = "pb")
  x[, `:=`(geno = factor(fifelse(genotype == "ctr", "Control", "ISL1 KO"), levels = c("Control", "ISL1 KO")),
           cluster = factor(cluster, levels = CLS), grpl = factor(GRP[group], levels = GRP))]
  x[, col := factor(sprintf("%s %s", c(alpha = "A", beta = "B", EC = "EC")[group], rep),
                    levels = c("A rep1", "A rep2", "B rep1", "B rep2", "EC rep1", "EC rep2"))]
  x <- merge(x, sel[, .(gene, program, logCPM)], by = "gene")
  x[, gene := factor(gene, levels = rev(sel$gene))]
  # two scalings (user, 2026-12-01: "within cluster"): main = logCPM centred within each genotype x cluster block (log2
  # difference from the block mean), as the DE compares groups within clusters; overall = z-score over all columns
  # (supplementary view of where the genes are expressed)
  x[, wc := logcpm - mean(logcpm), by = .(gene, genotype, cluster)]
  draw <- function(v, lim, lab, f, sub2) {
    x[, val := pmax(pmin(get(v), lim), -lim)]
    p <- ggplot(x, aes(col, gene, fill = val)) + geom_tile() +
      facet_grid(program ~ geno + cluster, scales = "free", space = "free", switch = "y") +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = lab) +
      labs(x = NULL, y = NULL, title = sprintf("Gene programs of the D15 progenitor groups (7.4k%s)", TITLE),
           subtitle = sprintf(paste0("top %d program genes per program by |log2FC| (logCPM >= %g) + ARX, NEUROG3, NKX6-1\ncolumns = pseudobulks ",
                                     "(A alpha-leaning, B beta-leaning, EC EC-committed; rep1 / rep2)\n%s"), TOP_N, MIN_LOGCPM, sub2)) +
      theme_minimal(base_size = 6) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
            axis.text.y = element_text(size = 5), strip.text.x = element_text(size = 5.5, face = "bold"),
            strip.text.y.left = element_text(angle = 0, face = "bold", size = 6), strip.placement = "outside",
            panel.spacing = unit(0.06, "cm"), plot.title = element_text(face = "bold", size = 7), legend.position = "right")
    ggsave(file.path(PLOT, f), p, width = 7.5, height = 1.4 + 0.075 * nrow(sel), useDingbats = FALSE, limitsize = FALSE)
    cat("wrote", file.path(PLOT, f), "\n")
  }
  draw("wc", 1.5, "log2 vs\ncluster mean", sprintf("program_heatmap%s.pdf", TAG),
       "colour = logCPM minus the mean of its genotype x cluster block")
  if (OVERALL) draw("z", 2.5, "logCPM\nz-score", "program_heatmap_overall.pdf", "colour = z-score over all columns")
}
# main: clusters ENP2, ENP_FEV_high, pre_EC, pre_beta1 (de_<contrast>.csv); ENP2 + ENP_FEV_high only (de_enp_<contrast>.csv;
# user, 2026-12-01)
heat_set("", c("ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1"), "", "", TRUE)
heat_set("enp_", c("ENP2", "ENP_FEV_high"), "_enp", ", ENP2 + ENP_FEV_high", FALSE)

# Program scores (user, 2026-12-01: "make the program score plot"): per 7.4k pseudobulk of ENP2 and ENP_FEV_high, score =
# mean over the program's genes (ENP2 + ENP_FEV_high programs, de_enp_*, all program genes, not only the heatmap rows) of
# logCPM minus that gene's mean over all pseudobulks of the cluster (both genotypes), so control vs KO level differences
# stay visible (the heatmaps centre within genotype x cluster and hide them). Points = replicates, bars = genotype means.
# Output: program_scores_enp.pdf, program_scores_enp.csv
score_plot <- function() {
  PFX <- "enp_"; CLS <- c("ENP2", "ENP_FEV_high")
  rd <- function(n) fread(file.path(CD, sprintf("de_%s%s.csv", PFX, n)))
  ab <- rd("alpha_vs_beta_ctr"); ec <- rd("EC_vs_beta_ctr"); eck <- rd("EC_vs_beta_KO")
  prog <- rbind(ab[program_filtered == "up", .(gene, program = "alpha")], ab[program_filtered == "down", .(gene, program = "beta")],
                ec[program_filtered == "up", .(gene, program = "EC")],
                eck[program_filtered == "up" & !gene %in% ec[program_filtered == "up", gene], .(gene, program = "EC (KO)")])
  prog <- prog[!duplicated(gene)]
  lc <- fread(file.path(CD, "logcpm.csv.gz")); s <- fread(file.path(CD, "pb_used.csv"))[cluster %in% CLS]
  x <- melt(lc[gene %in% prog$gene, c("gene", s$pb), with = FALSE], id.vars = "gene", variable.name = "pb", value.name = "logcpm")
  x <- merge(x, s[, .(pb, genotype, cluster, group, rep)], by = "pb")
  x[, cc := logcpm - mean(logcpm), by = .(gene, cluster)]
  x <- merge(x, prog, by = "gene")
  sc <- x[, .(score = mean(cc), genes = .N), by = .(program, pb, genotype, cluster, group, rep)]
  fwrite(sc, file.path(PLOT, "program_scores_enp.csv"))
  sc[, `:=`(program = factor(paste0(program, " program (", genes, ")"), levels = unique(paste0(program, " program (", genes, ")")[
              order(match(program, c("alpha", "beta", "EC", "EC (KO)")))])),
            cluster = factor(cluster, levels = CLS), grpl = factor(GRP[group], levels = GRP),
            gl = factor(fifelse(genotype == "ctr", "Control", "ISL1 KO"), levels = c("Control", "ISL1 KO")))]
  sm <- sc[, .(score = mean(score)), by = .(program, cluster, grpl, gl)]
  GC2 <- c(Control = "#2166ac", `ISL1 KO` = "#d6604d")
  p <- ggplot(sc, aes(grpl, score, colour = gl)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_crossbar(data = sm, aes(ymin = score, ymax = score), width = 0.5, linewidth = 0.35,
                  position = position_dodge(width = 0.6)) +
    geom_point(position = position_dodge(width = 0.6), size = 1.3) +
    facet_grid(program ~ cluster, scales = "free_y") +
    scale_colour_manual(values = GC2, name = NULL) +
    labs(x = NULL, y = "program score (mean log2 vs cluster mean)",
         title = "Program scores of the D15 progenitor groups (7.4k, ENP2 + ENP_FEV_high)",
         subtitle = "per pseudobulk: mean over the program genes of logCPM minus the gene's cluster mean\n(both genotypes); points = replicates, bars = genotype means") +
    theme_classic(base_size = 7) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = 30, hjust = 1, colour = "black"), legend.position = "top")
  ggsave(file.path(PLOT, "program_scores_enp.pdf"), p, width = 4.6, height = 6, useDingbats = FALSE)
  print(dcast(sc[, .(score = round(mean(score), 2)), by = .(program, cluster, group, genotype)], program + cluster ~ group + genotype,
              value.var = "score"))
  cat("wrote", file.path(PLOT, "program_scores_enp.pdf"), "\n")
}
score_plot()
