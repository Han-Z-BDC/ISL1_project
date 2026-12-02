# Figure + table: the transcriptional regulators among the 7.4k competency programs (user, 2026-12-02: "focus on TFs and
# transcriptional regulators such as LMO4"; regulators = study_config/annotation/regulators.tsv: Lambert TFs, EpiFactors
# v2.0, AnimalTFDB 4 cofactors + LMO3 / LMO4; one class per gene, TF > epigenetic > cofactor).
# Programs (7.4k de_*.csv, program_filtered: FDR < 0.05, |log2FC| >= 0.5, same sign in every contributing term, expressed
#   in the higher group: logCPM >= 3.5 and >= 10% of cells detected):
#   alpha   alpha_vs_beta up in control or KO       beta   alpha_vs_beta down in control or KO
#   EC      EC_vs_beta up in control or KO, not already alpha / beta (user, 2026-12-02: "for the EC set, you don't need
#           to pool them ... label them ctr, KO or both")
#   "called in" = ctr, KO or both (the user's logic, 2026-12-02: bias regulators should change little in the KO); a gene called alpha in one genotype and beta in the other is kept under its control program and marked
#   "opposite".
# Table regulator_programs<TAG>.csv: every regulator in a program: gene, class, family_complex (AnimalTFDB family or
#   EpiFactors complex), program, called_in, and per contrast (alpha_vs_beta_ctr / _KO, EC_vs_beta_ctr / _KO / _both)
#   log2FC, FDR, program call; alpha_beta_KO_specific = the interaction (KO alpha - KO beta) - (ctr alpha - ctr beta)
#   (user, 2026-12-02: "add the interaction contrast"): FDR < 0.05 there = the alpha / beta difference changes in the KO; expr_logCPM / expr_pct = the higher group's mean logCPM and detected fraction in the
#   contrast that defined the row (control when called there, otherwise KO).
# Heatmap regulator_heatmap<TAG>.pdf: the top TOP_N regulators per program x called-in block by |log2FC| plus the "*"
#   genes (user, 2026-12-02: "Top 5 + always keep the * genes"); rows grouped by program, then called in (both, control, KO),
#   |log2FC|; left = gene names and one "called in" column (user, 2026-12-02: "I just need TF names, wether they are
#   called in Ctr, KO or both"); "*" after it (alpha / beta rows) = alpha_beta_KO_specific FDR < 0.05, the alpha - beta
#   difference changes in the KO (user, 2026-12-02: "mark the interaction-significant genes in the heatmap"); columns = 7.4k pseudobulks (>= 20 cells) of the
#   clusters, grouped by genotype and cluster; colour = TMM logCPM centred within each genotype x cluster block (as
#   program_heatmap.pdf).
# Sets: "_enp" = ENP2 + ENP_FEV_high (de_enp_*), "" = ENP2, ENP_FEV_high, pre_EC, pre_beta1 (de_*).
# Figure text: Arial (cairo_pdf, embedded), 8 pt throughout (user, 2026-12-02: "Ctr should capitalize C, and make it
#   narrow (chaning column labels to 8pt)"), no title; 5.1 x 7.6 in for the ENP set.
# Output: ${PLOT_DIR} (default plot/D15_D22/competency); reruns overwrite.
# Usage (from the fig_regen folder, after 7.4k): Rscript analysis/scripts/fig_d15_d22_regulator_heatmap.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
CD <- Sys.getenv("CD_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/competency"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
GRP <- c(alpha = "A", beta = "B", EC = "EC")
TOP_N <- 5
reg <- fread("study_config/annotation/regulators.tsv")
reg[, family_complex := fifelse(class == "epigenetic" & epi_complex != "", epi_complex, cofactor_family)]
reg[, family_complex := fifelse(nchar(family_complex) > 22, paste0(substr(family_complex, 1, 21), "…"), family_complex)]
CONS <- c("alpha_vs_beta_ctr", "alpha_vs_beta_KO", "EC_vs_beta_ctr", "EC_vs_beta_KO", "EC_vs_beta_both", "alpha_beta_KO_specific")

reg_set <- function(PFX, CLS, TAG, TITLE) {
  de <- setNames(lapply(CONS, function(n) fread(file.path(CD, sprintf("de_%s%s.csv", PFX, n)))), CONS)
  pc <- function(n, dir) de[[n]][program_filtered == dir & gene %in% reg$gene, gene]
  a_c <- pc("alpha_vs_beta_ctr", "up"); a_k <- pc("alpha_vs_beta_KO", "up")
  b_c <- pc("alpha_vs_beta_ctr", "down"); b_k <- pc("alpha_vs_beta_KO", "down")
  rows <- rbind(data.table(gene = union(a_c, a_k), program = "alpha"), data.table(gene = union(b_c, b_k), program = "beta"))
  rows[, called_in := fifelse(gene %in% c(a_c, b_c) & gene %in% c(a_k, b_k), "both", fifelse(gene %in% c(a_c, b_c), "Ctr", "KO"))]
  opp <- intersect(c(a_c, a_k), c(b_c, b_k))
  rows <- rows[!(gene %in% opp & ((program == "alpha" & !gene %in% a_c) | (program == "beta" & !gene %in% b_c)))]
  rows[gene %in% opp, called_in := "opposite"]
  e_c <- pc("EC_vs_beta_ctr", "up"); e_k <- pc("EC_vs_beta_KO", "up")
  ec <- data.table(gene = setdiff(union(e_c, e_k), rows$gene), program = "EC")
  ec[, called_in := fifelse(gene %in% e_c & gene %in% e_k, "both", fifelse(gene %in% e_c, "Ctr", "KO"))]
  rows <- rbind(rows, ec)
  # numbers per contrast
  for (n in CONS) {
    d <- de[[n]][, .(gene, log2FC, FDR, program_filtered)]
    setnames(d, c("gene", paste0(c("log2FC_", "FDR_", "call_"), n)))
    rows <- merge(rows, d, by = "gene", all.x = TRUE)
  }
  ex <- function(n, g, up) { d <- de[[n]][match(g, gene)]
    list(fifelse(up, d$logCPM_up_side, d$logCPM_down_side), fifelse(up, d$pct_up_side, d$pct_down_side)) }
  rows[, src := paste0(fifelse(program == "EC", "EC_vs_beta_", "alpha_vs_beta_"), fifelse(called_in == "KO", "KO", "ctr"))]
  rows[, c("expr_logCPM", "expr_pct") := list(NA_real_, NA_real_)]
  for (n in unique(rows$src)) rows[src == n, c("expr_logCPM", "expr_pct") := ex(n, gene, program != "beta")]
  rows[, lfc := fcase(src == "EC_vs_beta_ctr", log2FC_EC_vs_beta_ctr, src == "EC_vs_beta_KO", log2FC_EC_vs_beta_KO,
                      src == "alpha_vs_beta_KO", log2FC_alpha_vs_beta_KO, default = log2FC_alpha_vs_beta_ctr)]
  rows <- merge(rows, reg[, .(gene, class, family_complex)], by = "gene")
  rows[, `:=`(program = factor(program, levels = c("alpha", "beta", "EC")),
              called_in = factor(called_in, levels = c("both", "Ctr", "KO", "opposite")),
              class = factor(class, levels = c("TF", "cofactor", "epigenetic")))]
  rows[, key := fifelse(program == "beta", lfc, -lfc)]   # strongest first within each block
  setorder(rows, program, called_in, key, gene)
  out <- copy(rows)[, c("src", "lfc", "key") := NULL]
  setcolorder(out, c("gene", "class", "family_complex", "program", "called_in", "expr_logCPM", "expr_pct"))
  fwrite(out, file.path(PLOT, sprintf("regulator_programs%s.csv", TAG)))
  print(dcast(rows, program + called_in ~ class, fun.aggregate = length, value.var = "gene"))
  # heatmap rows (user, 2026-12-02: "Top 5 + always keep the * genes"): per program x called-in block the TOP_N genes by
  # |log2FC| in the contrast that defines the block (rows are already ordered strongest first), plus every gene with
  # alpha_beta_KO_specific FDR < 0.05; the table above keeps all regulators
  rows[, star := program != "EC" & !is.na(FDR_alpha_beta_KO_specific) & FDR_alpha_beta_KO_specific < 0.05]
  rows <- rows[rows[, .I[seq_len(.N) <= TOP_N | star], by = .(program, called_in)]$V1]
  cat("heatmap rows:", nrow(rows), "\n")

  lc <- fread(file.path(CD, "logcpm.csv.gz")); s <- fread(file.path(CD, "pb_used.csv"))[cluster %in% CLS]
  x <- melt(lc[gene %in% rows$gene, c("gene", s$pb), with = FALSE], id.vars = "gene", variable.name = "pb", value.name = "logcpm")
  x <- merge(x, s[, .(pb, genotype, cluster, group, rep)], by = "pb")
  x[, wc := logcpm - mean(logcpm), by = .(gene, genotype, cluster)]
  x[, `:=`(geno = fifelse(genotype == "ctr", "Control", "ISL1 KO"), panel = cluster,
           col = sprintf("%s %s", GRP[group], rep))]
  ann <- rows[, .(gene, geno = "", panel = "gene", col = "called in",
                  lab = paste0(called_in, fifelse(program != "EC" & FDR_alpha_beta_KO_specific < 0.05, " *", "")))]
  pr <- rows[, .(gene, program)]
  x <- merge(x, pr, by = "gene"); ann <- merge(ann, pr, by = "gene")
  lev <- function(d) {
    d[, `:=`(gene = factor(gene, levels = rev(rows$gene)), geno = factor(geno, levels = c("", "Control", "ISL1 KO")),
             panel = factor(panel, levels = c("gene", CLS)),
             col = factor(col, levels = c(" ", "called in", "  ", "A rep1", "A rep2", "B rep1", "B rep2", "EC rep1", "EC rep2")))]
  }
  lev(x); lev(ann)
  x[, val := pmax(pmin(wc, 1.5), -1.5)]
  # the called-in panel spans 3 column units (blank units either side) so its labels fit next to 10 pt-wide data columns
  pad <- ann[, .(col = factor(c(" ", "called in", "  "), levels = levels(ann$col)), gene = gene[1], geno = geno[1], panel = panel[1]), by = program]
  p <- ggplot() + geom_tile(data = x, aes(col, gene, fill = val)) + geom_blank(data = pad, aes(col, gene)) +
    geom_text(data = ann[, col := factor(" ", levels = levels(col))], aes(col, gene, label = lab), size = 8 / .pt, hjust = 0.2,
              family = "Arial") +
    coord_cartesian(clip = "off") +
    facet_grid(program ~ geno + panel, scales = "free", space = "free", switch = "y",
               labeller = labeller(panel = function(v) ifelse(v == "gene", "", as.character(v)))) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1.5, 1.5), name = "log2 vs\ncluster mean") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8, base_family = "Arial") +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8, colour = "black"),
          axis.text.y = element_text(size = 8, colour = "black"), strip.text.x = element_text(size = 8, face = "bold"),
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 8), strip.placement = "outside",
          panel.spacing = unit(0.06, "cm"), legend.position = "right", legend.text = element_text(size = 8),
          legend.title = element_text(size = 8), legend.key.width = unit(0.25, "cm"), plot.margin = margin(2, 2, 2, 2))
  # size (user, 2026-12-02: "row labels with arial 8pt, column labels with arial 10pt, no title"; "go ahead with 5.6 x 7.6
  # in" for the ENP2 + ENP_FEV_high set, 55 rows x 20 pseudobulk columns): other sets scale from it (~8.5 pt per row,
  # 12 pt per column); the explanation of the columns / marks goes in the figure legend
  W <- 5.1 + (uniqueN(x$pb) - 20) * 10 / 72; H <- 7.6 + (nrow(rows) - 55) * 8.5 / 72
  stopifnot("Arial" %in% systemfonts::system_fonts()$family)
  f <- file.path(PLOT, sprintf("regulator_heatmap%s.pdf", TAG))
  ggsave(f, p, width = W, height = H, device = cairo_pdf, family = "Arial")
  cat("wrote", f, "and", file.path(PLOT, sprintf("regulator_programs%s.csv", TAG)), "\n")
}
reg_set("enp_", c("ENP2", "ENP_FEV_high"), "_enp", ", ENP2 + ENP_FEV_high")
reg_set("", c("ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1"), "", "")
