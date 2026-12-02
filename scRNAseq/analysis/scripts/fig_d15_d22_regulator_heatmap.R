# Figure + table: the transcriptional regulators among the 7.4k competency programs (user, 2026-12-02: "focus on TFs and
# transcriptional regulators such as LMO4"; regulators = study_config/annotation/regulators.tsv: Lambert TFs, EpiFactors
# v2.0, AnimalTFDB 4 cofactors + LMO3 / LMO4; one class per gene, TF > epigenetic > cofactor).
# Programs (7.4k de_*.csv, program_filtered: FDR < 0.05, |log2FC| >= 0.5, same sign in every contributing term, expressed
#   in the higher group: logCPM >= 3.5 and >= 10% of cells detected):
#   alpha   alpha_vs_beta up in control or KO       beta   alpha_vs_beta down in control or KO
#   EC      EC_vs_beta_both up (genotypes together), not already alpha / beta
#   "called in" = control, KO or both (alpha / beta; the user's logic, 2026-12-02: bias regulators should change little
#   in the KO); a gene called alpha in one genotype and beta in the other is kept under its control program and marked
#   "opposite".
# Table regulator_programs<TAG>.csv: every regulator in a program: gene, class, family_complex (AnimalTFDB family or
#   EpiFactors complex), program, called_in, and per contrast (alpha_vs_beta_ctr / _KO, EC_vs_beta_ctr / _KO / _both)
#   log2FC, FDR, program call; alpha_beta_KO_specific = the interaction (KO alpha - KO beta) - (ctr alpha - ctr beta)
#   (user, 2026-12-02: "add the interaction contrast"): FDR < 0.05 there = the alpha / beta difference changes in the KO; expr_logCPM / expr_pct = the higher group's mean logCPM and detected fraction in the
#   contrast that defined the row (control for alpha / beta when called there, otherwise KO; EC_vs_beta_both for EC).
# Heatmap regulator_heatmap<TAG>.pdf: all those regulators; rows grouped by program, then called in (both, control, KO),
#   class, |log2FC|; left columns = class, called in, KO change (alpha / beta rows: "*" = alpha_beta_KO_specific FDR <
#   0.05, the alpha - beta difference changes in the KO; user, 2026-12-02: "mark the interaction-significant genes in the
#   heatmap"), family / complex; columns = 7.4k pseudobulks (>= 20 cells) of the
#   clusters, grouped by genotype and cluster; colour = TMM logCPM centred within each genotype x cluster block (as
#   program_heatmap.pdf).
# Sets: "_enp" = ENP2 + ENP_FEV_high (de_enp_*), "" = ENP2, ENP_FEV_high, pre_EC, pre_beta1 (de_*).
# Output: ${PLOT_DIR} (default plot/D15_D22/competency); reruns overwrite.
# Usage (from the fig_regen folder, after 7.4k): Rscript analysis/scripts/fig_d15_d22_regulator_heatmap.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
CD <- Sys.getenv("CD_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/competency"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
GRP <- c(alpha = "A", beta = "B", EC = "EC")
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
  rows[, called_in := fifelse(gene %in% c(a_c, b_c) & gene %in% c(a_k, b_k), "both", fifelse(gene %in% c(a_c, b_c), "control", "KO"))]
  opp <- intersect(c(a_c, a_k), c(b_c, b_k))
  rows <- rows[!(gene %in% opp & ((program == "alpha" & !gene %in% a_c) | (program == "beta" & !gene %in% b_c)))]
  rows[gene %in% opp, called_in := "opposite"]
  ec <- pc("EC_vs_beta_both", "up")
  rows <- rbind(rows, data.table(gene = setdiff(ec, rows$gene), program = "EC", called_in = "both (pooled)"))
  # numbers per contrast
  for (n in CONS) {
    d <- de[[n]][, .(gene, log2FC, FDR, program_filtered)]
    setnames(d, c("gene", paste0(c("log2FC_", "FDR_", "call_"), n)))
    rows <- merge(rows, d, by = "gene", all.x = TRUE)
  }
  ex <- function(n, g, up) { d <- de[[n]][match(g, gene)]
    list(fifelse(up, d$logCPM_up_side, d$logCPM_down_side), fifelse(up, d$pct_up_side, d$pct_down_side)) }
  rows[, src := fifelse(program == "EC", "EC_vs_beta_both", fifelse(called_in == "KO", "alpha_vs_beta_KO", "alpha_vs_beta_ctr"))]
  rows[, c("expr_logCPM", "expr_pct") := list(NA_real_, NA_real_)]
  for (n in unique(rows$src)) rows[src == n, c("expr_logCPM", "expr_pct") := ex(n, gene, program != "beta")]
  rows[, lfc := fifelse(src == "EC_vs_beta_both", log2FC_EC_vs_beta_both,
                        fifelse(src == "alpha_vs_beta_KO", log2FC_alpha_vs_beta_KO, log2FC_alpha_vs_beta_ctr))]
  rows <- merge(rows, reg[, .(gene, class, family_complex)], by = "gene")
  rows[, `:=`(program = factor(program, levels = c("alpha", "beta", "EC")),
              called_in = factor(called_in, levels = c("both", "control", "KO", "opposite", "both (pooled)")),
              class = factor(class, levels = c("TF", "cofactor", "epigenetic")))]
  rows[, key := fifelse(program == "beta", lfc, -lfc)]   # strongest first within each block
  setorder(rows, program, called_in, class, key, gene)
  out <- copy(rows)[, c("src", "lfc", "key") := NULL]
  setcolorder(out, c("gene", "class", "family_complex", "program", "called_in", "expr_logCPM", "expr_pct"))
  fwrite(out, file.path(PLOT, sprintf("regulator_programs%s.csv", TAG)))
  print(dcast(rows, program + called_in ~ class, fun.aggregate = length, value.var = "gene"))

  lc <- fread(file.path(CD, "logcpm.csv.gz")); s <- fread(file.path(CD, "pb_used.csv"))[cluster %in% CLS]
  x <- melt(lc[gene %in% rows$gene, c("gene", s$pb), with = FALSE], id.vars = "gene", variable.name = "pb", value.name = "logcpm")
  x <- merge(x, s[, .(pb, genotype, cluster, group, rep)], by = "pb")
  x[, wc := logcpm - mean(logcpm), by = .(gene, genotype, cluster)]
  x[, `:=`(geno = fifelse(genotype == "ctr", "Control", "ISL1 KO"), panel = cluster,
           col = sprintf("%s %s", GRP[group], rep))]
  ann <- rbind(rows[, .(gene, geno = "", panel = "gene", col = "class", lab = as.character(class))],
               rows[, .(gene, geno = "", panel = "gene", col = "called in", lab = as.character(called_in))],
               rows[program != "EC" & FDR_alpha_beta_KO_specific < 0.05, .(gene, geno = "", panel = "gene", col = "KO change", lab = "*")],
               rows[, .(gene, geno = "", panel = "gene", col = "family / complex", lab = family_complex)])
  pr <- rows[, .(gene, program)]
  x <- merge(x, pr, by = "gene"); ann <- merge(ann, pr, by = "gene")
  lev <- function(d) {
    d[, `:=`(gene = factor(gene, levels = rev(rows$gene)), geno = factor(geno, levels = c("", "Control", "ISL1 KO")),
             panel = factor(panel, levels = c("gene", CLS)),
             col = factor(col, levels = c("class", "called in", "KO change", "family / complex", "A rep1", "A rep2", "B rep1", "B rep2", "EC rep1", "EC rep2")))]
  }
  lev(x); lev(ann)
  x[, val := pmax(pmin(wc, 1.5), -1.5)]
  p <- ggplot() + geom_tile(data = x, aes(col, gene, fill = val)) +
    geom_text(data = ann[col != "KO change"], aes(col, gene, label = lab), size = 1.6, hjust = 0.5) +
    geom_text(data = ann[col == "KO change"], aes(col, gene, label = lab), size = 3, vjust = 0.75, fontface = "bold") +
    facet_grid(program ~ geno + panel, scales = "free", space = "free", switch = "y") +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1.5, 1.5), name = "log2 vs\ncluster mean") +
    labs(x = NULL, y = NULL, title = sprintf("Transcriptional regulators in the competency programs (7.4k%s)", TITLE),
         subtitle = paste0("TFs (Lambert 2018), cofactors (AnimalTFDB 4 + LMO3 / LMO4), epigenetic (EpiFactors v2.0); ",
                           "alpha / beta: alpha vs beta program in control, KO or both; EC: EC vs beta, genotypes pooled\n",
                           "KO change * = alpha - beta difference changes in the KO (interaction FDR < 0.05)\n",
                           "columns = pseudobulks (A alpha-leaning, B beta-leaning, EC EC-committed; rep1 / rep2); ",
                           "colour = logCPM minus the mean of its genotype x cluster block")) +
    theme_minimal(base_size = 6) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
          axis.text.y = element_text(size = 5), strip.text.x = element_text(size = 5.5, face = "bold"),
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 6), strip.placement = "outside",
          panel.spacing = unit(0.06, "cm"), plot.title = element_text(face = "bold", size = 7), legend.position = "right")
  f <- file.path(PLOT, sprintf("regulator_heatmap%s.pdf", TAG))
  ggsave(f, p, width = 8.5, height = 1.4 + 0.075 * nrow(rows), useDingbats = FALSE, limitsize = FALSE)
  cat("wrote", f, "and", file.path(PLOT, sprintf("regulator_programs%s.csv", TAG)), "\n")
}
reg_set("enp_", c("ENP2", "ENP_FEV_high"), "_enp", ", ENP2 + ENP_FEV_high")
reg_set("", c("ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1"), "", "")
