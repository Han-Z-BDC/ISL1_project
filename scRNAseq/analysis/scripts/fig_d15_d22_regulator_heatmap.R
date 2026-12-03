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
#   The rules above (top TOP_N, "*", called-in column) apply to the "" set; the "_enp" set uses the KO-effect layout below.
# ENP set ("_enp") with the single-cell fate-bias test 7.4l (user, 2026-12-03: "1B, group rows by KO effect"; "b": program
#   and colours from edgeR 7.4k, KO effect from NEBULA; "Rule 1"; "Keep EC block"; "22 + all 9 EC"):
#   KO effect (alpha / beta regulators; s = +1 alpha, -1 beta; NEBULA nebula_{ctr,KO,interaction}.csv in ${NB_DIR}):
#     changed = NEBULA KO x bias interaction FDR < 0.05; Flipped = changed and NEBULA calls the gene on the other side
#     (alpha <-> beta) in either genotype; Lost / Gained = changed, not flipped, s x interaction log2FC < 0 / > 0;
#     Kept = not changed and NEBULA-called on the program's side in either genotype; "none" = neither (table only).
#   Heatmap rows (user, 2026-12-03, from scratch: "plot genes (transcriptional regulators) that are defining alpha,
#     beta and ec competency ... use nebula to define KO effect, maximum 28 genes"; "can we include more genes if we
#     don't show EC genes"; "include SIM1 ... exclude one gene in the beta kept"; "drop XBP1 and build it"): HEAT, 28
#     alpha / beta regulators, no EC: (1) the 22 regulators that edgeR 7.4k calls in the alpha / beta program and NEBULA
#     links to the same side in either genotype, or that NEBULA calls changed in the KO; (2) NEBULA-only regulators called
#     on the same side in both genotypes (IRX2, FOXP2, RORA, NKX2-2, ZBTB7C; XBP1 and the Y-linked TBL1Y left out);
#     (3) SIM1 (NEBULA only, Flipped). Rows grouped by program (facet label on the left), then by KO effect (Kept,
#     Flipped, Lost, Gained); one "KO effect" label column right of the gene names (user, 2026-12-03: "label the kept,
#     Gained, lost and flipped on the right side of the gene name, one each row"); within a KO effect ordered by the
#     NEBULA control log2FC on the program's side (KO log2FC when not tested in control: ARX), strongest first; no "*".
#   EC heatmap regulator_heatmap_enp_ec.pdf (user, 2026-12-03: "how about the EC locking genes? can we also group them
#     based on KO effect"; "B, start with the correlation check"; EC score "Percentile (A)"; "EC will be a separate
#     heatmap, so you can plot in more genes"; "A, show shared genes in both"): KO effect ko_effect_EC from the EC-axis
#     NEBULA (7.4l FATE=ec, ${NBE_DIR}: expression vs the percentile of P(EC) over all D15 ENP2 + ENP_FEV_high cells),
#     same Rule 1 with side "EC" (s = +1): changed = interaction FDR < 0.05; Flipped = changed and called "non_EC" in
#     either genotype; Lost / Gained by the interaction sign; Kept = called "EC" in either genotype. Rows (HEAT_EC, 25):
#     regulators the EC-axis NEBULA calls EC in both genotypes (12), changed with an EC call (ZNF658, SOX4, NKX2-2), EC
#     in control only (6), EC in KO only and an edgeR EC_vs_beta program gene (MYC, ZNF711, ZNF92, ZNF462); changed
#     genes without an EC call (FOXA1, ETS1, FOXP2, CENPS, NPAS3, GTF2I) and edgeR EC genes without EC-axis support
#     (ELL2, ZNF250, ZNF32) left out. Genes also in the beta heatmap (POU2F2, ZBTB7C, MNX1, NKX2-2) are shown in both.
#     Grouped by KO effect, ordered by the EC-axis control log2FC (KO when not tested in control), strongest first.
#   Table: all edgeR program regulators plus the NEBULA-only heatmap genes (called_in "NEBULA only"; program EC for
#     EC-heatmap genes in no edgeR program), with nb_* (alpha / beta axis) and nbec_* (EC axis) {ctr,KO,int} log2FC /
#     FDR, calls and convergence; ko_effect (alpha / beta rows: alpha / beta axis; EC rows: EC axis), ko_effect_EC (EC
#     axis, every row), in_heatmap (alpha / beta heatmap) and in_heatmap_EC.
# Sets: "_enp" = ENP2 + ENP_FEV_high (de_enp_*), "" = ENP2, ENP_FEV_high, pre_EC, pre_beta1 (de_*).
# Figure text: Arial (cairo_pdf, embedded), 8 pt throughout (user, 2026-12-02: "Ctr should capitalize C, and make it
#   narrow (chaning column labels to 8pt)"), no title; 5.1 x 7.6 in for the ENP set.
# Output: ${PLOT_DIR} (default plot/D15_D22/competency); reruns overwrite.
# Usage (from the fig_regen folder, after 7.4k): Rscript analysis/scripts/fig_d15_d22_regulator_heatmap.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
CD <- Sys.getenv("CD_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/competency_de")
NB <- Sys.getenv("NB_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/fate_bias_nebula")
NBE <- Sys.getenv("NBE_DIR", "/scratch/alpine/hzhu10@xsede.org/ISL1_scRNAseq/out_all/day_analysis/integration_D15_D22_endocrine_alpha_beta_EC/trajectory/fate_ec_nebula")
PLOT <- Sys.getenv("PLOT_DIR", "plot/D15_D22/competency"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)
KO_EFFECT <- c("Kept", "Flipped", "Lost", "Gained")
# ENP heatmap genes (see the header): program as in the heatmap
HEAT <- rbind(
  data.table(program = "alpha", gene = c("ARX", "ASCL1", "LMO4", "TLE1", "ETS1", "JADE1", "IRX2", "FOXP2", "RORA",
                                         "PHOX2A", "KLF13", "GADD45A", "FOXA1")),
  data.table(program = "beta", gene = c("TLE3", "NKX6-1", "MNX1", "PDX1", "POU2F2", "TSHZ1", "ZNF503", "KLF7", "MSL3",
                                        "NFKB1", "NKX2-2", "ZBTB7C", "PAX6", "SIM1", "HES6")),
  data.table(program = "EC", gene = c("EYA4", "DLX5", "NEUROG3", "DACH2", "ZBTB7C", "TLE2", "LMX1A", "ZNF730", "MNX1",
                                      "LDB2", "MLLT3", "POU2F2", "ZNF658", "SOX4", "NKX2-2", "ZNF385B", "ZNF841",
                                      "ZFAT", "ZNF782", "FEV", "ARNT2", "MYC", "ZNF711", "ZNF92", "ZNF462")))
HEAT_AB <- HEAT[program != "EC"]; HEAT_EC <- HEAT[program == "EC"]
GRP <- c(alpha = "A", beta = "B", EC = "EC")
TOP_N <- 5
reg <- fread("study_config/annotation/regulators.tsv")
reg[, family_complex := fifelse(class == "epigenetic" & epi_complex != "", epi_complex, cofactor_family)]
reg[, family_complex := fifelse(nchar(family_complex) > 22, paste0(substr(family_complex, 1, 21), "…"), family_complex)]
CONS <- c("alpha_vs_beta_ctr", "alpha_vs_beta_KO", "EC_vs_beta_ctr", "EC_vs_beta_KO", "EC_vs_beta_both", "alpha_beta_KO_specific")

reg_set <- function(PFX, CLS, TAG, TITLE, NEBULA = FALSE) {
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
  if (NEBULA) {   # HEAT genes outside the edgeR programs (selected by NEBULA)
    stopifnot(nrow(merge(HEAT_AB, rows, by = "gene")[program.x != program.y]) == 0)
    rows <- rbind(rows, unique(HEAT[!gene %in% rows$gene], by = "gene")[, called_in := "NEBULA only"])
  }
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
              called_in = factor(called_in, levels = c("both", "Ctr", "KO", "opposite", "NEBULA only")),
              class = factor(class, levels = c("TF", "cofactor", "epigenetic")))]
  rows[, key := fifelse(program == "beta", lfc, -lfc)]   # strongest first within each block
  setorder(rows, program, called_in, key, gene)
  if (NEBULA) {
    nb <- function(f, p, dir = NB) { d <- fread(file.path(dir, f))
      d <- d[, .(gene, log2FC, FDR, call = if ("call" %in% names(d)) call else NA_character_, convergence)]
      setnames(d, c("gene", paste0("nb_", p, "_", c("log2FC", "FDR", "call", "convergence")))); d }
    rows <- merge(rows, nb("nebula_ctr.csv", "ctr"), by = "gene", all.x = TRUE)
    rows <- merge(rows, nb("nebula_KO.csv", "KO"), by = "gene", all.x = TRUE)
    it <- nb("nebula_interaction.csv", "int")[, .(gene, nb_int_log2FC, nb_int_FDR)]
    rows <- merge(rows, it, by = "gene", all.x = TRUE)
    # EC axis (columns nbec_*)
    for (p in c("ctr", "KO")) { d <- nb(sprintf("nebula_%s.csv", p), p, NBE); setnames(d, sub("^nb_", "nbec_", names(d)))
      rows <- merge(rows, d, by = "gene", all.x = TRUE) }
    it <- nb("nebula_interaction.csv", "int", NBE)[, .(gene, nbec_int_log2FC = nb_int_log2FC, nbec_int_FDR = nb_int_FDR)]
    rows <- merge(rows, it, by = "gene", all.x = TRUE)
    rows[, s := fifelse(program == "alpha", 1, -1)]
    rows[, opp := fifelse(program == "alpha", "beta", "alpha")]
    rows[, `:=`(own = as.character(program) == nb_ctr_call | as.character(program) == nb_KO_call,
                other = opp == nb_ctr_call | opp == nb_KO_call,
                changed = !is.na(nb_int_FDR) & nb_int_FDR < 0.05)]
    ec <- rows$program == "EC"   # EC rows: the EC-axis fits, side "EC" vs "non_EC"
    rows[ec, `:=`(own = nbec_ctr_call == "EC" | nbec_KO_call == "EC",
                  other = nbec_ctr_call == "non_EC" | nbec_KO_call == "non_EC",
                  changed = !is.na(nbec_int_FDR) & nbec_int_FDR < 0.05, s = 1)]
    rows[, int_lfc := fifelse(program == "EC", nbec_int_log2FC, nb_int_log2FC)]
    rows[, ko_effect := fcase(changed & other %in% TRUE, "Flipped",
                              changed & s * int_lfc < 0, "Lost",
                              changed & s * int_lfc > 0, "Gained",
                              own %in% TRUE, "Kept", default = "none")]
    rows[, c("s", "opp", "own", "other", "changed", "int_lfc") := NULL]
    chg <- !is.na(rows$nbec_int_FDR) & rows$nbec_int_FDR < 0.05
    rows[, ko_effect_EC := fcase(chg & (nbec_ctr_call %in% "non_EC" | nbec_KO_call %in% "non_EC"), "Flipped",
                                 chg & nbec_int_log2FC < 0, "Lost", chg & nbec_int_log2FC > 0, "Gained",
                                 nbec_ctr_call %in% "EC" | nbec_KO_call %in% "EC", "Kept", default = "none")]
    setorder(rows, program, called_in, key, gene)
    rows[, `:=`(in_heatmap = gene %in% HEAT_AB$gene, in_heatmap_EC = gene %in% HEAT_EC$gene)]
    print(rows[(in_heatmap), .N, by = .(program, ko_effect)]); print(rows[(in_heatmap_EC), .N, by = ko_effect_EC])
  }
  out <- copy(rows)[, c("src", "lfc", "key") := NULL]
  setcolorder(out, c("gene", "class", "family_complex", "program", "called_in", "expr_logCPM", "expr_pct"))
  fwrite(out, file.path(PLOT, sprintf("regulator_programs%s.csv", TAG)))
  print(dcast(rows, program + called_in ~ class, fun.aggregate = length, value.var = "gene"))
  # heatmap rows (user, 2026-12-02: "Top 5 + always keep the * genes"): per program x called-in block the TOP_N genes by
  # |log2FC| in the contrast that defines the block (rows are already ordered strongest first), plus every gene with
  # alpha_beta_KO_specific FDR < 0.05; the table above keeps all regulators
  if (NEBULA) {
    ab <- rows[gene %in% HEAT_AB$gene]
    stopifnot(nrow(ab) == nrow(HEAT_AB), all(ab$ko_effect %in% KO_EFFECT))
    ab[, key := -fifelse(program == "alpha", 1, -1) * fifelse(is.na(nb_ctr_log2FC), nb_KO_log2FC, nb_ctr_log2FC)]
    ec <- rows[gene %in% HEAT_EC$gene]   # shared genes keep their table program there; shown as EC here
    stopifnot(nrow(ec) == nrow(HEAT_EC), all(ec$ko_effect_EC %in% KO_EFFECT))
    ec[, `:=`(program = factor("EC", levels = levels(program)), ko_effect = ko_effect_EC,
              key = -fifelse(is.na(nbec_ctr_log2FC), nbec_KO_log2FC, nbec_ctr_log2FC))]
    ord <- function(d) { d <- copy(d)[, ko_f := factor(ko_effect, levels = KO_EFFECT)]; setorder(d, program, ko_f, key, gene)
      d[, block := droplevels(program)]; d }
    ab <- ord(ab); ec <- ord(ec)
    draw(ab, TAG, CLS, NEBULA); draw(ec, paste0(TAG, "_ec"), CLS, NEBULA)
  } else {
    rows[, star := program != "EC" & !is.na(FDR_alpha_beta_KO_specific) & FDR_alpha_beta_KO_specific < 0.05]
    rows <- rows[rows[, .I[seq_len(.N) <= TOP_N | star], by = .(program, called_in)]$V1]
    rows[, block := program]
    draw(rows, TAG, CLS, NEBULA)
  }
}

# heatmap of the chosen rows (rows: gene, program, block, label columns; ordered top to bottom)
draw <- function(rows, TAG, CLS, NEBULA) {
  cat("heatmap rows:", nrow(rows), "\n")

  lc <- fread(file.path(CD, "logcpm.csv.gz")); s <- fread(file.path(CD, "pb_used.csv"))[cluster %in% CLS]
  x <- melt(lc[gene %in% rows$gene, c("gene", s$pb), with = FALSE], id.vars = "gene", variable.name = "pb", value.name = "logcpm")
  x <- merge(x, s[, .(pb, genotype, cluster, group, rep)], by = "pb")
  x[, wc := logcpm - mean(logcpm), by = .(gene, genotype, cluster)]
  x[, `:=`(geno = fifelse(genotype == "ctr", "Control", "ISL1 KO"), panel = cluster,
           col = sprintf("%s %s", GRP[group], rep))]
  pr <- rows[, .(gene, block)]
  x <- merge(x, pr, by = "gene")
  lev <- function(d) {
    d[, `:=`(gene = factor(gene, levels = rev(rows$gene)), geno = factor(geno, levels = c("", "Control", "ISL1 KO")),
             panel = factor(panel, levels = c("gene", CLS)),
             col = factor(col, levels = c(" ", "called in", "  ", "   ", "KO effect", "    ",
                                          "A rep1", "A rep2", "B rep1", "B rep2", "EC rep1", "EC rep2")))]
  }
  lev(x)
  x[, val := pmax(pmin(wc, 1.5), -1.5)]
  p <- ggplot() + geom_tile(data = x, aes(col, gene, fill = val))
  # label column right of the gene names, 3 column units wide (blank units either side) so its labels fit next to the
  # 10 pt-wide data columns: "called in" (+ "*") for the 4-cluster set, the KO effect for the ENP / NEBULA set (user,
  # 2026-12-03: "label the kept, Gained, lost and flipped on the right side of the gene name, one each row")
  ann <- rows[, .(gene, geno = "", panel = "gene", col = if (NEBULA) "   " else " ",
                  lab = if (NEBULA) ko_effect else
                    paste0(called_in, fifelse(program != "EC" & FDR_alpha_beta_KO_specific < 0.05, " *", "")))]
  ann <- merge(ann, pr, by = "gene"); lev(ann)
  pcols <- if (NEBULA) c("   ", "KO effect", "    ") else c(" ", "called in", "  ")
  pad <- ann[, .(col = factor(pcols, levels = levels(ann$col)), gene = gene[1], geno = geno[1], panel = panel[1]), by = block]
  p <- p + geom_blank(data = pad, aes(col, gene)) +
    geom_text(data = ann, aes(col, gene, label = lab), size = 8 / .pt, hjust = 0.2, family = "Arial")
  p <- p + coord_cartesian(clip = "off") +
    facet_grid(block ~ geno + panel, scales = "free", space = "free", switch = "y",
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
  cat("wrote", f, "\n")
}
reg_set("enp_", c("ENP2", "ENP_FEV_high"), "_enp", ", ENP2 + ENP_FEV_high", NEBULA = TRUE)
reg_set("", c("ENP2", "ENP_FEV_high", "pre_EC", "pre_beta1"), "", "")
