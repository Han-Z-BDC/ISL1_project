# Step 15: motifs of the ISL1 peaks of C1 (beta-leaning) vs C4 (alpha-leaning), promoter and enhancer peaks separately
# (user, 2026-12-01: "I'm more interested in C1 and C4, I only want to compare those two because C1 is more beta cell
# and C4 is more alpha cell"; both the model and direct HOMER).
# Peaks: the step 13 windows (200 bp, strongest summit) of C1 and C4, type as in step 13 (promoter: within +/- 1 kb of
#   a TSS of a target; enhancer: ABC link only); sites shared by C1 and C4 left out, so every window is C1 or C4 only.
# 1 model (mode "model"): per HOMER vertebrate known motif of step 14 (present in >= 3% of all step 13 windows),
#   glm(present ~ type + type:C1 + GC + CpG + class + ISL1 signal, binomial) on the C1 and C4 windows; C1 vs C4 odds
#   ratio within promoter and within enhancer peaks (Wald), likelihood-ratio test of the C1-vs-C4 x type interaction;
#   BH over motifs within each family; cells with < 3 windows with or without the motif in either cluster flagged.
# 2 HOMER (mode "inputs" writes the BEDs; 15b runs findMotifsGenome.pl as step 13, known + de novo): C1 vs C4 and C4
#   vs C1, each cluster's peaks with the other's peaks of the same type as background (4 runs); mode "homer"
#   collects the known results.
# usage: Rscript 15_c1_c4_motifs.R inputs <step 13 dir> <out dir>   -> inputs/{C1,C4}_{promoter,enhancer}.bed, counts
#        Rscript 15_c1_c4_motifs.R model <step 14 dir> <out dir>    -> model_effects.tsv, c1_c4_motif_model.pdf
#        Rscript 15_c1_c4_motifs.R homer <out dir>                  -> homer_known.tsv, c1_c4_homer_known.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
a <- commandArgs(TRUE); mode <- a[1]
TYPES <- c("promoter", "enhancer"); SPARSE <- 3
CAND <- "^(MafA|MafB|MafK|MafF|Pdx1|Nkx6.1|Nkx2.2|NeuroD1|Pax6|Foxa2|FOXA1|Isl1|Lhx2|Lhx3|LHX9|Rfx2|Rfx6|Hnf1|HNF1b|Ptf1a|Ascl1|Pbx3|Hnf6|CUX1|Sox9|Sox2)\\("
GROUPS <- function(st) {
  s <- st[cluster %in% c("C1", "C4")]
  both <- s[, uniqueN(cluster), by = site][V1 > 1, site]
  list(s = s[!site %in% both], both = both)
}

if (mode == "inputs") {
  st <- fread(file.path(a[2], "sets.tsv")); od <- a[3]; dir.create(file.path(od, "inputs"), recursive = TRUE, showWarnings = FALSE)
  g <- GROUPS(st)
  cat("sites shared by C1 and C4 (left out):", length(g$both), "\n")
  print(dcast(g$s[, .N, by = .(cluster, type)], cluster ~ type, value.var = "N"))
  for (k in c("C1", "C4")) for (ty in TYPES)
    fwrite(g$s[cluster == k & type == ty][order(chr, wstart, site), .(chr, wstart, wend, site, 0, "+")],
           file.path(od, "inputs", sprintf("%s_%s.bed", k, ty)), sep = "\t", col.names = FALSE)
}

if (mode == "model") {
  d14 <- a[2]; od <- a[3]
  st <- fread(file.path(dirname(d14), "13_cluster_motifs", "sets.tsv")); g <- GROUPS(st)
  w <- fread(file.path(d14, "windows.tsv"), sep = "\t", quote = "", check.names = FALSE)
  mcols <- names(w)[10:ncol(w)]
  d <- merge(g$s[, .(site, cluster, type)], w, by = "site")
  stopifnot(nrow(d) == nrow(g$s))
  d[, `:=`(type = factor(type, levels = TYPES), C1 = cluster == "C1", class = factor(class))]
  d[, class := droplevels(class)]
  res <- rbindlist(lapply(mcols, function(m) {
    d[, y := get(m)]
    f1 <- suppressWarnings(glm(y ~ type + type:C1 + gc + cpg + class + signal, family = binomial, data = d))
    f0 <- suppressWarnings(glm(y ~ type + C1 + gc + cpg + class + signal, family = binomial, data = d))
    cf <- summary(f1)$coefficients; p_int <- anova(f0, f1, test = "LRT")$`Pr(>Chi)`[2]
    rbindlist(lapply(TYPES, function(ty) {
      tn <- sprintf("type%s:C1TRUE", ty); x1 <- d[type == ty & C1 == TRUE, y]; x4 <- d[type == ty & C1 == FALSE, y]
      data.table(motif = m, type = ty, n_C1 = length(x1), n_C4 = length(x4), pct_C1 = 100 * mean(x1), pct_C4 = 100 * mean(x4),
                 log2OR = cf[tn, 1] / log(2), lo = (cf[tn, 1] - 1.96 * cf[tn, 2]) / log(2),
                 hi = (cf[tn, 1] + 1.96 * cf[tn, 2]) / log(2), p = cf[tn, 4], p_int = p_int,
                 sparse = min(sum(x1), sum(!x1), sum(x4), sum(!x4)) < SPARSE)
    }))
  }))
  res[, padj := p.adjust(p, "BH"), by = type]
  ints <- unique(res[, .(motif, p_int)])[, padj_int := p.adjust(p_int, "BH")]
  res[ints, padj_int := i.padj_int, on = "motif"]
  setorderv(res, c("type", "p", "motif"))
  fwrite(res, file.path(od, "model_effects.tsv"), sep = "\t")
  pr <- function(x) print(x[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
  for (ty in TYPES) {
    cat("\n==", ty, ": top 12 by p (log2OR > 0 = more in C1) ==\n")
    pr(res[type == ty][1:12, .(motif = sub("/.*", "", motif), pct_C1, pct_C4, log2OR, p, padj, sparse)])
  }
  n <- res[, .N]; cat("\ntests", n, "| p < 0.01:", res[p < 0.01, .N], "expected", round(n * 0.01, 1),
                      "| FDR < 0.05:", res[padj < 0.05, .N], "| FDR < 0.1:", res[padj < 0.1, .N],
                      "| interaction FDR < 0.05:", ints[padj_int < 0.05, .N], "\n")
  # volcano per type: label FDR < 0.1, the 6 smallest p and the candidate beta / alpha motifs
  res[, `:=`(lab = sub("/.*", "", motif), cand = grepl(CAND, motif))]
  res[, show := padj < 0.1 | rank(p, ties.method = "first") <= 6 | cand, by = type]
  res[, colr := fifelse(padj < 0.05, fifelse(log2OR > 0, "C1", "C4"), fifelse(cand, "candidate", "other"))]
  vp <- lapply(TYPES, function(ty) {
    x <- res[type == ty & !sparse]
    ggplot(x, aes(log2OR, -log10(p))) +
      geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_point(aes(colour = colr), size = 0.8, stroke = 0) +
      geom_text_repel(data = x[show == TRUE], aes(label = lab, colour = colr), size = 5 / .pt, max.overlaps = 40,
                      segment.size = 0.15, min.segment.length = 0, seed = 1) +
      scale_colour_manual(values = c(C1 = "#d6604d", C4 = "#4393c3", candidate = "black", other = "grey70"), guide = "none") +
      labs(x = "log2 OR, C1 (beta) vs C4 (alpha)", y = "-log10 p",
           title = sprintf("%s peaks (C1 %d, C4 %d)", ty, x$n_C1[1], x$n_C4[1])) +
      theme_classic(base_size = 7) + theme(plot.title = element_text(face = "bold", size = 7))
  })
  p <- (vp[[1]] | vp[[2]]) + plot_annotation(
    title = "ISL1 peak motifs, C1 (beta-leaning) vs C4 (alpha-leaning) targets",
    subtitle = paste0("HOMER vertebrate known motifs; logistic regression adjusted for GC, CpG, genomic class and ISL1 ",
                      "signal; sites shared by C1 and C4 left out.\nred / blue = BH FDR < 0.05 (more in C1 / C4); black = ",
                      "candidate beta / alpha motifs; labelled: FDR < 0.1, the 6 smallest p and the candidates"),
    theme = theme(plot.title = element_text(face = "bold", size = 8), plot.subtitle = element_text(size = 6)))
  ggsave(file.path(od, "c1_c4_motif_model.pdf"), p, width = 7.2, height = 3.6, useDingbats = FALSE, bg = "white")
  cat("wrote", file.path(od, "c1_c4_motif_model.pdf"), "\n")
}

if (mode == "homer") {
  od <- a[2]
  RUNS <- c("C1_vs_C4_promoter", "C4_vs_C1_promoter", "C1_vs_C4_enhancer", "C4_vs_C1_enhancer")
  kr <- rbindlist(lapply(RUNS, function(r) {
    x <- fread(file.path(od, "homer", r, "knownResults.txt"), sep = "\t", quote = "", header = TRUE, colClasses = "character")[, 1:9]
    setnames(x, c("motif", "consensus", "p", "logp", "q", "n_target", "pct_target", "n_bg", "pct_bg"))
    x[, run := r]
  }))
  kr[, `:=`(mlog10p = -as.numeric(logp) / log(10), q = as.numeric(q), pct_target = as.numeric(sub("%", "", pct_target)),
            pct_bg = as.numeric(sub("%", "", pct_bg)))]
  kr[, nonvert := grepl("DAP-Seq|Arabidopsis|/Yeast-", motif)]
  fwrite(kr[, .(run, motif, consensus, mlog10p, q, n_target, pct_target, n_bg, pct_bg, nonvert)],
         file.path(od, "homer_known.tsv"), sep = "\t")
  for (r in RUNS) {
    cat("\n==", r, ": top 8 vertebrate known motifs ==\n")
    print(kr[run == r & !nonvert][order(-mlog10p)][1:8, .(motif = sub("/.*", "", motif), mlog10p = round(mlog10p, 2), q,
                                                           pct_target, pct_bg)])
  }
  cat("\nvertebrate known motifs at q < 0.05:\n"); print(kr[!nonvert & q < 0.05, .(run, motif = sub("/.*", "", motif), q)])
}
